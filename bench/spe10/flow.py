"""Run OPM Flow on the full SPE10 model 2 deck and stream progress via Modal.

From the repository root, with a configured Modal account, run

    uv run --no-project --with modal==1.6.4 modal run bench/spe10/flow.py

Add --tuning for a separate flow5 run with TUNING enabled and a five-day
step limit. This launches one paid Linux worker. The build and data transfer are outside
the timer. The timer starts just before mpirun, so the first checkpoint
includes launch, deck parsing, grid initialization and domain partitioning.
Wall time includes rejected steps. The checkpoint step and iteration counts
come from the lines Flow emits for accepted timesteps. The final Flow log
retains its own simulation times and iteration totals including wasted work.

Flow 2024.10's --linear-solver=cpr corresponds to linsolver=cpr in OPM's
SPE10-MOD02-01.param. As there, enable-tuning is false, so the deck's
TUNING keyword does not enforce a fixed 5-day upper bound. All 33 report
dates are retained. The low parsing strictness permits the unsupported
OLDTRAN keyword. Output requests for INIT, GRIDFILE and periodic restart
files are disabled. The .csv contains FIELD units, sampled at report ends,
as read from UNSMRY via bench/flow/run.py. Consult .json for run status.
"""
from pathlib import Path
import modal

app = modal.App("darcy-spe10-flow")
image = modal.Image.from_dockerfile("bench/flow/Dockerfile")
RANKS = 16
MEMORY_MIB = 32768
TIMEOUT = 12000
CASE = "SPE10-MOD02-01"


@app.function(image=image, cpu=(RANKS, RANKS), memory=(MEMORY_MIB, MEMORY_MIB),
              max_containers=1, timeout=TIMEOUT)
def simulate(files: dict[str, bytes], tuning: bool):
    import csv
    import hashlib
    import io
    import os
    import re
    import subprocess
    import sys
    import tempfile
    import time
    from collections import deque

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        os.chdir(root)
        for name, content in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        sys.path.insert(0, str(root / "bench/spe10"))
        sys.path.insert(0, str(root / "bench/flow"))
        from fetch import fetch
        from run import history
        fetch()
        deck = Path(".data/spe10", CASE + ".DATA")
        original = deck.read_bytes()
        # Keep all state equations, controls, report dates, and requested summary
        # vectors. Disable only the large binary grid, init, and restart files.
        text = original.decode()
        text = re.sub(r"(?m)^INIT[ \t]*$", "", text)
        text = re.sub(r"(?m)^GRIDFILE\s+0\s+1\s*/", "GRIDFILE\n  0 0 /", text)
        text = text.replace("BASIC=5", "BASIC=0")
        deck.write_text(text)
        output = root / "output"
        output.mkdir()
        os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        command = [
            "mpirun", "--allow-run-as-root", "--oversubscribe", "--bind-to", "none",
            "-np", str(RANKS), "flow", str(deck), "--output-dir=output",
            # Flow 2024.10 does not implement OLDTRAN. This grid has uniform
            # brick dimensions so we use its default face transmissibilities.
            "--parsing-strictness=low", f"--enable-tuning={str(tuning).lower()}",
            "--enable-async-ecl-output=false",
        ]
        help_text = subprocess.run(["flow", "--help"], stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True).stdout
        for line in help_text.splitlines():
            if "cpr" in line.lower() or "--linear-solver=" in line:
                print(line)
        if "--linear-solver=" in help_text:
            command += ["--linear-solver=cpr"]
        if tuning:
            command += ["--solver-max-time-step-in-days=5"]
        cpu = Path("/proc/cpuinfo").read_text().split("\n\n")[0]
        cpu = dict(s.strip().split(":", 1) for s in cpu.splitlines() if ":" in s)
        info = {
            "case": CASE, "ranks": RANKS, "memory_mib": MEMORY_MIB,
            "cpu": {k.strip(): v.strip() for k, v in cpu.items()
                    if k.strip() in ("vendor_id", "cpu family", "model", "model name")},
            "version": subprocess.check_output(["flow", "--version"], text=True).strip(),
            "deck_sha256": hashlib.sha256(original).hexdigest(),
            "command": command, "status": "running", "checkpoints": [],
        }
        print(command, flush=True)
        tail = deque(maxlen=40)
        selected = []
        steps = newton = linear = 0
        start = time.monotonic()
        proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                errors="replace", text=True)

        def checkpoint():
            elapsed = round(time.monotonic() - start, 3)
            rows = list(history(output / CASE))
            if not rows:
                return
            if not info["checkpoints"] or rows[-1]["day"] > info["checkpoints"][-1]["day"]:
                info["checkpoints"].append(dict(day=rows[-1]["day"], wall_s=elapsed,
                                                steps=steps, newton=newton, linear=linear))
            stream = io.StringIO()
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows({k: format(v, ".9g") for k, v in row.items()} for row in rows)
            return info, stream.getvalue(), "\n".join(selected) + "\n"

        for line in proc.stdout:
            line = line.rstrip()
            tail.append(line)
            if re.search(r"cells|active grid|Report step|partition|Newton its|warning|error|Starting time step|cpr|not supported",
                         line, re.I):
                selected.append(re.sub(r"\x1b\[[0-9;]*m", "", f"{time.monotonic()-start:.1f}s {line}").rstrip())
                print(selected[-1], flush=True)
            if re.search(r"cells|active grid", line, re.I):
                info.setdefault("grid", []).append(line)
            stats = re.search(r"Newton its=\s*(\d+).*linear its=\s*(\d+)", line)
            if stats:
                steps += 1
                newton += int(stats[1])
                linear += int(stats[2])
            if re.search(r"Report step\s+\d+/\d+ at day", line) and (output / (CASE+".UNSMRY")).exists():
                try:
                    progress = checkpoint()
                    if progress:
                        yield progress
                except (OSError, ValueError) as exc:
                    print(f"Summary still being written: {exc}", flush=True)
        info["returncode"] = proc.wait()
        info["wall_s"] = round(time.monotonic()-start, 3)
        info["final_log"] = list(tail)
        print("\n".join(tail), flush=True)
        if proc.returncode:
            raise RuntimeError(f"Flow exited with {proc.returncode}")
        info["status"] = "completed"
        final = checkpoint()
        if not final or final[0]["checkpoints"][-1]["day"] != 2000:
            raise RuntimeError("Incomplete SPE10 model 2 summary")
        yield final


@app.local_entrypoint()
def main(tuning: bool = False):
    import json
    directory = Path("results/spe10")
    directory.mkdir(parents=True, exist_ok=True)
    files = {p: Path(p).read_bytes() for p in ["bench/spe10/fetch.py", "bench/flow/run.py"]}
    stem = "flow5" if tuning else "flow"
    worker = simulate.with_options(timeout=1800) if tuning else simulate
    for info, history, log in worker.remote_gen(files, tuning):
        for name, contents in [(stem + ".csv", history), (stem + ".log", log),
                               (stem + ".json", json.dumps(info, indent=2) + "\n")]:
            interim = directory / (name + ".tmp")
            interim.write_text(contents)
            interim.replace(directory / name)
        print(info["status"], info["checkpoints"][-1], flush=True)
