"""OPM Flow for all 800 ten-day intervals of the OPM SPE10 Model 1 deck."""

from pathlib import Path

import modal

app = modal.App("darcy-model1-flow")
OPM = "openporousmedia/opmreleases:2026.10_nvidia"
image = modal.Image.from_registry(
    OPM,
    add_python="3.12",
    setup_dockerfile_commands=["USER root", "ENTRYPOINT []", "CMD []"],
)
CASE = "SPE10-MOD01-01"
DECK = Path(".data/spe10", CASE + ".DATA")
PERM = DECK.parent / "include/SPE10-MOD01-PERM.inc"
SILENT = ["--output-mode=none", "--enable-ecl-output=false"]


def select_gpu(base, trace):
    """Check for GPU CPR with AMG on the first ten intervals before the full run."""
    import json
    import re
    import subprocess
    import tempfile

    test = DECK.with_name("PROBE.DATA")
    source = DECK.read_text()
    assert source.count("799*10") == 1
    test.write_text(source.replace("799*10", "9*10"))
    probes = []
    custom = {
        "solver": "bicgstab",
        "tol": 0.01,
        "maxiter": 300,
        "verbosity": 0,
        "preconditioner": {"type": "ilu0", "relaxation": 1.0},
    }
    Path("cusparse.json").write_text(json.dumps(custom))
    success = []
    for name in ("cpr_trueimpes", "cusparse.json", "ilu0", "dilu"):
        flags = [
            "--threads-per-process=1",
            "--linear-solver-accelerator=gpu",
            "--matrix-add-well-contributions=true",
            "--linear-solver=" + name,
        ]
        if name in ("dilu", "ilu0"):
            flags.append("--linear-solver-max-iter=300")
        with tempfile.TemporaryDirectory() as output:
            cmd = ["flow", str(test), "--output-dir=" + output, *flags, *SILENT]
            try:
                p = subprocess.run(
                    cmd,
                    check=False,
                    text=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    timeout=45,
                    errors="replace",
                )
            except subprocess.TimeoutExpired:
                probes.append({"options": flags, "timeout_s": 45})
                continue
        lines = [
            x.strip()
            for x in p.stdout.splitlines()
            if re.search(
                r"amgx|hypre|amg backend|error:|gpu: nvidia|simulation time:|overall linear iterations:",
                x,
                re.IGNORECASE,
            )
        ]
        diagnostic = {"options": flags, "exit": p.returncode, "messages": lines[-12:]}
        print("Probe", diagnostic, flush=True)
        probes.append(diagnostic)
        if p.returncode != 0:
            print(p.stdout[-500:], flush=True)
            continue
        if "GPU: NVIDIA H100" not in p.stdout:
            raise RuntimeError("Expected GPU execution on an H100")
        duration = float(re.search(r"Simulation time:\s+([0-9.]+)", p.stdout)[1])
        success.append((duration, name, flags))
        if name == "cpr_trueimpes":
            break
    if not success:
        raise RuntimeError("No GPU solver completed the probe")
    _, name, flags = min(success)
    markers = {"cusparse.json": (), "ilu0": ("(in ILU update)", "(in ILU apply)")}.get(
        name, ("DILU update", "DILU apply")
    )
    # Trace the diagnostic interval only. Avoid profiling any full history or trial.
    with tempfile.TemporaryDirectory() as output:
        cmd = ["flow", str(test), "--output-dir=" + output, *flags, *SILENT]
        check = base["measure"](cmd, trace, gpu_markers=markers)
    kernels = (
        ("bsrsv2_solve_lower", "bsrsv2_solve_upper", "bsrilu02_solve")
        if name == "cusparse.json"
        else ("cuSolveLower", "cuSolveUpper")
    )
    activity = base["profile"](Path("kernels.tsv"), kernels=kernels)
    evidence = {
        "probe_100_days": probes,
        "verification_100_days": check,
        "cupti": activity,
        "cusparse_json": custom,
    }
    return flags, markers, evidence


def history_progress(out, stop):
    import time

    start = time.monotonic()
    while not stop.wait(45):
        path = Path(out, CASE + ".UNSMRY")
        count = path.read_bytes().count(b"SEQHDR") if path.exists() else 0
        print(
            "Flow reports started",
            count,
            "elapsed",
            round(time.monotonic() - start),
            flush=True,
        )


def check_history(path):
    import csv
    import math

    with path.open() as f:
        rows = list(csv.DictReader(f))
    if [float(row["day"]) for row in rows] != list(range(10, 8001, 10)):
        raise ValueError("Expected all ten-day reports up to day 8000")
    for name in (
        "FOPR",
        "FGPR",
        "FGIR",
        "FOPT",
        "FGPT",
        "FGIT",
        "FPR",
        "WBHP_GI01",
        "WBHP_OP01",
    ):
        if not all(math.isfinite(float(row[name])) for row in rows):
            raise ValueError("Missing or invalid " + name)


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(8192, 8192),
    timeout=2250,
    max_containers=1,
    scaledown_window=2,
)
def benchmark(files: dict[str, bytes], repeats: int):
    import hashlib
    import json
    import os
    import runpy
    import statistics
    import subprocess
    import sys
    import tempfile
    import threading
    import time

    start = time.monotonic()
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        for name, content in files.items():
            path = Path(name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        sys.path.insert(0, tmp)
        from run import export

        base = runpy.run_path("flow_base.py")
        measure = base["measure"]
        os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        cuda = Path("/usr/local/cuda")
        cupti = cuda / "extras" / "CUPTI"
        trace = Path(tmp, "trace.so")
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-shared",
                "-fPIC",
                "-O2",
                "flow_trace.cpp",
                f"-I{cuda}/include",
                f"-I{cupti}/include",
                f"-L{cupti}/lib64",
                f"-L{cuda}/lib64",
                f"-Wl,-rpath,{cupti}/lib64:{cuda}/lib64",
                "-lcupti",
                "-o",
                trace,
            ],
            check=True,
        )
        smi = subprocess.check_output(
            [
                "nvidia-smi",
                "--query-gpu=name,memory.total,driver_version",
                "--format=csv,noheader",
            ],
            text=True,
        ).strip()
        cpu = {
            k.strip(): v.strip()
            for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
            if ":" in line
            for k, v in [line.split(":", 1)]
            if k.strip() in {"vendor_id", "cpu family", "model"}
        }
        meta = {
            "case": CASE,
            "image": OPM,
            "cpu": cpu,
            "gpu": smi,
            "report_steps": 800,
            "end_day": 8000,
            "version": subprocess.check_output(["flow", "--version"], text=True).strip(),
            "deck_sha256": hashlib.sha256(DECK.read_bytes()).hexdigest(),
            "include_sha256": hashlib.sha256(PERM.read_bytes()).hexdigest(),
        }
        print(meta, flush=True)
        if not smi.startswith("NVIDIA H100"):
            raise RuntimeError(f"Expected H100, got {smi}")
        gpu_flags, markers, evidence = select_gpu(base, trace)
        configs = {
            "cpu": [
                "--threads-per-process=1",
                "--linear-solver-accelerator=cpu",
                "--linear-solver=cprw",
            ],
            "gpu": gpu_flags,
        }
        for mode, flags in configs.items():
            info = dict(meta, options=flags, runs=[])
            with tempfile.TemporaryDirectory() as output:
                cmd = ["flow", str(DECK), "--output-dir=" + output, *flags]
                print("Full history", mode, flags, flush=True)
                stop = threading.Event()
                monitor = threading.Thread(
                    target=history_progress, args=(output, stop), daemon=True
                )
                monitor.start()
                try:
                    info["with_output"] = measure(cmd, gpu_markers=markers)
                finally:
                    stop.set()
                    monitor.join()
                if mode == "gpu":
                    info.update(evidence)
                dest = Path(output, CASE + ".csv")
                export(Path(output, CASE), dest)
                check_history(dest)
                print(mode, "with output", info["with_output"]["wall_s"], flush=True)
                yield mode, dest.read_bytes(), json.dumps(info, indent=2)
            for i in range(repeats):
                budget = 2200 - (time.monotonic() - start)
                estimate = max(r["wall_s"] for r in (info["runs"] or [info["with_output"]]))
                if budget < 1.15 * estimate:
                    print("Worker time cap reached", flush=True)
                    break
                with tempfile.TemporaryDirectory() as output:
                    cmd = [
                        "flow",
                        str(DECK),
                        "--output-dir=" + output,
                        *info["options"],
                        *SILENT,
                    ]
                    trial = measure(cmd, gpu_markers=markers)
                    if any(Path(output).glob("*.UN*")):
                        raise ValueError("Unexpected binary output")
                info["runs"].append(trial)
                for field in ("wall_s", "simulation_s", "linear_s", "peak_rss_kib"):
                    info["median_" + field] = statistics.median(r[field] for r in info["runs"])
                print(
                    mode,
                    "trial",
                    i + 1,
                    trial["wall_s"],
                    "elapsed",
                    time.monotonic() - start,
                    flush=True,
                )
                yield mode, None, json.dumps(info, indent=2)


@app.local_entrypoint()
def main(repeats: int = 3):
    import runpy

    if not 1 <= repeats <= 3:
        raise ValueError("Expected 1–3 repeats")
    fetch = runpy.run_path("bench/fetch.py")
    files = {}
    for path in (DECK, PERM):
        data = path.read_bytes()
        if fetch["blob_id"](data) != fetch["FILES"][str(path.relative_to(".data"))]:
            raise ValueError("Input hash mismatch for " + str(path))
        files[str(path)] = data
    files["run.py"] = Path("bench/flow/run.py").read_bytes()
    files["flow_base.py"] = Path("bench/blackoil/flow.py").read_bytes()
    files["flow_trace.cpp"] = Path("bench/blackoil/flow_trace.cpp").read_bytes()
    for mode, history, metrics in benchmark.remote_gen(files, repeats):
        base = Path("results/model1", "flow-" + mode, CASE)
        base.parent.mkdir(parents=True, exist_ok=True)
        if history:
            base.with_suffix(".csv").write_bytes(history)
        base.with_suffix(".json").write_text(metrics + "\n")
        print("Saved", base)
