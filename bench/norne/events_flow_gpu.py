"""GPU DILU on the same input as events_flow.py, including day 502 (--winter)."""

import hashlib
import json
import os
import runpy
import statistics
import subprocess
import sys
import tempfile
import time
import zlib
from contextlib import chdir
from pathlib import Path

import modal

app = modal.App("darcy-norne-252-flow-gpu")
HELPER = "bench/blackoil/flow.py"
image = (
    runpy.run_path(HELPER)["image"] if modal.is_local() else modal.Image.debian_slim()
)
DECK = "NORNE_ATW2013.DATA"
OUT = Path(".data/norne-252-flow-gpu")
ARCHIVE = Path("results/norne/events")
SILENT = ["--output-mode=none", "--enable-ecl-output=false"]
COMMAND = [
    "flow",
    DECK,
    "--linear-solver=dilu",
    "--linear-solver-accelerator=gpu",
    "--matrix-add-well-contributions=true",
    "--threads-per-process=1",
]


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=800,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def benchmark(files, repeats, limit=420):
    start = time.monotonic()
    with tempfile.TemporaryDirectory() as tmp, chdir(tmp):
        for name, chunk in files.items():
            p = Path(name)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(zlib.decompress(chunk))
        helper = runpy.run_path(HELPER)
        measure = helper["measure"]  # Verifies H100, DILU update/apply and no fallback.
        os.environ.update(
            OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"
        )
        cpu = {
            k.strip(): v.strip()
            for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
            if ":" in line
            for k, v in [line.split(":", 1)]
            if k.strip() in {"vendor_id", "cpu family", "model"}
        }
        smi = subprocess.check_output(
            [
                "nvidia-smi",
                "--query-gpu=name,memory.total,driver_version",
                "--format=csv,noheader",
            ],
            text=True,
        ).strip()
        version = subprocess.check_output(["flow", "--version"], text=True).strip()
        print(version, cpu, smi, flush=True)
        if Path("device_memory.py").exists():
            with runpy.run_path("device_memory.py")["sample"]() as memory:
                measured = measure(COMMAND)
            measured["vram"] = memory
        else:
            measured = measure(COMMAND)
        meta = {
            "version": version,
            "image": helper["OPM"],
            "cpu": cpu,
            "gpu": smi,
            "worker": {"cpu_cores": 4, "memory_mib": 16384},
            "command": COMMAND,
            "timed_options": SILENT,
            "with_output": measured,
            "trials": [],
        }
        print("warmup", meta["with_output"], flush=True)
        blobs = {
            ext: zlib.compress(Path(DECK).with_suffix(ext).read_bytes(), 1)
            for ext in (".SMSPEC", ".UNSMRY")
        }
        for i in range(repeats):
            if (
                i
                and time.monotonic()
                - start
                + 1.3 * max(t["wall_s"] for t in meta["trials"])
                > limit
            ):
                break
            with tempfile.TemporaryDirectory() as output:
                trial = measure([*COMMAND, "--output-dir=" + output, *SILENT])
                if any(Path(output).glob("*.UN*")):
                    raise ValueError("Unexpected binary output in timed run")
            meta["trials"].append(trial)
            print("trial", i + 1, trial, flush=True)
        return meta, blobs


def summarize(days, cpu, folder, archive):
    sys.path.insert(0, str(Path.cwd()))
    from bench.flow.run import arrays

    base = folder / DECK
    meta = json.loads((folder / "timing.json").read_text())
    histories = runpy.run_path("bench/norne/extended_flow.py")["histories"]
    steps, rows, units = histories(base, arrays, set(cpu["reports"][-1]), days=days)
    if len(steps) != meta["with_output"]["steps"]:
        raise ValueError("Unexpected Flow GPU substep count")
    if units != cpu["units"]:
        raise ValueError("Summary units differ from Flow CPU")
    if [r["TIME"] for r in rows] != [r["TIME"] for r in cpu["reports"]]:
        raise ValueError("Mismatched report dates")
    trials = meta["trials"]
    if not trials:
        raise ValueError("Missing timed runs")
    if days[-1] == 502:
        meta["water_accounting"] = runpy.run_path("bench/norne/events_flow.py")[
            "winter_totals"
        ](steps)
    meta.update(
        scope="Flow GPU DILU, one thread, native timesteps. Accuracy uses the output-enabled warm-up. Fresh timed processes omit ECL output. Differences are GPU minus CPU Flow 2024.10.",
        units=units,
        reports=rows,
        endpoints=[s["TIME"] for s in steps],
        binary_sha256={
            ext: hashlib.sha256(base.with_suffix("." + ext).read_bytes()).hexdigest()
            for ext in ("SMSPEC", "UNSMRY")
        },
        medians={
            k: statistics.median(t[k] for t in trials)
            for k in (
                "wall_s",
                "simulation_s",
                "assembly_s",
                "linear_s",
                "peak_rss_kib",
            )
        },
        signed_final_errors={
            k: v - cpu["reports"][-1][k] for k, v in rows[-1].items() if k != "TIME"
        },
        max_wbhp_error_bar={
            key: max(
                abs(a[key] - b[key]) for a, b in zip(rows, cpu["reports"], strict=True)
            )
            for key in rows[-1]
            if key.startswith("WBHP_")
        },
    )
    path = archive / "flow_gpu.json"
    path.write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    print(path, meta["medians"], meta["max_wbhp_error_bar"])


@app.local_entrypoint()
def main(
    repeats: int = 3,
    cached: bool = False,
    sea: bool = False,
    reopen: bool = False,
    winter: bool = False,
    full: bool = False,
):
    if full:
        if any((sea, reopen, winter, cached)):
            raise ValueError("Use --full alone")
        src = runpy.run_path("bench/norne/full_flow.py")
        files = src["payload"]()
        files[HELPER] = zlib.compress(Path(HELPER).read_bytes())
        files["device_memory.py"] = zlib.compress(
            Path("bench/norne/device_memory.py").read_bytes()
        )
        meta, blobs = benchmark.remote(files, 0)
        meta["manifest_sha256"] = runpy.run_path("bench/norne/fetch.py")["MANIFEST"]
        meta["input_sha256"] = {
            k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
            for k in (DECK, src["SCHEDULE"])
        }
        folder = Path(".data/norne-full-flow-gpu")
        folder.mkdir(parents=True, exist_ok=True)
        for ext, blob in blobs.items():
            (folder / DECK).with_suffix(ext).write_bytes(zlib.decompress(blob))
        (folder / "timing.json").write_text(json.dumps(meta, indent=2) + "\n")
        return
    if not 1 <= repeats <= 3:
        raise ValueError("Expected 1 to 3 trials")
    flow = runpy.run_path("bench/norne/events_flow.py")
    horizon = "winter" if winter else "reopen" if reopen else "sea" if sea else None
    days = flow[horizon.upper() + "_DAYS"] if horizon else flow["DAYS"]
    folder = OUT.with_name(f"norne-{days[-1]}-flow-gpu")
    archive = ARCHIVE.with_name(horizon) if horizon else ARCHIVE
    manifest = runpy.run_path("bench/norne/fetch.py")["MANIFEST"]
    ref = archive / "flow.json"
    if not ref.exists() and (not (reopen or winter) or cached):
        raise ValueError("Run events_flow.py with the same horizon first")
    if not cached:
        files = flow["inputs"](sea, reopen, winter)
        files[HELPER] = zlib.compress(Path(HELPER).read_bytes())
        meta, blobs = benchmark.remote(files, repeats, 770 if winter else 420)
        meta["manifest_sha256"] = manifest
        meta["input_sha256"] = {
            k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
            for k in (DECK, runpy.run_path("bench/norne/flow.py")["SCHEDULE"])
        }
        folder.mkdir(parents=True, exist_ok=True)
        for ext, blob in blobs.items():
            (folder / DECK).with_suffix(ext).write_bytes(zlib.decompress(blob))
        (folder / "timing.json").write_text(json.dumps(meta, indent=2) + "\n")
    if not ref.exists():
        print(
            f"Saved GPU output. Re-run with --{horizon} --cached after the CPU reference finishes."
        )
        return
    cpu = json.loads(ref.read_text())
    meta = json.loads((folder / "timing.json").read_text())
    if cpu["manifest_sha256"] != manifest or meta["manifest_sha256"] != manifest:
        raise ValueError("Unexpected reference manifest")
    if (reopen or winter) and cpu["with_output"]["input_sha256"] != meta[
        "input_sha256"
    ]:
        raise ValueError("Different CPU and GPU Flow inputs")
    summarize(days, cpu, folder, archive)
