"""Run Norne through day 143 or 252 (--events) on one H100 host, including CPU controls."""

import json
import os
import runpy
import statistics
import subprocess as sp
import sys
import tempfile
import time
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-extended")
base = runpy.run_path("bench/norne/history.py") if modal.is_local() else {}
image = base["image"] if base else modal.Image.debian_slim()
OUT = Path(".data/norne-143")
RESULTS = Path("results/norne/extended")
FLAGS = {
    "verify": ["--verify-assembly"],
    "gpu": ["--gpu"],
    "assembly": ["--gpu-assembly"],
    "adaptive": ["--gpu"],
    "legacy": ["--gpu", "--legacy-steps"],
    "linear": ["--gpu-linear"],
    "cpu": [],
}
TIMES = (
    "process_s",
    "setup_s",
    "simulation_s",
    "assembly_s",
    "linear_s",
    "update_s",
    "peak_rss_kib",
)


def trial(mode, events, export=False):
    matched = mode not in ("adaptive", "legacy")
    flags = FLAGS["assembly" if not events and mode == "gpu" else mode]
    cmd = [
        "target/release/darcy-history",
        "NORNE_ATW2013.DATA",
        "--intervals",
        "19" if events else "7",
        *(["--endpoints", "steps.txt"] if matched else []),
        *flags,
    ]
    if export:
        if events and mode != "gpu":
            cmd.extend(["--cells", "states/day-252.csv"])
        else:
            cmd.extend(["--snapshots", "states"])
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as log:
        start = time.monotonic_ns()
        proc = sp.Popen(cmd, stdout=out, stderr=log)
        _, status, usage = os.wait4(proc.pid, 0)
        elapsed = (time.monotonic_ns() - start) * 1e-9
        proc.returncode = os.waitstatus_to_exitcode(status)
        log.seek(0)
        if proc.returncode:
            raise RuntimeError(f"{mode}: {log.read().decode()[-1400:]}")
        out.seek(0)
        data = json.load(out)
    data.update(process_s=elapsed, peak_rss_kib=usage.ru_maxrss)
    print(
        mode,
        "export" if export else "trial",
        {
            k: data[k]
            for k in (
                "process_s",
                "simulation_s",
                "assembly_s",
                "linear_s",
                "newton",
                "linear",
                "rejected",
                "accepted",
                "gpu_updates",
                "update_s",
                "max_update_difference",
                "gpu_assemblies",
                "max_matrix_difference",
                "max_residual_difference",
            )
        },
        flush=True,
    )
    if data["active"] != 44431 or data["reports"][-1]["TIME"] != (
        252 if events else 143
    ):
        raise ValueError("Incomplete simulation")
    if (mode != "cpu") != (data["cycles"] > 0 and data["levels"] > 1):
        raise ValueError("Unexpected CPR-AMG counters")
    if data["gpu_assemblies"] != (
        data["assemblies"] if mode not in ("cpu", "linear") else 0
    ):
        raise ValueError("Missing GPU assemblies")
    device_update = "--gpu" in flags or "--verify-assembly" in flags
    if data["gpu_updates"] != (data["newton"] if device_update else 0):
        raise ValueError("Unexpected Newton update count")
    if matched and [r["TIME"] for r in data["reports"]] != list(
        map(float, Path("steps.txt").read_text().split())
    ):
        raise ValueError("Substep endpoints differ from Flow")
    return data


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=480,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def run(files, steps, repeats, events):
    os.chdir(tempfile.mkdtemp())
    for name, chunk in files.items():
        p = Path(name)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(zlib.decompress(chunk))
    Path("steps.txt").write_text(" ".join(map(str, steps)))
    os.environ.update(CUDA_ARCH="sm_90", OMP_NUM_THREADS="1", DARCY_AMG_THREADS="1")
    meta = {
        "cpu_id": {
            k.strip(): v.strip()
            for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
            if ":" in line
            for k, v in [line.split(":", 1)]
            if k.strip() in ("model", "vendor_id", "cpu family")
        },
        "accelerator": sp.check_output(
            [
                "nvidia-smi",
                "--query-gpu=name,memory.total,driver_version",
                "--format=csv,noheader",
            ],
            text=True,
        ).strip(),
        "rustc": sp.check_output(["rustc", "-V"], text=True).strip(),
        "cuda": "12.8.1",
        "amg_threads": 1,
        "endpoints": steps,
    }
    print(meta, flush=True)
    sp.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--features=cuda",
            "--bin=darcy-history",
        ],
        check=True,
    )
    meta["verification"] = trial("verify", events)
    if not repeats:
        return meta, {}
    sp.run(
        [
            "cargo",
            "test",
            "--release",
            "--locked",
            "--features=cuda",
            "--test=blackoil",
            "--test=water",
            "--test=history",
        ],
        check=True,
    )
    exports = {}
    modes = (
        ["gpu", "assembly", "cpu", "adaptive", "legacy"]
        if events
        else ["gpu", "linear", "cpu"]
    )
    Path("states").mkdir(exist_ok=True)
    for mode in modes:
        validation = trial(mode, events, True)
        exports[mode] = {
            p.name: zlib.compress(p.read_bytes(), 1)
            for p in Path("states").glob("day-*.csv")
            if not events or mode == "gpu" or p.name == "day-252.csv"
        }
        meta[mode] = {"validation": validation, "trials": []}
    for i in range(repeats):
        for mode in modes:
            sample = trial(mode, events)
            for key in ("reports", "completions", "initial"):
                if sample.pop(key) != meta[mode]["validation"][key]:
                    raise ValueError(f"Nonrepeatable {key} in {mode}")
            meta[mode]["trials"].append(sample)
        modes = modes[1:] + modes[:1]
    return meta, exports


@app.local_entrypoint()
def main(repeats: int = 3, events: bool = False):
    """Zero repeats runs only the full per-Newton assembly audit."""
    sys.path.insert(0, str(Path.cwd()))
    from bench.norne.extended_compare import compare_reports
    from bench.norne.history_compare import compare

    if not 0 <= repeats <= 5:
        raise ValueError("Use 0 through 5 repeats")
    archive = RESULTS.parent / "events" if events else RESULTS
    raw = OUT.parent / "norne-252" if events else OUT
    reference = json.loads((archive / "flow.json").read_text())
    days = [int(r["TIME"]) for r in reference["reports"]]
    steps = [r["TIME"] for r in reference["substeps"]]
    files, source, manifest = base["payload"]()
    if manifest != reference["manifest_sha256"]:
        raise ValueError("Different input manifest")
    info, exports = run.remote(files, steps, repeats, events)
    raw.mkdir(parents=True, exist_ok=True)
    info.update(
        source_sha256=source,
        manifest_sha256=manifest,
        scope="One Modal worker, 4 CPU cores, 16 GiB, one host thread. The audit and per-mode accuracy runs precede rotating-order fresh processes. Timings exclude worker creation, compilation and CSV export. The reference supplies only substep end times.",
    )
    (raw / "timing.json").write_text(json.dumps(info, allow_nan=False))
    if repeats:
        for mode, blobs in exports.items():
            entry = info[mode]
            folder = raw / mode
            folder.mkdir(exist_ok=True)
            for name, chunk in blobs.items():
                (folder / name).write_bytes(zlib.decompress(chunk))
            entry["errors"] = compare_reports(entry["validation"], reference, days)
            entry["cell_errors"] = {
                str(d): compare(
                    folder / f"day-{d}.csv",
                    raw.with_name(raw.name + "-flow")
                    / f"day-{d}"
                    / "NORNE_ATW2013.UNRST",
                    seqnum=i,
                    day=d,
                )
                for i, d in enumerate(days, 1)
                if not events or mode == "gpu" or d == days[-1]
            }
            entry["medians"] = {
                key: statistics.median(t[key] for t in entry["trials"]) for key in TIMES
            }
            print(mode, entry["medians"], entry["errors"]["signed_final_errors"])
        result = archive / "h100.json"
    else:
        result = raw / "audit.json"
    result.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
