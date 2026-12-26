"""Run Norne through the seventh report on one H100 host, including CPU controls."""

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
    "linear": ["--gpu-linear"],
    "cpu": [],
}
TIMES = (
    "process_s",
    "setup_s",
    "simulation_s",
    "assembly_s",
    "linear_s",
    "peak_rss_kib",
)


def trial(mode, export=False):
    cmd = [
        "target/release/darcy-history",
        "NORNE_ATW2013.DATA",
        "--intervals",
        "7",
        "--endpoints",
        "steps.txt",
        *FLAGS[mode],
    ]
    if export:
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
                "gpu_assemblies",
                "max_matrix_difference",
                "max_residual_difference",
            )
        },
        flush=True,
    )
    if data["active"] != 44431 or data["reports"][-1]["TIME"] != 143:
        raise ValueError("Incomplete simulation")
    if (mode != "cpu") != (data["cycles"] > 0 and data["levels"] > 1):
        raise ValueError("Unexpected CPR-AMG counters")
    if data["gpu_assemblies"] != (
        data["assemblies"] if mode in ("gpu", "verify") else 0
    ):
        raise ValueError("Missing GPU assemblies")
    return data


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=350,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def run(files, steps, repeats):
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
    meta["verification"] = trial("verify")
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
    modes = ["gpu", "linear", "cpu"]
    for mode in modes:
        validation = trial(mode, True)
        exports[mode] = {
            p.name: zlib.compress(p.read_bytes(), 1)
            for p in Path("states").glob("day-*.csv")
        }
        meta[mode] = {"validation": validation, "trials": []}
    for i in range(repeats):
        for mode in modes:
            sample = trial(mode)
            for key in ("reports", "completions", "initial"):
                if sample.pop(key) != meta[mode]["validation"][key]:
                    raise ValueError(f"Nonrepeatable {key} in {mode}")
            meta[mode]["trials"].append(sample)
        modes = modes[1:] + modes[:1]
    return meta, exports


@app.local_entrypoint()
def main(repeats: int = 3):
    """Zero repeats runs only the full per-Newton assembly audit."""
    sys.path.insert(0, str(Path.cwd()))
    from bench.norne.extended_compare import DAYS, compare, compare_reports

    if not 0 <= repeats <= 5:
        raise ValueError("Use 0 through 5 repeats")
    reference = json.loads((RESULTS / "flow.json").read_text())
    steps = [r["TIME"] for r in reference["substeps"]]
    files, source, manifest = base["payload"]()
    if manifest != reference["manifest_sha256"]:
        raise ValueError("Different input manifest")
    info, exports = run.remote(files, steps, repeats)
    OUT.mkdir(parents=True, exist_ok=True)
    info.update(
        source_sha256=source,
        manifest_sha256=manifest,
        scope="One Modal worker, 4 CPU cores, 16 GiB, one host thread. The audit and per-mode accuracy runs precede rotating-order fresh processes. Timings exclude worker creation, compilation and CSV export. The reference supplies only substep end times.",
    )
    if repeats:
        for mode, blobs in exports.items():
            entry = info[mode]
            folder = OUT / mode
            folder.mkdir(exist_ok=True)
            for name, chunk in blobs.items():
                (folder / name).write_bytes(zlib.decompress(chunk))
            entry["errors"] = compare_reports(entry["validation"], reference)
            entry["cell_errors"] = {
                str(d): compare(folder / f"day-{d}.csv", d) for d in DAYS
            }
            entry["medians"] = {
                key: statistics.median(t[key] for t in entry["trials"]) for key in TIMES
            }
            print(mode, entry["medians"], entry["errors"]["signed_final_errors"])
        result = RESULTS / "h100.json"
    else:
        result = OUT / "audit.json"
    result.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
