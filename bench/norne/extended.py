"""Run Norne on one H100 host through day 143, 252, 341, 360 or 502, including CPU controls."""

import json
import math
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
    "host_wells": ["--gpu-host-wells"],
    "host_tracer": ["--gpu-host-tracer"],
    "assembly": ["--gpu-assembly"],
    "adaptive": ["--gpu"],
    "verify_adaptive": ["--verify-assembly"],
    "field_quarter": ["--gpu", "--field-tracer", "--tracer-max-dt", "0.25"],
    "previous": ["--gpu", "--field-tracer", "--tracer-max-dt", "0.5"],
    "newton": ["--gpu", "--newton-only"],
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


def horizon(events, sea, reopen, winter):
    """Return the last day and original DATES count for each study."""
    if winter:
        return 502, 40
    if reopen:
        return 360, 29
    if sea:
        return 341, 27
    return (252, 19) if events else (143, 7)


def trial(mode, events, export=False, *, sea=False, reopen=False, winter=False):
    last, intervals = horizon(events, sea, reopen, winter)
    matched = mode not in (
        "adaptive",
        "legacy",
        "newton",
        "previous",
        "field_quarter",
        "verify_adaptive",
    )
    flags = FLAGS["assembly" if not events and mode == "gpu" else mode]
    if sea and not winter and mode == "adaptive":
        flags = FLAGS["previous" if reopen else "newton"]
    cmd = [
        "target/release/darcy-history",
        "NORNE_ATW2013.DATA",
        "--intervals",
        str(intervals),
        *(["--endpoints", "steps.txt"] if matched else []),
        *flags,
    ]
    if export:
        if events and mode != "gpu":
            cmd.extend(["--cells", f"states/day-{last}.csv"])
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
                "gpu_well_solves",
                "max_well_difference",
                "gpu_tracer_steps",
                "max_tracer_difference",
                "transport_s",
                "update_s",
                "max_update_difference",
                "gpu_assemblies",
                "max_matrix_difference",
                "max_residual_difference",
            )
        },
        flush=True,
    )
    if data["active"] != 44431 or data["reports"][-1]["TIME"] != last:
        raise ValueError("Incomplete simulation")
    if (mode != "cpu") != (data["cycles"] > 0 and data["levels"] > 1):
        raise ValueError("Unexpected CPR-AMG counters")
    if data["gpu_assemblies"] != (
        data["assemblies"] if mode not in ("cpu", "linear") else 0
    ):
        raise ValueError("Missing GPU assemblies")
    device_update = (
        mode in ("host_wells", "host_tracer")
        or "--gpu" in flags
        or "--verify-assembly" in flags
    )
    if sea:
        device_transport = "--gpu" in flags or "--verify-assembly" in flags
        device_wells = device_transport or mode == "host_tracer"
        transported = sum(row["TIME"] > 252 for row in data["reports"])
        if data["gpu_tracer_steps"] != (transported if device_transport else 0):
            raise ValueError("Unexpected CUDA transport step count")
        if device_wells != (data["gpu_well_solves"] > 0):
            raise ValueError("Unexpected device well solves")
        if data["gpu_damping_updates"] != (data["gpu_updates"] if device_wells else 0):
            raise ValueError("Unexpected device damping")
        if max(r["sea_balance_error"] for r in data["reports"]) > 1e-9:
            raise ValueError("Tracer balance failed")
    if data["gpu_updates"] != (data["newton"] if device_update else 0):
        raise ValueError("Unexpected Newton update count")
    if matched:
        times = [r["TIME"] for r in data["reports"]]
        expected = list(map(float, Path("steps.txt").read_text().split()))
        # A rejected Newton step can add a midpoint but must not skip a target.
        if winter and data["rejected"]:
            targets = set(expected)
            times = [t for t in times if t in targets]
        if times != expected:
            raise ValueError("Substep endpoints differ from Flow")
    return data


def refine_endpoints(steps, cap):
    result = []
    for left, right in zip([0, *steps], steps):
        n = 1 if left < 252 else math.ceil((right - left) / cap)
        result.extend(left + (right - left) * i / n for i in range(1, n))
        result.append(right)
    return result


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
def run(
    files,
    steps,
    repeats,
    events,
    sea=False,
    strict=False,
    reopen=False,
    winter=False,
    sensitivity=False,
):
    os.chdir(tempfile.mkdtemp())
    for name, chunk in files.items():
        p = Path(name)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(zlib.decompress(chunk))
    if not sensitivity:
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
    if sensitivity:
        # Keep this untimed audit separate so it cannot warm up the benchmark.
        for mode in ("field_quarter", "verify_adaptive"):
            data = trial(mode, True, sea=True, winter=True)
            data["times"] = [r["TIME"] for r in data["reports"]]
            data["reports"] = [r for r in data["reports"] if r["report"]]
            meta[mode] = data
        return meta, {}
    if strict:
        # One accuracy run against the tighter Flow reference, without timing trials.
        meta["gpu"] = {"validation": trial("gpu", events, True, sea=True)}
        return meta, {
            "gpu": {
                p.name: zlib.compress(p.read_bytes(), 1)
                for p in Path("states").glob("day-*.csv")
            }
        }
    meta["verification"] = trial(
        "verify", events, sea=sea, reopen=reopen, winter=winter
    )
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
    if sea:
        modes = ["gpu", "host_wells", "host_tracer", "adaptive", "cpu"]
    if reopen:
        modes = ["gpu", "newton", "adaptive", "cpu"]
    if winter:
        modes = ["gpu", "previous", "adaptive", "cpu"]
    Path("states").mkdir(exist_ok=True)
    for mode in modes:
        validation = trial(mode, events, True, sea=sea, reopen=reopen, winter=winter)
        exports[mode] = {
            p.name: zlib.compress(p.read_bytes(), 1)
            for p in Path("states").glob("day-*.csv")
            if not events or mode == "gpu" or p.name == f"day-{int(steps[-1])}.csv"
        }
        meta[mode] = {"validation": validation, "trials": []}
    for i in range(repeats):
        for mode in modes:
            sample = trial(mode, events, sea=sea, reopen=reopen, winter=winter)
            for key in ("reports", "completions", "initial"):
                if sample.pop(key) != meta[mode]["validation"][key]:
                    raise ValueError(f"Nonrepeatable {key} in {mode}")
            meta[mode]["trials"].append(sample)
        modes = modes[1:] + modes[:1]
    if sea and not winter:
        # Keep the identical trajectory to day 252. Subdivide only the
        # water-injection and subsequent gas-injection intervals.
        meta["refinement"] = {}
        for limit in (1, 0.5, 0.25) if reopen else (10, 5, 2, 1):
            refined = refine_endpoints(steps, limit)
            Path("steps.txt").write_text(" ".join(map(str, refined)))
            sample = trial("gpu", events, sea=True, reopen=reopen)
            meta["refinement"][str(limit)] = {
                **(
                    {
                        "reports": [
                            {
                                k: r[k]
                                for k in (
                                    "TIME",
                                    "FTPTSEA",
                                    "FTPRSEA",
                                    "FTPCSEA",
                                    "FTITSEA",
                                    "FPR",
                                )
                            }
                            for r in sample["reports"]
                            if r["report"]
                        ]
                    }
                    if reopen
                    else {}
                ),
                "endpoints": refined,
                "final": sample["reports"][-1],
                "accepted": sample["accepted"],
                "rejected": sample["rejected"],
                "gpu_tracer_steps": sample["gpu_tracer_steps"],
                "max_balance_error": max(
                    row["sea_balance_error"] for row in sample["reports"]
                ),
            }
    return meta, exports


@app.local_entrypoint()
def main(
    repeats: int = 3,
    events: bool = False,
    sea: bool = False,
    strict: bool = False,
    reopen: bool = False,
    winter: bool = False,
    sensitivity: bool = False,
):
    """Zero repeats audits replay. --winter --sensitivity audits independent steps."""
    sys.path.insert(0, str(Path.cwd()))
    from bench.norne.extended_compare import compare_reports
    from bench.norne.history_compare import compare

    if sensitivity and not winter:
        raise ValueError("Use --sensitivity with --winter")
    if not 0 <= repeats <= 5:
        raise ValueError("Use 0 through 5 repeats")
    archive = RESULTS.parent / "events" if events else RESULTS
    raw = OUT.parent / "norne-252" if events else OUT
    reopen = reopen or winter
    if reopen and strict:
        raise ValueError("Use --strict for the day-341 comparison only")
    sea = sea or strict or reopen
    if sea:
        events = True
        archive = RESULTS.parent / "sea"
        raw = OUT.parent / "norne-341"
    if reopen:
        archive = RESULTS.parent / "reopen"
        raw = OUT.parent / "norne-360"
    if winter:
        archive = RESULTS.parent / "winter"
        raw = OUT.parent / "norne-502"
    reference_dir = raw.with_name(raw.name + "-flow")
    if strict:
        archive = archive / "strict"
        raw = raw.with_name("norne-341-strict")
        reference_dir = reference_dir.with_name("norne-341-flow-strict")
    reference = json.loads((archive / "flow.json").read_text())
    days = [int(r["TIME"]) for r in reference["reports"]]
    steps = [r["TIME"] for r in reference["substeps"]]
    files, source, manifest = base["payload"]()
    if manifest != reference["manifest_sha256"]:
        raise ValueError("Different input manifest")
    info, exports = run.remote(
        files, steps, repeats, events, sea, strict, reopen, winter, sensitivity
    )
    raw.mkdir(parents=True, exist_ok=True)
    info.update(
        source_sha256=source,
        manifest_sha256=manifest,
        scope="One Modal worker, 4 CPU cores, 16 GiB, one host thread. The audit and per-mode accuracy runs precede rotating-order fresh processes. Timings exclude worker creation, compilation and CSV export. The reference supplies only substep end times.",
    )
    if sensitivity:
        info["scope"] = (
            "Independent H100 runs with the same 0.25-day cap. Field feedback control and per-producer CPU/CUDA verification. No timing trials or replay."
        )
        info.pop("endpoints")
        (archive / "sensitivity.json").write_text(
            json.dumps(info, indent=2, allow_nan=False) + "\n"
        )
        return
    if strict:
        info["scope"] = (
            "Single H100 validation with cell exports at the tighter CPU Flow run's substep endpoints. No timing trials."
        )
    (raw / "timing.json").write_text(json.dumps(info, allow_nan=False))
    if repeats or strict:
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
                    reference_dir / f"day-{d}" / "NORNE_ATW2013.UNRST",
                    sea=sea,
                    seqnum=i,
                    day=d,
                )
                for i, d in enumerate(days, 1)
                if not events or mode == "gpu" or d == days[-1]
            }
            if strict:
                continue
            entry["medians"] = {
                key: statistics.median(t[key] for t in entry["trials"])
                for key in (TIMES + ("transport_s",) if sea else TIMES)
            }
            print(mode, entry["medians"], entry["errors"]["signed_final_errors"])
        result = archive / "h100.json"
    else:
        result = raw / "audit.json"
    result.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
