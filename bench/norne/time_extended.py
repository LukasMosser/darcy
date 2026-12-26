"""Paired one-core timing through day 143 or day 252 (--events). Run via modal run bench/norne/time_extended.py."""

import json
import math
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

app = modal.App("darcy-norne-143-paired")
base = runpy.run_path("bench/norne/time_history.py") if modal.is_local() else {}
image = base["image"] if base else modal.Image.debian_slim()
OUT = Path("results/norne/extended")


def inputs(events=False):
    # Preserve the exact CPU build, original deck and source fingerprint of
    # the existing paired runner. Only Flow's schedule changes between runs.
    files, digest, manifest = base["inputs"]()
    extended = runpy.run_path(
        "bench/norne/events_flow.py" if events else "bench/norne/extended_flow.py"
    )["inputs"]()
    for name, chunk in extended.items():
        files["flow/" + name] = chunk
    return files, digest, manifest


def rust_trial(root, measure, command, steps):
    usage, log = measure(root, command)
    data = json.loads(log)
    accepted = [row["TIME"] for row in data["reports"]]
    if (
        data["active"] != 44431
        or data["accepted"] != len(accepted)
        or accepted[-1] != steps[-1]
        or not set(steps).issubset(accepted)
    ):
        raise ValueError("Darcy omitted a required substep endpoint")
    if data["gpu_assemblies"] or data["cycles"]:
        raise ValueError("Expected a CPU-only run")
    print(command, usage, data["simulation_s"], flush=True)
    return {**usage, **data}


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=750,
    max_containers=1,
    retries=0,
    scaledown_window=2,
)
def benchmark(files, steps, repeats, build, cmd, env):
    with tempfile.TemporaryDirectory() as tmp, chdir(tmp):
        root = Path(tmp)
        for name, chunk in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(chunk))
        Path("steps.txt").write_text(" ".join(map(str, steps)))
        os.environ.update(env)
        helper = runpy.run_path("bench/norne/history_flow.py")
        start = time.monotonic()
        subprocess.run(build, check=True, timeout=180)
        elapsed = time.monotonic() - start

        def version(*args):
            return subprocess.check_output(args, text=True).strip()

        cpu = {}
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines():
            key, _, value = line.partition(":")
            if key.strip() in ("vendor_id", "cpu family", "model"):
                cpu[key.strip()] = value.strip()

        def pair(darcy_first):
            result = {}
            for solver in ("darcy", "flow") if darcy_first else ("flow", "darcy"):
                if solver == "darcy":
                    result[solver] = rust_trial(root, helper["measure"], cmd, steps)
                else:
                    result[solver] = helper["trial"](root / "flow", helper["SILENT"])[0]
            return result

        return {
            "cpu": cpu,
            "worker": {"cpu_cores": 1, "memory_mib": 4096},
            "environment": env,
            "build": {
                "command": build,
                "elapsed_s": elapsed,
                "rustc": version("rustc", "-V"),
                "cargo": version("cargo", "-V"),
            },
            "flow": version("flow", "--version"),
            "package": version(
                "dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"
            ),
            "commands": {"darcy": cmd, "flow": [*helper["FLOW"], *helper["SILENT"]]},
            "endpoints": steps,
            "warmup": pair(False),
            "trials": [pair(i % 2 == 0) for i in range(repeats)],
        }


def summarize(result, reference, events=False):
    sys.path.insert(0, str(Path.cwd()))
    from bench.norne.extended_compare import compare_reports

    if result["package"] != reference["with_output" if events else "timing"]["package"]:
        raise ValueError("Different Flow build from the seven-report reference")
    expected = reference["with_output"]
    baseline = result["warmup"]["darcy"]
    days = [row["TIME"] for row in reference["reports"]]
    result["errors"] = compare_reports(baseline, reference, days)
    metrics = (*base["METRICS"], "assembly_s")
    for pair in [result["warmup"], *result["trials"]]:
        if any(
            pair["flow"][k] != expected[k]
            for k in ("steps", "newton", "linear", "exit")
        ):
            raise ValueError("Timed Flow work differs from the archived run")
        if any(
            pair["darcy"][k] != baseline[k]
            for k in (
                "accepted",
                "rejected",
                "newton",
                "linear",
                "reports",
                "completions",
                "initial",
            )
        ):
            raise ValueError("Non-reproducible Darcy simulation")
        for run in pair.values():
            if any(not math.isfinite(run[k]) or run[k] <= 0 for k in metrics):
                raise ValueError("Invalid timing or peak memory")
    result["medians"] = {
        name: {
            k: statistics.median(pair[name][k] for pair in result["trials"])
            for k in metrics
        }
        for name in ("darcy", "flow")
    }


@app.local_entrypoint()
def main(repeats: int = 3, events: bool = False):
    if not 1 <= repeats <= 5:
        raise ValueError("Choose 1 to 5 trial pairs")
    folder = OUT.parent / "events" if events else OUT
    reference = json.loads((folder / "flow.json").read_text())
    files, digest, manifest = inputs(events)
    if manifest != reference["manifest_sha256"]:
        raise ValueError("Reference input revision differs")
    steps = [r["TIME"] for r in reference["substeps"]]
    cmd = [
        *base["DARCY"],
        "--intervals",
        str(len(reference["reports"])),
        "--endpoints",
        "steps.txt",
    ]
    result = benchmark.remote(files, steps, repeats, base["BUILD"], cmd, base["ENV"])
    cache = Path(".data") / (
        "norne-252-paired.json" if events else "norne-143-paired.json"
    )
    cache.write_text(json.dumps(result))
    summarize(result, reference, events)
    result.update(
        source_sha256=digest,
        manifest_sha256=manifest,
        scope=[
            "One CPU worker and one host thread. After a Flow-first warm-up pair, measured fresh processes alternate which solver goes first, starting with Darcy.",
            "Darcy reads the original deck and emits JSON. Flow reads the schedule copy described in flow.json with ECL and log file output disabled. Only the Flow substep end times are supplied to Darcy. Darcy may subdivide a step on convergence failure.",
            "Process time includes startup, setup, simulation and exit. Provisioning, input staging, compilation and output analysis are excluded. Internal timer scopes may differ. Flow rounds these times to 0.01 s.",
        ],
    )
    output = folder / "paired.json"
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(output, result["medians"])
