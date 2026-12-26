"""Paired first-interval CPU benchmark. Run via modal run bench/norne/time_history.py."""

import hashlib
import json
import math
import os
import runpy
import statistics
import subprocess
import tempfile
import time
import zlib
from contextlib import chdir
from pathlib import Path

import modal

app = modal.App("darcy-norne-history-paired")
image = (
    runpy.run_path("bench/norne/time_init.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
DECK = "NORNE_ATW2013.DATA"
DARCY = ["target/release/darcy-history", DECK]
BUILD = ["cargo", "build", "--locked", "--release", "--bin", "darcy-history"]
ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "DARCY_AMG_THREADS": "1",
}
OUT = Path("results/norne/history")
METRICS = ("process_s", "setup_s", "simulation_s", "linear_s", "peak_rss_kib")


def rust_trial(root, measure):
    proc, log = measure(root, DARCY)
    fields = json.loads(log)
    if (
        fields["active"] != 44431
        or not fields["reports"]
        or fields["reports"][-1]["TIME"] != 8.0
    ):
        raise ValueError("Unexpected Norne case or report date")
    if fields["accepted"] != len(fields["reports"]):
        raise ValueError("Missing Darcy reports")
    if any(
        not math.isfinite(x) for report in fields["reports"] for x in report.values()
    ):
        raise ValueError("Nonfinite Darcy report")
    print(DARCY, proc, fields["simulation_s"], flush=True)
    return {**proc, **fields}


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=420,
    max_containers=1,
    retries=0,
    scaledown_window=2,
)
def benchmark(files, repeats):
    with tempfile.TemporaryDirectory() as tmp, chdir(tmp):
        root = Path(tmp)
        for name, chunk in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(chunk))
        os.environ.update(ENV)
        base = runpy.run_path("bench/norne/history_flow.py")
        start = time.monotonic()
        subprocess.run(BUILD, check=True, timeout=180)
        build_s = time.monotonic() - start

        def version(cmd):
            return subprocess.check_output(cmd, text=True).strip()

        cpu = {}
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines():
            key, _, value = line.partition(":")
            if key.strip() in ("vendor_id", "cpu family", "model"):
                cpu[key.strip()] = value.strip()

        def pair():
            darcy = rust_trial(root, base["measure"])
            flow = base["trial"](root / "flow", base["SILENT"])[0]
            return {"darcy": darcy, "flow": flow}

        return {
            "cpu": cpu,
            "worker": {"cpu_cores": 1, "memory_mib": 4096},
            "environment": ENV,
            "build": {
                "command": BUILD,
                "elapsed_s": build_s,
                "rustc": version(["rustc", "-V"]),
                "cargo": version(["cargo", "-V"]),
            },
            "flow": version(["flow", "--version"]),
            "package": version(
                ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"]
            ),
            "commands": {"darcy": DARCY, "flow": [*base["FLOW"], *base["SILENT"]]},
            "warmup": pair(),
            "trials": [pair() for _ in range(repeats)],
        }


def inputs():
    fetch = runpy.run_path("bench/norne/fetch.py")
    history = runpy.run_path("bench/norne/history_flow.py")
    src = [Path(p) for p in ("Cargo.toml", "Cargo.lock", "build.rs")] + list(
        Path("src").rglob("*.rs")
    )
    # Use the same source fingerprint as the H100 runs. The CPU build
    # omits the cuda Cargo feature, so it requires no CUDA toolkit.
    src.extend(Path("cuda").glob("*.cu*"))
    code = {str(p): p.read_bytes() for p in src}
    sha = hashlib.sha256(
        b"".join(k.encode() + b"\0" + code[k] for k in sorted(code))
    ).hexdigest()
    for path in ("bench/norne/history_flow.py", "bench/flow/Dockerfile"):
        code[path] = Path(path).read_bytes()
    files = {k: zlib.compress(v, 1) for k, v in code.items()}
    # Flow sees the exact cutoff and report requests used for the binary reference.
    for name, data in history["inputs"]().items():
        files["flow/" + name] = data
    for name, expected in fetch["inputs"]().items():
        data = Path(".data/norne", name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Changed input {name}")
        files[name] = zlib.compress(data, 1)
    return files, sha, fetch["MANIFEST"]


def summarize(result, reference):
    if result["package"] != reference["timing"]["package"]:
        raise ValueError("Different Flow package from the day-eight reference")
    expected = reference["default"]["with_output"]
    for pair in [result["warmup"], *result["trials"]]:
        if any(
            pair["flow"][k] != expected[k]
            for k in ("steps", "newton", "linear", "exit")
        ):
            raise ValueError("Flow work differs from the archived history")
        for run in pair.values():
            if any(not math.isfinite(run[k]) or run[k] <= 0 for k in METRICS):
                raise ValueError("Invalid trial timing or memory")
    result["medians"] = {
        name: {
            k: statistics.median(pair[name][k] for pair in result["trials"])
            for k in METRICS
        }
        for name in ("darcy", "flow")
    }


@app.local_entrypoint()
def main(repeats: int = 3):
    if not 1 <= repeats <= 5:
        raise ValueError("Choose 1 to 5 trial pairs")
    files, digest, manifest = inputs()
    result = benchmark.remote(files, repeats)
    reference = json.loads((OUT / "flow.json").read_text())
    summarize(result, reference)
    result.update(
        source_sha256=digest,
        manifest_sha256=manifest,
        scope=[
            "One CPU worker. One excluded warm-up pair then alternating fresh Darcy and Flow processes, Darcy first each time. Elapsed process time includes startup, setup, simulation and exit.",
            "Darcy reads the original case and stops at the first history date, emitting its JSON summary. Flow reads the first interval copy described in flow.json with ECL and log files disabled.",
            "Solver-reported timing categories can differ in scope. Flow reports internal timings to 0.01 seconds. Provisioning, compilation, input staging and output analysis are excluded.",
        ],
    )
    output = OUT / "paired.json"
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(output, result["medians"])
