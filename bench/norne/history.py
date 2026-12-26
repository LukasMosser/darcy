"""Benchmark the first Norne interval on one Modal H100. Run history_flow.py first."""

import hashlib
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

app = modal.App("darcy-norne-history")
image = (
    runpy.run_path("bench/blackoil/darcy.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
OUT = Path(".data/norne-8")
REFERENCE = Path(".data/norne-8-flow")
RESULTS = Path("results/norne/history")
DECK = "NORNE_ATW2013.DATA"


def payload():
    fetch = runpy.run_path("bench/norne/fetch.py")
    files = {
        name: Path(name).read_bytes()
        for name in ["Cargo.toml", "Cargo.lock", "build.rs"]
    }
    for p in [*Path("src").rglob("*.rs"), *Path("cuda").glob("*.cu*")]:
        files[str(p)] = p.read_bytes()
    code = hashlib.sha256(
        b"".join(k.encode() + b"\0" + files[k] for k in sorted(files))
    ).hexdigest()
    for name in (
        "small.DATA",
        "water.DATA",
        "corner.DATA",
        "blackoil.rs",
        "water.rs",
        "history.rs",
    ):
        p = Path("tests", name)
        files[str(p)] = p.read_bytes()
    for name, expected in fetch["inputs"]().items():
        data = Path(".data/norne", name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Changed input {name}")
        files[name] = data
    return {k: zlib.compress(v, 1) for k, v in files.items()}, code, fetch["MANIFEST"]


def trial(mode, flags, export=False):
    cmd = ["target/release/darcy-history", DECK, *flags]
    if mode == "gpu":
        cmd.append("--gpu-linear")
    if export:
        cmd += ["--cells", "final.csv", "--verbose"]
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as log:
        start = time.monotonic_ns()
        proc = sp.Popen(cmd, stdout=out, stderr=log)
        _, status, cost = os.wait4(proc.pid, 0)
        elapsed = (time.monotonic_ns() - start) * 1e-9
        proc.returncode = os.waitstatus_to_exitcode(status)
        log.seek(0)
        if proc.returncode:
            raise RuntimeError(f"{cmd}: {log.read().decode()[-2400:]}")
        out.seek(0)
        data = json.load(out)
    if (
        data["active"] != 44431
        or data["reports"][-1]["TIME"] != 8
        or ((mode == "gpu") != (data["levels"] > 1 and data["cycles"] > 0))
    ):
        raise ValueError(f"Unexpected result for {cmd}: {data}")
    data.update(process_s=elapsed, peak_rss_kib=cost.ru_maxrss)
    print(
        mode,
        flags,
        "export" if export else "timing",
        *[
            data[k]
            for k in (
                "process_s",
                "simulation_s",
                "linear_s",
                "newton",
                "linear",
                "levels",
                "cycles",
            )
        ],
        flush=True,
    )
    return data


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=280,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def run(files, repeat):
    os.chdir(tempfile.mkdtemp())
    for name, data in files.items():
        p = Path(name)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(zlib.decompress(data))
    os.environ.update(CUDA_ARCH="sm_90", DARCY_AMG_THREADS="1", OMP_NUM_THREADS="1")
    info = {
        "host_cpu": {
            k.strip(): v.strip()
            for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
            if ":" in line
            for k, v in [line.split(":", 1)]
            if k.strip() in ("model", "cpu family", "vendor_id")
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
    }
    print(info, flush=True)
    sp.run(
        [
            "cargo",
            "build",
            "--locked",
            "--release",
            "--features=cuda",
            "--bin",
            "darcy-history",
        ],
        check=True,
    )
    if repeat:
        sp.run(
            [
                "cargo",
                "test",
                "--locked",
                "--release",
                "--features=cuda",
                "--test=blackoil",
                "--test=water",
                "--test=history",
            ],
            check=True,
        )
    modes = ("gpu", "cpu")
    exports = {}
    for mode in modes:
        info[mode] = {"trials": []}
        for name, flags in [("default", []), ("one_day", ["--max-dt", "1"])]:
            if repeat == 0 and (mode == "cpu" or flags):
                continue
            result = trial(mode, flags, True)
            del result["process_s"], result["peak_rss_kib"]
            info[mode][name] = result
            exports[mode + "_" + name] = zlib.compress(
                Path("final.csv").read_bytes(), 1
            )
    for i in range(repeat):
        for mode in modes[:: 1 if i % 2 == 0 else -1]:
            sample = trial(mode, [])
            for metric in ("reports", "completions", "initial"):
                if sample.pop(metric) != info[mode]["default"][metric]:
                    raise ValueError(f"{mode} {metric} changed between runs")
            info[mode]["trials"].append(sample)
    return info, exports


@app.local_entrypoint()
def main(repeat: int = 3):
    """Use --repeat 0 for a single GPU validation with no published measurements."""
    if not 0 <= repeat <= 5:
        raise ValueError("Expected 0..5 timing pairs")
    sys.path.insert(0, str(Path.cwd()))
    from bench.norne.history_compare import compare

    files, code, manifest = payload()
    info, exports = run.remote(files, repeat)
    info.update(
        manifest_sha256=manifest,
        source_sha256=code,
        scope="Same H100 worker, 4 CPU cores, 16 GiB. Single-threaded host. Fresh processes after separate accuracy exports. GPU linear_s includes transfers. Setup includes CUDA initialization and graph construction.",
    )
    OUT.mkdir(exist_ok=True)
    for key, data in exports.items():
        path = OUT / (key + ".csv")
        path.write_bytes(zlib.decompress(data))
        mode, name = key.split("_", 1)
        folder = REFERENCE if name == "default" else REFERENCE / "one-day"
        metrics = compare(path, folder / Path(DECK).with_suffix(".UNRST"))
        info[mode][name]["errors"] = metrics
        print(key, metrics["pressure"], info[mode][name]["inventory_error"])
    if repeat:
        for mode in ("gpu", "cpu"):
            block = info[mode]
            block["medians"] = {
                k: statistics.median(r[k] for r in block["trials"])
                for k in (
                    "process_s",
                    "setup_s",
                    "simulation_s",
                    "linear_s",
                    "peak_rss_kib",
                )
            }
            print(mode, block["medians"])
        result = RESULTS / "h100.json"
    else:
        result = OUT / "smoke.json"
    result.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
