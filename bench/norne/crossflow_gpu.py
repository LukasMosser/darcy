"""Build once on CPU, then run the CUDA regression and accuracy suite on one H100."""

import hashlib
import json
import os
import runpy
import subprocess as sp
import time
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-crossflow-cuda")
image = (
    runpy.run_path("bench/blackoil/darcy.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
# Integration tests embed the absolute path of their CLI executable.
ROOT = Path("/tmp/darcy-verify")
BINS = ("darcy", "darcy-history", "darcy-cuda", "darcy-init")


def unpack(files):
    ROOT.mkdir(exist_ok=False)
    os.chdir(ROOT)
    os.environ.update(CUDA_ARCH="sm_90", OMP_NUM_THREADS="1", DARCY_AMG_THREADS="1")
    for name, blob in files.items():
        target = Path(name)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(zlib.decompress(blob))


@app.function(
    image=image,
    cpu=(4, 4),
    memory=(8192, 8192),
    timeout=240,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def build(files):
    unpack(files)
    result = sp.check_output(
        [
            "cargo",
            "test",
            "--release",
            "--features",
            "cuda",
            "--locked",
            "--no-run",
            "--message-format=json-render-diagnostics",
        ],
        text=True,
    )
    tests = []
    for entry in map(json.loads, result.splitlines()):
        if entry.get("executable") and entry["profile"]["test"]:
            tests.append(str(Path(entry["executable"]).relative_to(ROOT)))
    if not any("gas_startup-" in p for p in tests) or not any(
        "restart-" in p for p in tests
    ):
        raise ValueError("missing regression tests")
    if any(not Path("target/release", name).is_file() for name in BINS):
        sp.run(
            ["cargo", "build", "--release", "--features", "cuda", "--locked", "--bins"],
            check=True,
        )
    programs = tests + [f"target/release/{name}" for name in BINS]
    return tests, {p: zlib.compress(Path(p).read_bytes(), 1) for p in programs}


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(8192, 8192),
    timeout=130,
    max_containers=1,
    single_use_containers=True,
)
def benchmark(files, tests, programs, experiments):
    unpack(files)
    for p, data in programs.items():
        path = Path(p)
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(zlib.decompress(data))
        path.chmod(0o700)
    log = bytearray()
    failed = []
    for test in tests:
        output = sp.run([test], check=False, stdout=sp.PIPE, stderr=sp.STDOUT)
        log.extend(f"Running {test}\n".encode() + output.stdout)
        if output.returncode:
            failed.append(test)
    yield "tests.log", bytes(log)
    if failed:
        print("Test failures", failed, flush=True)
    sp.run(
        ["python3", "bench/scale/run.py", "--engine", "gpu", "--repeats", "3"],
        check=True,
    )
    for p in sorted(Path("results/scale/gpu").iterdir()):
        yield f"sectors/{p.name}", p.read_bytes()
    sample = runpy.run_path("device_memory.py")["sample"]
    info = {
        "device": sp.check_output(
            [
                "nvidia-smi",
                "--query-gpu=name,driver_version,memory.total",
                "--format=csv,noheader",
            ],
            text=True,
        ).strip(),
        "rustc": sp.check_output(["rustc", "--version"], text=True).strip(),
        "nvcc": sp.check_output(["nvcc", "--version"], text=True).splitlines()[-2],
        "cpu": Path("/proc/cpuinfo").read_text().splitlines()[:6],
        "binary_sha256": hashlib.sha256(
            Path("target/release/darcy-history").read_bytes()
        ).hexdigest(),
    }
    for key, flags in experiments.items():
        cmd = [
            "target/release/darcy-history",
            "NORNE_ATW2013.DATA",
            "--all",
            "--gpu",
            *flags,
        ]
        with sample() as memory, open("results.json", "w") as stream:
            start = time.monotonic()
            with sp.Popen(cmd, stdout=stream) as proc:
                _, status, usage = os.wait4(proc.pid, 0)
                elapsed = time.monotonic() - start
                proc.returncode = os.waitstatus_to_exitcode(status)
            if proc.returncode:
                print(f"{key} exit {proc.returncode}", flush=True)
                failed.append(key)
                continue
        raw = Path("results.json").read_bytes()
        data = json.loads(raw)
        if data["reports"][-1]["TIME"] != 3312 or data["gpu_assemblies"] == 0:
            raise ValueError("incomplete CUDA run")
        data.update(
            **info,
            vram=memory,
            command=cmd,
            process_s=elapsed,
            peak_rss_kib=usage.ru_maxrss,
            stdout_sha256=hashlib.sha256(raw).hexdigest(),
        )
        print(key, data["accepted"], data["rejected"], elapsed, flush=True)
        yield (
            f"{key}.json",
            zlib.compress(json.dumps(data, allow_nan=False).encode(), 1),
        )
    if failed:
        raise RuntimeError("CUDA regression failure")


@app.local_entrypoint()
def main(root: str = ".", modes: str = "event,replay,shutdown,fast"):
    source = runpy.run_path("bench/norne/full_gpu.py")
    options = runpy.run_path("bench/norne/crossflow_cpu.py")["MODES"]
    names = modes.split(",")
    if not set(names) <= options.keys() or len(names) != len(set(names)):
        raise ValueError("expected distinct study modes")
    requested = {key: options[key] for key in names}
    files, sha, manifest = source["payload"](Path(root), True)
    for name in ("steps.txt", "shut-steps.txt"):
        files[name] = zlib.compress(
            (Path("results/norne/pressure") / name).read_bytes()
        )
    if "refined" in requested:
        files["event-steps.txt"] = zlib.compress(
            Path("results/norne/crossflow/event-steps.txt").read_bytes()
        )
    tests, programs = build.remote(files)
    out = Path(".data/crossflow") / sha[:12] / "gpu"
    out.mkdir(exist_ok=True, parents=True)
    print(out, flush=True)
    for name, blob in benchmark.remote_gen(files, tests, programs, requested):
        path = out / name
        path.parent.mkdir(exist_ok=True, parents=True)
        if name.startswith("sectors/") or name.endswith(".log"):
            path.write_bytes(blob)
        else:
            report = json.loads(zlib.decompress(blob))
            report.update(source_sha256=sha, manifest_sha256=manifest)
            path.write_text(json.dumps(report, allow_nan=False) + "\n")
        print(path, flush=True)
