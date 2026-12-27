"""Bounded, single-H100 study. Sources can come from an isolated staging tree."""

import hashlib
import json
import os
import runpy
import subprocess as sp
import tempfile
import time
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-all")
image = (
    runpy.run_path("bench/blackoil/darcy.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
DECK = "NORNE_ATW2013.DATA"


def payload(root, scale):
    src = [Path("Cargo.toml"), Path("Cargo.lock"), Path("build.rs")]
    for pattern in ["src/**/*.rs", "cuda/*.cu", "cuda/*.cuh"]:
        src.extend(p.relative_to(root) for p in root.glob(pattern))
    files = {str(k): (root / k).read_bytes() for k in src}
    sha = hashlib.sha256(
        b"".join(k.encode() + b"\0" + files[k] for k in sorted(files))
    ).hexdigest()
    for p in (root / "tests").iterdir():
        if p.suffix in (".rs", ".DATA"):
            files[str(p.relative_to(root))] = p.read_bytes()
    fetch = runpy.run_path("bench/norne/fetch.py")
    for name, expected in fetch["inputs"]().items():
        data = Path(".data/norne", name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(name)
        files[name] = data
    files["device_memory.py"] = Path("bench/norne/device_memory.py").read_bytes()
    if scale:
        for path in (
            "bench/scale/run.py",
            ".data/scale/TARBERT.DATA",
            ".data/scale/NESS.DATA",
        ):
            files[path] = Path(path).read_bytes()
    return {k: zlib.compress(v, 1) for k, v in files.items()}, sha, fetch["MANIFEST"]


def trial(flags, export, debug):
    cmd = [
        "target/release/darcy-history",
        DECK,
        "--all",
        "--reports-only",
        "--gpu",
        *flags,
    ]
    if export:
        cmd += ["--cells", "final.csv"]
    if debug:
        cmd += ["--verbose", "--checkpoint", "last.rst", "--checkpoint-every", "5"]
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as log:
        start = time.monotonic()
        with sp.Popen(cmd, stdout=out, stderr=log) as p:
            _, status, usage = os.wait4(p.pid, 0)
            elapsed = time.monotonic() - start
            p.returncode = os.waitstatus_to_exitcode(status)
        log.seek(0)
        lines = log.read().decode(errors="replace").splitlines()
        if p.returncode:
            print(
                "Last accepted:",
                [x for x in lines if x.startswith("accepted day")][-2:],
                flush=True,
            )
            print("Failure:", lines[-8:], flush=True)
            return {"failed": True, "command": cmd, "tail": lines[-500:]}
        out.seek(0)
        result = json.load(out)
    result.update(process_s=elapsed, peak_rss_kib=usage.ru_maxrss, command=cmd)
    if (
        len(result["reports"]) != 247
        or result["reports"][-1]["TIME"] != 3312
        or result["active"] != 44431
    ):
        raise ValueError("Incomplete Norne history")
    print(
        "Norne",
        {
            k: result[k]
            for k in (
                "process_s",
                "simulation_s",
                "transport_s",
                "peak_rss_kib",
                "accepted",
                "rejected",
                "newton",
                "linear",
                "inventory_error",
            )
        },
        flush=True,
    )
    return result


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=505,
    max_containers=1,
    single_use_containers=True,
)
def worker(files, mode, scale, repeats, tests):
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        for name, chunk in files.items():
            path = Path(name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(chunk))
        os.environ.update(CUDA_ARCH="sm_90", OMP_NUM_THREADS="1", DARCY_AMG_THREADS="1")
        meta = {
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
        }
        print(meta, flush=True)
        args = ["--locked", "--release", "--features", "cuda"]
        sp.run(["cargo", "build", *args, "--bins"], check=True)
        if tests:
            test = sp.run(
                ["cargo", "test", "--no-fail-fast", *args],
                check=False,
                stdout=sp.PIPE,
                stderr=sp.STDOUT,
            )
            yield "tests", test.stdout
            print(
                "CUDA test exit",
                test.returncode,
                test.stdout.decode(errors="replace")[-900:],
                flush=True,
            )
            test.check_returncode()
        if scale:
            run = sp.run(
                ["python3", "bench/scale/run.py", "--engine", "gpu", "--repeats", "3"],
                check=True,
            )
            for f in Path("results/scale/gpu").glob("*"):
                yield "scale/" + f.name, f.read_bytes()
            print("Sector exit", run.returncode, flush=True)
        sample = runpy.run_path("device_memory.py")["sample"]
        experiments = ("fast", "adaptive") if mode == "paired" else (mode,)
        for experiment in experiments:
            flags = {
                "fast": ["--newton-only", "--max-dt", "3"],
                "pilot": ["--newton-only", "--max-dt", "3"],
                "adaptive": [],
                "daily": ["--tracer-max-dt", "1"],
            }[experiment]
            for i in range(
                1 if mode == "paired" and experiment == "adaptive" else repeats
            ):
                with sample() as memory:
                    data = trial(flags, i == 0, experiment == "pilot")
                data["vram"] = memory
                print("VRAM", memory, flush=True)
                data.update(meta)
                yield (
                    f"{experiment}/run-{i}.json",
                    zlib.compress(json.dumps(data, allow_nan=False).encode(), 1),
                )
                if "failed" in data:
                    if Path("last.rst").exists():
                        yield (
                            f"{experiment}/last.rst",
                            zlib.compress(Path("last.rst").read_bytes(), 1),
                        )
                    raise RuntimeError(f"Darcy failed during {experiment} run {i}")
                if i == 0:
                    yield (
                        f"{experiment}/final.csv",
                        zlib.compress(Path("final.csv").read_bytes(), 1),
                    )


@app.local_entrypoint()
def main(
    root: str = ".",
    mode: str = "adaptive",
    scale: bool = False,
    repeats: int = 1,
    tests: bool = False,
):
    if mode not in ("adaptive", "pilot", "daily", "fast", "paired") or repeats not in (
        1,
        2,
        3,
    ):
        raise ValueError("Check mode and repeats")
    files, sha, manifest = payload(Path(root), scale)
    dest = Path(".data/norne-full") / mode / sha[:12]
    dest.mkdir(parents=True, exist_ok=True)
    print(dest, flush=True)
    for name, data in worker.remote_gen(files, mode, scale, repeats, tests):
        if name.startswith("scale/"):
            path = Path("results/scale/gpu", Path(name).name)
            path.parent.mkdir(parents=True, exist_ok=True)
        else:
            path = dest / name
            if "/" in name:
                experiment, filename = name.split("/")
                path = Path(".data/norne-full") / experiment / sha[:12] / filename
                path.parent.mkdir(exist_ok=True, parents=True)
            if name.endswith(".json"):
                report = json.loads(zlib.decompress(data))
                report.update(source_sha256=sha, manifest_sha256=manifest)
                data = json.dumps(report, indent=2, allow_nan=False).encode() + b"\n"
            elif name.endswith((".csv", ".rst")):
                data = zlib.decompress(data)
        path.write_bytes(data)
        print(path, len(data), flush=True)
