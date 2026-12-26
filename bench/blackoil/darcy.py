"""From repo root run modal run bench/blackoil/darcy.py"""

import json
from pathlib import Path

import modal

app = modal.App("darcy-blackoil")
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .apt_install("ca-certificates", "curl", "build-essential")
    .run_commands(
        "curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain 1.88.0"
    )
    .env(
        {
            "PATH": "/root/.cargo/bin:/usr/local/cuda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
        }
    )
)


CASES = "SPE1CASE1,SPE1CASE2,SPE3CASE1,SPE3CASE2,SPE9"


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=600,
    max_containers=1,
    single_use_containers=True,
    scaledown_window=2,
)
def benchmark(files: dict[str, bytes], cases: list[str], repeats: int, test: bool, probe: bool):
    import hashlib
    import os
    import shutil
    import statistics
    import subprocess as sp
    import tempfile
    import time

    os.chdir(tempfile.mkdtemp())
    for name, data in files.items():
        path = Path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    os.environ.update(CUDA_ARCH="sm_90", OMP_NUM_THREADS="1")
    gpu = sp.check_output(
        ["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"],
        text=True,
    ).strip()
    print(gpu, flush=True)
    sp.run(["cargo", "build", "--release", "--locked", "--features=cuda", "--bins"], check=True)
    if test:
        sp.run(
            [
                "cargo",
                "test",
                "--release",
                "--locked",
                "--features=cuda",
                "--test=water",
                "--test=blackoil",
            ],
            check=True,
        )
        if shutil.which("compute-sanitizer"):
            for path in ("tests/small.DATA", ".data/spe9/SPE9.DATA"):
                if Path(path).exists():
                    sp.run(
                        [
                            "compute-sanitizer",
                            "--tool",
                            "memcheck",
                            "--error-exitcode",
                            "99",
                            "target/release/darcy-cuda",
                            path,
                            "1",
                            "--blackoil",
                            "--no-output",
                        ],
                        check=True,
                        timeout=90,
                    )
    cpu = {
        k.strip(): v.strip()
        for k, v in (
            line.split(":", 1)
            for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
            if ":" in line
        )
        if k.strip() in ("model name", "cpu family", "model", "vendor_id")
    }
    meta = {
        "cpu": cpu,
        "gpu": gpu,
        "rustc": sp.check_output(["rustc", "-V"], text=True).strip(),
        "cuda": "12.8.1",
        "host_cores": 4,
        "precision": "f64",
    }
    meta["source_sha256"] = hashlib.sha256(
        b"".join(
            name.encode() + b"\0" + files[name]
            for name in sorted(files)
            if not name.startswith((".data/", "tests/"))
        )
    ).hexdigest()
    records = {}
    for case in cases:
        deck = next(Path(".data").rglob(case + ".DATA"))

        def run(mode, output=False, warm=False, *, deck=deck, case=case):
            command = ["target/release/darcy" + ("-cuda" if mode == "gpu" else ""), str(deck)]
            if mode == "gpu":
                command.append("--blackoil")
            if probe:
                command.append("--verbose")
            if not output:
                command.append("--no-output")
            if warm:
                command += ["--repeat", str(repeats + 1)]
            with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
                start = time.monotonic()
                proc = sp.Popen(command, stdout=stdout, stderr=stderr)
                _, status, usage = os.wait4(proc.pid, 0)
                wall = time.monotonic() - start
                proc.returncode = os.waitstatus_to_exitcode(status)
                stdout.seek(0)
                stderr.seek(0)
                csv = stdout.read().decode()
                log = stderr.read().decode()
            if proc.returncode:
                print(case, mode, log[-2300:], flush=True)
                raise RuntimeError(f"{case} failed on {mode}")
            if probe:
                for line in log.splitlines():
                    if line.startswith("day ") and "status 0" not in line:
                        print(case, line, flush=True)
            values = [json.loads(row) for row in log.splitlines() if row.startswith("{")]
            if len(values) != (repeats + 1 if warm else 1):
                raise RuntimeError(f"Missing statistics for {case}")
            if warm:
                return values, None
            return dict(
                values[0],
                process_s=wall,
                user_s=usage.ru_utime,
                kernel_s=usage.ru_stime,
                peak_rss_kib=usage.ru_maxrss,
            ), csv

        results = {}
        for mode in ["gpu"] if probe else ["cpu", "gpu"]:
            stats, csv = run(mode, True)
            print(case, mode, stats, flush=True)
            results[mode] = dict(
                meta,
                deck_sha256=hashlib.sha256(deck.read_bytes()).hexdigest(),
                with_output=stats,
                runs=[],
            )
            if not probe:
                records[f"darcy-{mode}/{case}.csv"] = csv
        if not probe:
            for i in range(repeats):
                for mode in ("cpu", "gpu") if i % 2 == 0 else ("gpu", "cpu"):
                    results[mode]["runs"].append(run(mode)[0])
            for mode, info in results.items():
                warm, _ = run(mode, warm=True)
                info.update(
                    first=warm[0],
                    warm=warm[1:],
                    median_warm_s=statistics.median(r["wall_s"] for r in warm[1:]),
                )
                info["median_process_s"] = statistics.median(r["process_s"] for r in info["runs"])
                print(case, mode, info["median_process_s"], info.get("median_warm_s"), flush=True)
                records[f"darcy-{mode}/{case}.json"] = (
                    json.dumps(info, indent=2, allow_nan=False) + "\n"
                )
    return records


@app.local_entrypoint()
def main(
    cases: str = CASES,
    repeats: int = 3,
    test: bool = False,
    probe: bool = False,
):
    import runpy

    fetch = runpy.run_path("bench/fetch.py")
    names = cases.split(",")
    if not set(names) <= set(CASES.split(",")) or len(names) != len(set(names)):
        raise ValueError(f"Choose distinct cases from {CASES}")
    if repeats < 1 or repeats > 7:
        raise ValueError("Select 1–7 repeats")
    paths = [
        Path(p)
        for p in ("Cargo.toml", "Cargo.lock", "build.rs", "tests/small.DATA", "tests/water.DATA")
    ]
    paths += [*Path("src").rglob("*.rs"), *Path("cuda").glob("*.cu*"), *Path("tests").glob("*.rs")]
    for name, expected in fetch["FILES"].items():
        path = Path(".data", name)
        if path.stem in names or ("SPE9" in names and path.parent.name == "spe9"):
            if fetch["blob_id"](path.read_bytes()) != expected:
                raise ValueError(f"Input hash mismatch for {name}")
            paths.append(path)
    if not set(names) <= {p.stem for p in paths if p.suffix == ".DATA"}:
        raise ValueError("Unknown case")
    files = {str(p): p.read_bytes() for p in paths}
    for name, data in benchmark.remote(files, names, repeats, test, probe).items():
        p = Path("results/blackoil", name)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(data)
