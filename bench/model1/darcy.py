"""Reproducible H100 runs for the pinned model 1 deck."""

import json
import runpy
from pathlib import Path

import modal

app = modal.App("darcy-model1")
image = (
    runpy.run_path("bench/blackoil/darcy.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
CASE = "SPE10-MOD01-01"
DECK = ".data/spe10/" + CASE + ".DATA"
GAS_CASES = ("SPE1CASE1", "SPE1CASE2", "SPE3CASE1", "SPE3CASE2", "SPE9")


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=420,
    max_containers=1,
    single_use_containers=True,
)
def run(files, flags, seconds, repeat, test, ablation, regression):
    import hashlib
    import os
    import shlex
    import shutil
    import statistics
    import subprocess as sp
    import tempfile
    import time

    os.chdir(tempfile.mkdtemp())
    for name, b in files.items():
        p = Path(name)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b)
    os.environ.update(CUDA_ARCH="sm_90", OMP_NUM_THREADS="1")
    smi = sp.check_output(
        [
            "nvidia-smi",
            "--query-gpu=name,memory.total,driver_version",
            "--format=csv,noheader",
        ],
        text=True,
    ).strip()
    print(smi, flush=True)
    sp.run(
        ["cargo", "build", "--locked", "--release", "--features=cuda", "--bins"],
        check=True,
    )
    if test:
        sp.run(
            [
                "cargo",
                "test",
                "--locked",
                "--release",
                "--features=cuda",
                "--test=blackoil",
                "--test=water",
            ],
            check=True,
        )
        if shutil.which("compute-sanitizer"):
            for method in ("cpr-amg", "cpr-aggregation"):
                sp.run(
                    [
                        "compute-sanitizer",
                        "--tool",
                        "memcheck",
                        "--error-exitcode",
                        "99",
                        "target/release/darcy-cuda",
                        DECK,
                        "0.001",
                        "--no-output",
                        "--preconditioner",
                        method,
                    ],
                    check=True,
                    timeout=50,
                )
    cpu = {
        k.strip(): v.strip()
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
        if ":" in line
        for k, v in [line.split(":", 1)]
        if k.strip() in ("model", "cpu family", "vendor_id")
    }
    common = {
        "cpu": cpu,
        "gpu": smi,
        "cuda": "12.8.1",
        "rustc": sp.check_output(["rustc", "-V"], text=True).strip(),
        "include_sha256": hashlib.sha256(
            files[".data/spe10/include/SPE10-MOD01-PERM.inc"]
        ).hexdigest(),
        "deck_sha256": hashlib.sha256(files[DECK]).hexdigest(),
        "source_sha256": hashlib.sha256(
            b"".join(
                name.encode() + b"\0" + files[name]
                for name in sorted(files)
                if not name.startswith((".data/", "tests/"))
            )
        ).hexdigest(),
    }

    def timed(mode, opts, limit=seconds, deck=DECK):
        cmd = ["target/release/darcy" + ("-cuda" if mode == "gpu" else ""), deck] + opts
        with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
            start = time.monotonic()
            p = sp.Popen(
                ["timeout", "-k", "2", str(limit)] + cmd, stdout=out, stderr=err
            )
            _, status, usage = os.wait4(p.pid, 0)
            wall = time.monotonic() - start
            p.returncode = os.waitstatus_to_exitcode(status)
            out.seek(0)
            err.seek(0)
            log = err.read().decode()
            csv = out.read().decode()
        data = [json.loads(line) for line in log.splitlines() if line.startswith("{")]
        if "--verbose" in opts or p.returncode:
            print(log[:580], " ... ", log[-850:], flush=True)
        meta = {
            "process_s": wall,
            "peak_rss_kib": usage.ru_maxrss,
            "user_s": usage.ru_utime,
            "kernel_s": usage.ru_stime,
            "exit": p.returncode,
        }
        if "--verbose" in opts:
            steps = [
                line.split() for line in log.splitlines() if line.startswith("day ")
            ]
            meta.update(
                last_attempt_start_day=float(steps[-1][1]) if steps else None,
                linear_failures=sum(line[-1] == "3" for line in steps),
            )
        print(mode, opts, meta, data[-1:] if data else log[-220:], flush=True)
        if p.returncode and repeat:
            raise RuntimeError("simulation did not finish")
        return data, meta, csv

    if regression:
        checks = {}
        for case in GAS_CASES:
            deck = f".data/{case[:4].lower()}/{case}.DATA"
            trial, m, csv = timed("gpu", ["--preconditioner", "cpr-amg"], deck=deck)
            if m["exit"] or not trial:
                raise RuntimeError(f"CPR regression failed on {case}")
            checks[case] = (csv, dict(trial[0], **m))
        return checks
    if ablation:
        trials = []
        for method, short in [
            ("cpr-amg", True),
            ("cpr-aggregation", True),
            ("dilu", True),
            ("cpr-aggregation", False),
        ]:
            opt = ["--preconditioner", method, "--no-output"]
            if short:
                opt = ["10", *opt, "--verbose"]
            trial, m, _ = timed("gpu", opt)
            if m["exit"] not in (0, 124):
                raise RuntimeError(f"unexpected failure in {method}")
            trials.append(dict(flags=opt, **m, stats=trial[0] if trial else None))
        return {"ablation": (None, dict(common, timeout_s=seconds, trials=trials))}
    if not repeat:
        for arg in flags.split(","):
            timed("gpu", shlex.split(arg))
        return {}
    records = {}
    for mode in ["gpu", "cpu"]:
        opt = shlex.split(flags) if mode == "gpu" else []
        res, m, csv = timed(mode, opt + ["--blocks", "1,2000"])
        meta = dict(common, flags=opt, with_output=dict(res[0], **m), runs=[])
        for _ in range(repeat):
            trial, w, _ = timed(mode, opt + ["--no-output"])
            meta["runs"].append(dict(trial[0], **w))
        warm, _, _ = timed(
            mode,
            opt + ["--no-output", "--repeat", str(repeat + 1)],
            limit=seconds * (repeat + 1),
        )
        meta.update(
            first=warm[0],
            warm=warm[1:],
            median_warm_s=statistics.median(r["wall_s"] for r in warm[1:]),
            median_process_s=statistics.median(r["process_s"] for r in meta["runs"]),
        )
        records["darcy-" + mode] = (csv, meta)
    return records


@app.local_entrypoint()
def main(
    flags: str = "--blackoil --preconditioner cpr-amg",
    seconds: int = 40,
    repeat: int = 0,
    test: bool = False,
    ablation: bool = False,
    regression: bool = False,
):
    if (
        not 0 <= repeat <= 3
        or not 1 <= seconds <= 120
        or sum((ablation, regression, bool(repeat))) > 1
    ):
        raise ValueError()
    fetch = runpy.run_path("bench/fetch.py")
    paths = [
        Path(x)
        for x in [
            "build.rs",
            "Cargo.lock",
            "Cargo.toml",
            "tests/small.DATA",
            "tests/water.DATA",
        ]
    ]
    paths += [
        *Path("src").rglob("*.rs"),
        *Path("cuda").glob("*.cu*"),
        *Path("tests").glob("*.rs"),
    ]
    for path, expected in fetch["FILES"].items():
        if "MOD01" in path or (
            regression and (path.startswith("spe9/") or Path(path).stem in GAS_CASES)
        ):
            p = Path(".data", path)
            if fetch["blob_id"](p.read_bytes()) != expected:
                raise ValueError(path)
            paths.append(p)
    results = run.remote(
        {str(p): p.read_bytes() for p in paths},
        flags,
        seconds,
        repeat,
        test,
        ablation,
        regression,
    )
    if regression:
        check_gas(results)
        return
    for mode, (csv, data) in results.items():
        base = Path("results/model1", mode)
        base.mkdir(parents=True, exist_ok=True)
        if csv is not None:
            (base / (CASE + ".csv")).write_text(csv)
        (base / (CASE + ".json")).write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n"
        )


def check_gas(results):
    """Check all common reports against the previously archived Flow CPU histories."""
    import sys
    from tempfile import TemporaryDirectory

    sys.path.insert(0, str(Path.cwd()))
    from bench.blackoil.compare import ROOT, check_flow, check_stats, compare, history

    with TemporaryDirectory() as tmp:
        for name, (csv, stats) in results.items():
            path = Path(tmp, name + ".csv")
            path.write_text(csv)
            reference = history(ROOT / "flow-cpu" / path.name)
            check_stats(
                name, "darcy-gpu", {"with_output": stats}, len(reference["day"])
            )
            for row in compare(name, "flow-cpu", history(path), reference):
                check_flow(row)
            print(name, stats["gpu_cpr"], stats["report_steps"], "reports passed")
