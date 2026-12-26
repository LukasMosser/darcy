"""Run the two self-contained FIELD decks with a prebuilt Darcy executable."""

import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import tempfile
import time
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def trial(command, output):
    with tempfile.TemporaryFile(mode="w+") as log:
        flags = ["--output", str(output)] if output else ["--no-output"]
        start = time.perf_counter()
        with subprocess.Popen(command + flags, stderr=log, stdout=log) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            elapsed = time.perf_counter() - start
            proc.returncode = os.waitstatus_to_exitcode(status)
        log.seek(0)
        text = log.read().strip()
        if proc.returncode:
            raise RuntimeError(f"{command}: {text[-1000:]}")
        rss = (
            usage.ru_maxrss // 1024
            if platform.system() == "Darwin"
            else usage.ru_maxrss
        )
        return {
            "wall_s": elapsed,
            "peak_rss_kib": rss,
            "darcy": json.loads(text.splitlines()[-1]),
        }


def trace_steps(command, result, output):
    """Capture CPU substeps separately from the timed trials for the Flow replay."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, output.name)
        report = subprocess.run(
            [*command, "--verbose", "--output", str(path)],
            capture_output=True,
            text=True,
            check=True,
        )
        if digest(path) != result["csv_sha256"]:
            raise RuntimeError("verbose run differs from the independent CPU export")
        days = re.findall(r"^accepted day ([\d.]+)$", report.stderr, re.MULTILINE)
        if len(days) != result["with_output"]["darcy"]["accepted_steps"]:
            raise RuntimeError("incomplete accepted timestep log")
        output.with_suffix(".steps").write_text(
            " ".join(str(float(day)) for day in days) + "\n"
        )


def command_for(engine, case):
    gpu = engine == "gpu"
    flags = ["--blackoil", "--preconditioner", "cpr-aggregation"] if gpu else []
    return [
        "target/release/darcy-cuda" if gpu else "target/release/darcy",
        f".data/scale/{case}.DATA",
        *flags,
        "--max-dt",
        "1",
        "--cnv",
        "0.0001",
        "--balance",
        "1e-7",
        "--linear-tol",
        "0.01",
    ]


def main(engine, repeats, revision, startup=False):
    gpu = engine == "gpu"
    if not gpu:
        os.environ["DARCY_AMG_THREADS"] = "1"
    root = Path("results/scale")
    target = (root / "startup" if startup else root) / engine
    target.mkdir(parents=True, exist_ok=True)
    files = [Path(p) for p in ("Cargo.toml", "Cargo.lock", "build.rs")]
    files += sorted(Path("src").rglob("*.rs"))
    if gpu:
        files += sorted(p for p in Path("cuda").rglob("*") if p.is_file())
    sources = {str(p): digest(p) for p in files if p.is_file()}
    machine = {
        "platform": platform.platform(),
        "arch": platform.machine(),
        "cpu": os.getenv("DARCY_CPU", platform.processor()),
        "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "source_sha256": hashlib.sha256(
            json.dumps(sources, sort_keys=True).encode()
        ).hexdigest(),
        "base_revision": revision,
        "amg_threads": os.getenv("DARCY_AMG_THREADS"),
        "engine": engine,
    }
    if gpu:
        machine["device"] = subprocess.check_output(
            [
                "nvidia-smi",
                "--query-gpu=name,driver_version,memory.total",
                "--format=csv,noheader",
            ],
            text=True,
        ).strip()
    elif Path("/proc/cpuinfo").exists():
        machine["cpu"] = (
            Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()[:6]
        )
    failures = []
    for case in ("TARBERT", "NESS"):
        command = command_for(engine, case)
        path = Path(command[1])
        result = dict(
            machine,
            binary_sha256=digest(Path(command[0])),
            deck=path.name,
            deck_sha256=digest(path),
            command=command,
            runs=[],
        )
        output = target / (case + ".csv")
        try:
            result["with_output"] = trial(command, output)
            result["csv_sha256"] = digest(output)
            for i in range(repeats):
                stats = trial(command, None)
                result["runs"].append(stats)
                print(case, i + 1, stats, flush=True)
            if not gpu:
                trace_steps(command, result, output)
        except RuntimeError as error:
            print(error, flush=True)
            failures.append(case)
            result["error"] = str(error)
        (target / (case + ".json")).write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    if failures:
        raise RuntimeError(f"failed cases: {failures}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--engine", choices=["cpu", "gpu"], required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--revision", default="working-tree")
    parser.add_argument(
        "--startup",
        action="store_true",
        help="write to results/scale/startup, retaining the original trials",
    )
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    main(args.engine, args.repeats, args.revision, args.startup)
