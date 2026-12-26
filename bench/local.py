"""Build and measure single-threaded Darcy on the host used for JutulDarcy."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import time

from fetch import FILES, ROOT, fetch

CASES = [ROOT / path for path in FILES if Path(path).name.startswith("SPE") and path.endswith(".DATA")]
BINARY = Path("target/release/darcy")


def capture(*command):
    return subprocess.check_output(command, text=True).strip()


def measure(deck, *options):
    # wait4 gives per-child peak RSS, independently of earlier runs.
    start = time.perf_counter()
    with subprocess.Popen([BINARY, deck, *options], stderr=subprocess.PIPE, text=True) as proc:
        log = proc.stderr.read()
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
    elapsed = time.perf_counter() - start
    if proc.returncode:
        raise RuntimeError(f"{deck.name} failed\n{log}")
    stats = json.loads(log)
    stats.update(process_s=elapsed, user_s=usage.ru_utime, kernel_s=usage.ru_stime,
                 peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024))
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--output", type=Path, default=Path("results/darcy"))
    parser.add_argument("decks", nargs="*", type=Path)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    if not args.decks:
        fetch()
    args.output.mkdir(parents=True, exist_ok=True)
    subprocess.run(["cargo", "build", "--locked", "--release"], check=True,
                   env=dict(os.environ, RUSTFLAGS="-C target-cpu=native"))
    cpu = capture("sysctl", "-n", "machdep.cpu.brand_string") if sys.platform == "darwin" else platform.machine()
    for deck in args.decks or CASES:
        dest = args.output / deck.stem
        extra = ["--blocks", "1,2000"] if deck.stem == "SPE10-MOD01-01" else []
        report = measure(deck, "--output", dest.with_suffix(".csv"), *extra)
        runs = [measure(deck, "--no-output") for _ in range(args.repeats)]
        data = dict(deck=deck.name, deck_sha256=hashlib.sha256(deck.read_bytes()).hexdigest(),
                    cpu=cpu, arch=platform.machine(), rustc=capture("rustc", "--version"),
                    threads=1, with_output=report, runs=runs)
        for key in ("solver_s", "wall_s", "process_s", "peak_rss_bytes"):
            data["median_" + key] = statistics.median(r[key] for r in runs)
        dest.with_suffix(".json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        print(f"{deck.stem:<22} {data['median_process_s']:.4f}s per process, "
              f"{data['median_solver_s']:.4f}s simulation, {data['median_peak_rss_bytes']/2**20:.2f} MiB", flush=True)


if __name__ == "__main__":
    main()
