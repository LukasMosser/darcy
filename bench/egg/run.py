"""Collect CPU or CUDA measurements for the full Equinor Egg waterflood."""

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.egg.prepare import ARCHIVE_ID, DECK, REVISION, digest
from bench.scale.run import trial

ROOT = Path("results/egg")
DECK_ID = "4a9005a703207b6d3bf876f651ac22c6b192825e45ae88e46ca6d7e8677b4b84"


def command(source, engine):
    binary = "darcy-cuda" if engine == "gpu" else "darcy"
    flags = (
        ["--blackoil", "--preconditioner", "cpr-aggregation"] if engine == "gpu" else []
    )
    return [
        str(source / "target/release" / binary),
        str(DECK),
        *flags,
        "--cnv",
        "0.0001",
        "--balance",
        "1e-7",
        "--linear-tol",
        "0.01",
    ]


def run(source, revision, engine, repeats):
    if digest(DECK) != DECK_ID:
        raise ValueError(
            "run python3.12 bench/egg/prepare.py to restore the pinned deck"
        )
    if repeats < 1:
        raise ValueError("repeats must be positive")
    os.environ["DARCY_AMG_THREADS"] = "1"
    args = command(source, engine)
    output = ROOT / (engine + ".csv")
    ROOT.mkdir(exist_ok=True, parents=True)
    files = [source / p for p in ("Cargo.toml", "Cargo.lock", "build.rs")]
    files += sorted((source / "src").rglob("*.rs"))
    if engine == "gpu":
        files += sorted((source / "cuda").rglob("*"))
    manifest = {str(f.relative_to(source)): digest(f) for f in files if f.is_file()}
    info = {
        "engine": engine,
        "platform": platform.platform(),
        "cpu": os.getenv("DARCY_CPU", platform.processor()),
        "amg_threads": 1,
        "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "base_revision": revision,
        "source_sha256": hashlib.sha256(
            json.dumps(manifest, sort_keys=True).encode()
        ).hexdigest(),
        "binary_sha256": digest(Path(args[0])),
        "input_revision": REVISION,
        "archive_sha256": ARCHIVE_ID,
        "deck_sha256": DECK_ID,
        "command": args,
    }
    if engine == "gpu":
        info["device"] = subprocess.check_output(
            [
                "nvidia-smi",
                "--query-gpu=name,driver_version,memory.total",
                "--format=csv,noheader",
            ],
            text=True,
        ).strip()
    info["with_output"] = trial(args, output)
    info["csv_sha256"] = digest(output)
    print("export", info["with_output"], flush=True)
    info["runs"] = []
    for i in range(repeats):
        stats = trial(args, None)
        info["runs"].append(stats)
        print(i + 1, stats, flush=True)
    info["median_wall_s"] = median(r["wall_s"] for r in info["runs"])
    info["median_peak_rss_kib"] = median(r["peak_rss_kib"] for r in info["runs"])
    output.with_suffix(".json").write_text(
        json.dumps(info, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=Path("."))
    parser.add_argument("--revision", default="working-tree")
    parser.add_argument("--engine", choices=("cpu", "gpu"), default="cpu")
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    run(args.source, args.revision, args.engine, args.repeats)
