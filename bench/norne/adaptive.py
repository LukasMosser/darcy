"""Summarize a local seven-date run using Darcy's own timestep controller."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.norne.extended_compare import DAYS, compare, compare_reports
from bench.norne.fetch import MANIFEST


def main():
    folder = ROOT / ".data/norne-143/adaptive"
    result = ROOT / "results/norne/extended"
    flow = json.loads((result / "flow.json").read_text())
    data = json.load(sys.stdin)
    if data["gpu_assemblies"] or data["levels"] or flow["manifest_sha256"] != MANIFEST:
        raise ValueError("Expected a CPU-only run and the pinned reference")
    # This is a time discretization study on another host. Exclude timings.
    data = {k: v for k, v in data.items() if not k.endswith("_s")}
    summary = {
        "manifest_sha256": MANIFEST,
        "scope": "Local CPU, one AMG thread, original TUNING, no step endpoints supplied.",
        "validation": data,
        "errors": compare_reports(data, flow),
        "cell_errors": {str(d): compare(folder / f"day-{d}.csv", d) for d in DAYS},
    }
    (result / "adaptive.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
