"""Run the pinned Julia CPU diagnostic on Flow's 143-day input copies.

From the repository root, first instantiate Julia 1.11.6 with bench/julia as
described in bench/JUTUL.md. Then run

    uv run --no-project --with modal==1.6.4 python bench/norne/extended_jutul.py --simulate

Omit --simulate to check only the parser and retain the saved simulation report.

Modal provides the input helper's Python dependencies. No remote jobs run.
The parser skips THPRES and VAPPARS, and zero-ORAT producers are closed.
Keep this diagnostic separate from matched physics and timing comparisons.
"""

import argparse
import hashlib
import json
import math
import re
import runpy
import subprocess
import zlib
from pathlib import Path

ROOT = Path(".data/norne-143-jutul")


def report(data, log):
    warnings = {}
    for line in log.splitlines():
        warning = re.match(r"Parser: (\w+/\w+) - (.+)", line)
        if warning:
            warnings[warning[1]] = warning[2]
    if not {"SOLUTION/THPRES", "SCHEDULE/VAPPARS"}.issubset(warnings):
        raise ValueError("JutulDarcy compatibility warnings changed")
    data["parser_warnings"] = warnings
    data["model_messages"] = [
        line
        for line in log.splitlines()
        if line.startswith(
            ("Unsupported keyword:", "Initialization:", "Transmissibility:")
        )
    ]
    data["manifest_sha256"] = runpy.run_path("bench/norne/fetch.py")["MANIFEST"]
    if data["status"] == "failed":
        raise RuntimeError(f"{data['stage']} failed: {data['error']}")
    if data["status"] == "parsed":
        print("Parsed deck with warnings", warnings)
        return
    if data["julia"] != "1.11.6" or data["packages"] != {
        "GeoEnergyIO": "1.1.34",
        "Jutul": "0.4.27",
        "JutulDarcy": "0.3.10",
    }:
        raise ValueError("Expected the pinned Julia and solver package versions")
    for key, name in (
        ("deck_sha256", "NORNE_ATW2013.DATA"),
        ("schedule_sha256", "INCLUDE/BC0407_HIST01122006.SCH"),
    ):
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != data[key]:
            raise ValueError(f"Wrong input hash for {name}")
    if [r["TIME"] for r in data["reports"]] != [8, 25, 41, 56, 87, 115, 143]:
        raise ValueError("Expected seven complete reports through day 143")
    fields = {"FPR", "FOPT", "FWPT", "FGPT", "FGIT", "FOPR", "FGPR", "FWPR", "FGIR"}
    for row in data["reports"]:
        if not fields.issubset(row) or not all(map(math.isfinite, row.values())):
            raise ValueError(f"Invalid fields on day {row['TIME']}")
    if data["final"] != data["reports"][-1] or data["final"]["FGIT"] <= 0:
        raise ValueError("Missing gas injection or inconsistent final report")
    result = Path("results/norne/extended/jutul.json")
    result.parent.mkdir(parents=True, exist_ok=True)
    result.write_text(
        json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )
    print(data["status"], result)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--simulate", action="store_true", help="Also run the non-equivalent model"
    )
    args = parser.parse_args()
    flow = runpy.run_path("bench/norne/extended_flow.py")
    root = ROOT
    for name, data in flow["inputs"]().items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(zlib.decompress(data))
    output = root / ("output.json" if args.simulate else "parse.json")
    proc = subprocess.run(
        [
            "julia",
            "--startup-file=no",
            "--project=bench/julia",
            "--threads=1",
            "bench/norne/extended_jutul.jl",
            root / flow["DECK"],
            output,
            "simulate" if args.simulate else "parse",
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    log = root / ("diagnostic.log" if args.simulate else "parse.log")
    log.write_text(proc.stdout)
    report(json.loads(output.read_text()), proc.stdout)


if __name__ == "__main__":
    main()
