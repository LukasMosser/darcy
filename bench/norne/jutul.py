"""Run the pinned Julia CPU diagnostic on Flow's eight-day input copies.

From the repository root, first instantiate Julia 1.11.6 with bench/julia as
described in bench/JUTUL.md. Then run

    uv run --no-project --with modal==1.6.4 python bench/norne/jutul.py --simulate

Omit --simulate to check only the parser and retain the saved simulation report.

Modal provides the input helper's Python dependencies. No remote jobs run.
"""

import argparse
import json
import re
import runpy
import subprocess
import zlib
from pathlib import Path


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
    result = Path("results/norne/history/jutul.json")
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
    flow = runpy.run_path("bench/norne/history_flow.py")
    root = Path(".data/norne-8-jutul")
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
            "bench/norne/jutul.jl",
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
