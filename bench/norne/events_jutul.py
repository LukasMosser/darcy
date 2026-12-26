"""Time the local 252-day Julia diagnostic on Flow's identical deck copies.

Use the pinned Julia environment from bench/JUTUL.md. From the project root run

    uv run --no-project --with modal==1.6.4 python bench/norne/events_jutul.py

Modal imports the input helper only. All solver work stays local.
"""

import argparse
import hashlib
import json
import math
import re
import runpy
import statistics
import subprocess
import zlib
from pathlib import Path

ROOT = Path(".data/norne-252-jutul")
RESULT = Path("results/norne/events/jutul.json")
TIMES = ("total_s", "setup_s", "simulation_s", "solver_s")


def verify(data, days, repeats, root=ROOT):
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
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != data[key]:
            raise ValueError(f"Wrong input hash for {name}")
    if data["threads"] != 1 or data["blas_threads"] != 1:
        raise ValueError("Expected a single Julia and BLAS thread")
    if len(data["trials"]) != repeats:
        raise ValueError("Wrong number of warm trials")
    for trial in [data["warmup"], *data["trials"]]:
        if any(not math.isfinite(trial[k]) or trial[k] <= 0 for k in TIMES):
            raise ValueError("Invalid trial timing")
        if (
            trial["accepted"] != len(data["days"])
            or trial["attempted"] < trial["accepted"]
        ):
            raise ValueError("Step count mismatch")
        if not math.isclose(trial["total_s"], trial["setup_s"] + trial["simulation_s"]):
            raise ValueError("Inconsistent elapsed times")
    if [r["TIME"] for r in data["reports"]] != list(days):
        raise ValueError("Incomplete report dates")
    if data["final"] != data["reports"][-1] or data["final"]["FGIT"] <= 0:
        raise ValueError("Missing gas injection or inconsistent final report")
    for row in data["reports"]:
        if row["TIME"] > 229 and abs(row["WWIR_C-1H"]) > 1e-7:
            raise ValueError("C-1H injected while shut")
        if not all(map(math.isfinite, row.values())):
            raise ValueError("Invalid report value")
        for name, first, reopen in (("B-4H", 143, 168), ("D-4H", 201, 220)):
            if row["TIME"] <= first:
                continue
            oil = row[f"WOPR_{name}"]
            if row["TIME"] <= reopen:
                if any(abs(row[f"W{phase}PR_{name}"]) > 1e-7 for phase in "OWG"):
                    raise ValueError(f"{name} produced while shut")
            elif oil <= 0:
                raise ValueError(f"{name} did not resume production")


def report(days, repeats, root=ROOT, result=RESULT, worker=None):
    data = json.loads((root / "output.json").read_text())
    verify(data, days, repeats, root)
    warnings = {}
    messages = []
    for line in (root / "diagnostic.log").read_text().splitlines():
        # Julia can emit ANSI styling even when stdout is piped on Linux.
        line = re.sub(r"\x1b\[[0-9;]*m", "", line)
        warning = re.match(r"Parser: (\w+/\w+) - (.+)", line)
        if warning:
            warnings[warning[1]] = warning[2]
        if (
            line.startswith(
                ("Unsupported keyword:", "Initialization:", "Transmissibility:")
            )
            and line not in messages
        ):
            messages.append(line)
    if not {"SOLUTION/THPRES", "SCHEDULE/VAPPARS"}.issubset(warnings):
        raise ValueError("JutulDarcy compatibility warnings changed")
    host = "Local"
    if worker is not None:
        host = "Modal"
        data["worker"] = worker
    data.update(
        parser_warnings=warnings,
        model_messages=messages,
        manifest_sha256=runpy.run_path("bench/norne/fetch.py")["MANIFEST"],
        comparable=False,
        status="complete",
        reason="GeoEnergyIO skips THPRES and VAPPARS. JutulDarcy disables zero-ORAT producers and uses a different active grid.",
        scope=[
            f"{host} CPU diagnostic with a single Julia process and one thread. Each trial starts from the input files after a full garbage collection. Warm-up excludes package imports.",
            "Setup includes parsing and case construction. Simulation includes simulator configuration, simulation, substates and in-memory summary creation. Their sum is total_s. The solver_s timer comes from Jutul.report_stats and overlaps simulation.",
            "Median timings exclude the first run. Process peak RSS includes the warm-up, JIT and all trials. Final reports come from the last trial.",
        ],
        medians={
            key: statistics.median(t[key] for t in data["trials"]) for key in TIMES
        },
    )
    result.parent.mkdir(parents=True, exist_ok=True)
    result.write_text(
        json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )
    print(result, data["medians"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats <= 0:
        parser.error("Expected a positive repeat count")
    flow = runpy.run_path("bench/norne/events_flow.py")
    for name, chunk in flow["inputs"]().items():
        path = ROOT / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(zlib.decompress(chunk))
    with (ROOT / "diagnostic.log").open("w") as log:
        subprocess.run(
            [
                "julia",
                "--startup-file=no",
                "--project=bench/julia",
                "--threads=1",
                "bench/norne/events_jutul.jl",
                ROOT / flow["DECK"],
                ROOT / "output.json",
                str(args.repeats),
            ],
            check=True,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    report(flow["DAYS"], args.repeats)


if __name__ == "__main__":
    main()
