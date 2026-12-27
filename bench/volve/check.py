"""Verify coverage and summarize local Volve CSVs from bench.volve.flow_compare."""
import argparse
import csv
import json
import math
from pathlib import Path

DAYS = (1, 4, 7.5, 11, 21, 31, 41, 51, 57, 61, 66, 68.5, 71, 81, 91, 101, 111, 121, 125, 131)


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def number(row, key):
    value = float(row[key])
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite {key} at day {row['day']}")
    return value


def summarize(folder):
    """Use efficiency-adjusted completion rates, positive for production."""
    info = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    if (info["unmatched_flow"] or info["unmatched_darcy"]
            or info["backend"]["accepted"] != len(DAYS)
            or info["paired_summary"] != len(DAYS)
            or info["paired_completion_steps"] != len(DAYS)):
        raise ValueError(f"{folder} does not cover the matched 20 steps")
    water, pressure, balances = {}, {}, {}
    for row in read(folder / "cells.csv"):
        t = number(row, "day")
        if t == 0 or row["field"] not in {"sw", "pressure"}:
            continue
        field = water if row["field"] == "sw" else pressure
        if int(row["n"]) != 183545 or t in field:
            raise ValueError(f"Bad or duplicate cell population on day {t}")
        field[t] = number(row, "max_abs")
    for row in read(folder / "balance.csv"):
        key = number(row, "day"), row["component"]
        if number(row, "start_day") != 1 or key in balances:
            raise ValueError(f"Invalid component ledger {key}")
        balances[key] = abs(number(row, "darcy_scaled"))
    expected = {(day, phase) for day in DAYS for phase in "OWG"}
    if set(water) != set(DAYS) or set(pressure) != set(DAYS) or set(balances) != expected:
        raise ValueError("Missing or unexpected state or component times")

    rates = {t: {} for t in DAYS}
    for row in read(folder / "effective-completions.csv"):
        if row["well"] != "I-F-4":
            continue
        t = number(row, "day")
        ijk = tuple(int(row[k]) for k in "ijk")
        if t not in rates or ijk in rates[t] or row["status"] != "both":
            raise ValueError(f"Unmatched or duplicated I-F-4 completion at {t}, {ijk}")
        rates[t][ijk] = number(row, "darcy_water_sm3_day") - number(row, "flow_water_sm3_day")
    if len(rates[1]) != 43 or any(r.keys() != rates[1].keys() for r in rates.values()):
        raise ValueError("Expected the same 43 I-F-4 completions at every step")
    return {
        "steps": len(DAYS),
        "cell_pressure_bar": max(pressure.values()),
        "cell_water_saturation_pp": 100 * max(water.values()),
        "if4_water_sm3_per_day": max(abs(v) for step in rates.values() for v in step.values()),
        "scaled_inventory_drift": max(balances.values()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Parent of cpu/ and metal/ comparisons")
    root = parser.parse_args().folder
    print(json.dumps({b: summarize(root / b) for b in ("cpu", "metal")}, indent=2))
