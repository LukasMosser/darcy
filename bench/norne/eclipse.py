"""Verify Eclipse restart handoffs offline, or collect from fresh local runs."""

import argparse
import datetime as dt
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.flow.run import arrays
from bench.norne import eclipse_switch, pressure
from bench.norne import full_compare as fc

OUT = ROOT / "results/norne/restart"
RAW = ROOT / ".data/eclipse"
CASES = {8: (1, 25), 502: (40, 505)}
KEYS = (
    "TIME",
    "FPR",
    "FOPT",
    "FWPT",
    "FGPT",
    "FGIT",
    "FWIT",
    "FTIRSEA",
    "FTPRSEA",
    "FTITSEA",
    "FTPTSEA",
)
SOLUTION = (
    "PRESSURE",
    "SWAT",
    "SGAS",
    "RS",
    "RV",
    "SOMAX",
    "SGMAX",
    "PPCW",
    *(name + "F" for name in fc.TRACERS),
)


def readback(day, expected):
    import resdata
    from resdata.grid import Grid
    from resdata.resfile import ResdataRestartFile

    restart = RAW / f"CLEAN{day}.UNRST"
    grid = ROOT / f".data/norne-{day}-flow/NORNE_ATW2013.EGRID"
    independent = ResdataRestartFile(Grid(str(grid)), str(restart))
    date = dt.datetime(1997, 11, 6) + dt.timedelta(days=day)
    if independent.time_list() != [(CASES[day][0], date, float(day))]:
        raise ValueError("resdata could not identify the report")
    data = dict(arrays(restart))
    for name in SOLUTION:
        vector = data[name]
        if len(vector) != 44431 or tuple(independent[name][0]) != vector:
            raise ValueError(f"independent readback failed for {name}")
    h = data["INTEHEAD"]
    x = data["XGRP"][-h[38] :]
    for k, i in [("FOPT", 10), ("FWPT", 11), ("FGPT", 12), ("FWIT", 15), ("FGIT", 16)]:
        if x[i] != expected[k]:
            raise ValueError(f"inconsistent restart total {k}")
    for i in range(h[16]):
        name = data["ZWEL"][i * h[27]]
        if data["XWEL"][i * h[26] + 6] != expected["WBHP_" + name]:
            raise ValueError("invalid restart well pressure")
    for keyword, index in [("FTITSEA", 144), ("FTPTSEA", 137)]:
        if not math.isclose(
            sum(data["XWEL"][index :: h[26]]), expected[keyword], rel_tol=1e-12
        ):
            raise ValueError("XWEL tracer total differs from the export")
    return {
        "reader": resdata.__version__,
        "unrst_sha256": fc.sha(restart),
        "grid_sha256": fc.sha(grid),
        "report": h[68],
        "cells": h[11],
        "wells": h[16],
        "vectors": list(SOLUTION),
    }


def project(rows, columns):
    return [{k: r[k] for k in columns} for r in rows]


def collect(source):
    record = {"source_sha256": pressure.source_digest(source), "cases": {}}
    for day in CASES:
        data = {}
        for key, label in [("flow_flow", "control"), ("darcy_flow", "candidate")]:
            folder = RAW / f"{label}-{day}"
            timing = json.loads((folder / "timing.json").read_text())
            data[key] = {"run": timing, "rows": pressure.flow_rows(folder)}
        for name, key in [("darcy", "flow_darcy"), ("source", "producer")]:
            d = json.loads((RAW / f"{name}-{day}.json").read_text())
            data[key] = {
                "run": {
                    k: d[k]
                    for k in [
                        "active",
                        "accepted",
                        "rejected",
                        "newton",
                        "linear",
                        "gpu_assemblies",
                        "setup_s",
                        "simulation_s",
                    ]
                },
                "rows": d["reports"],
            }
        last = data["producer"]["rows"][-1]
        data["readback"] = readback(day, last)
        original = dict(arrays(ROOT / f".data/norne-{day}-flow/NORNE_ATW2013.UNRST"))
        data["flow_sea_start"] = {
            k: sum(original["XWEL"][i :: original["INTEHEAD"][26]])
            for k, i in (("FTPTSEA", 137), ("FTITSEA", 144))
        }
        data["opening_balance"] = data["flow_darcy"]["rows"][0]["sea_opening_balance"]
        data["max_balance_error"] = max(
            r["sea_balance_error"] for r in data["flow_darcy"]["rows"]
        )
        for label in ("flow_flow", "darcy_flow"):
            data[label]["well_sums"] = [
                {
                    k: sum(v for name, v in r.items() if name.startswith(prefix))
                    for k, prefix in (("FTPTSEA", "WTPTSEA_"), ("FTITSEA", "WTITSEA_"))
                }
                for r in data[label]["rows"]
            ]
        data["flow_unrst_sha256"] = fc.sha(
            ROOT / f".data/norne-{day}-flow/NORNE_ATW2013.UNRST"
        )
        data["producer"]["rows"] = [last]
        columns = [*KEYS, *sorted(k for k in last if k.startswith("WBHP_"))]
        for key in ("producer", "flow_darcy", "darcy_flow", "flow_flow"):
            data[key]["rows"] = project(data[key]["rows"], columns)
        record["cases"][str(day)] = data
    return record


def compare(record):
    result = {}
    for day, (n, end) in CASES.items():
        case = record["cases"][str(day)]
        reader = case["readback"]
        if (
            reader["report"] != n
            or reader["cells"] != 44431
            or reader["vectors"] != list(SOLUTION)
            or reader["wells"] != {8: 3, 502: 9}[day]
        ):
            raise ValueError("inconsistent independent readback")
        flow = case["flow_flow"]
        reference = flow["rows"]
        expected = [*range(day + 1, end + 1)]
        source = case["producer"]["rows"][-1]
        if source["TIME"] != day:
            raise ValueError("wrong export date")
        pressure_keys = {k for k in source if k.startswith("WBHP_")}
        if len(pressure_keys) != reader["wells"]:
            raise ValueError("missing BHP")
        for name in ("flow_flow", "darcy_flow", "flow_darcy"):
            rows = case[name]["rows"]
            run = case[name]["run"]
            if [r["TIME"] for r in rows] != expected or any(
                set(r) != set(KEYS) | pressure_keys
                or not all(map(math.isfinite, r.values()))
                for r in rows
            ):
                raise ValueError("invalid continuation reports")
            if name == "flow_darcy":
                if (
                    run["accepted"] != len(rows)
                    or run["active"] != 44431
                    or run["gpu_assemblies"]
                ):
                    raise ValueError("unexpected Darcy continuation")
            else:
                digest = (
                    reader["unrst_sha256"]
                    if name == "darcy_flow"
                    else case["flow_unrst_sha256"]
                )
                if (
                    run["exit"]
                    or run["steps"] != len(rows)
                    or run["input_sha256"]["SAVED.UNRST"] != digest
                    or run["command"] != flow["run"]["command"]
                    or "--sched-restart=true" not in run["command"]
                    or any(
                        v != flow["run"]["input_sha256"][k]
                        for k, v in run["input_sha256"].items()
                        if k != "SAVED.UNRST"
                    )
                ):
                    raise ValueError("mismatched Flow input or work")
            # Flow's field tracer totals restart at zero even on its own
            # file. The well totals carry the opening XWEL values.
            start = source if name == "darcy_flow" else case["flow_sea_start"]
            offset = {}
            for k, rate in (("FTITSEA", "FTIRSEA"), ("FTPTSEA", "FTPRSEA")):
                offset[k] = start[k] if name == "flow_darcy" else 0.0
                accumulated = 0.0
                for i, row in enumerate(rows):
                    accumulated += row[rate]
                    if not math.isclose(
                        row[k] - offset[k], accumulated, rel_tol=2e-6, abs_tol=1e-9
                    ):
                        raise ValueError("tracer rate does not match total")
                    if name != "flow_darcy" and not math.isclose(
                        case[name]["well_sums"][i][k],
                        start[k] + row[k],
                        rel_tol=2e-6,
                        abs_tol=1e-9,
                    ):
                        raise ValueError("well tracer totals did not carry forward")
            if name == "flow_flow":
                continue
            pairs = list(zip(rows, reference, strict=True))
            result[f"{day}_{name}"] = {
                "max_bhp_bar": max(
                    abs(a[k] - b[k]) for a, b in pairs for k in pressure_keys
                ),
                "max_field_bar": max(abs(a["FPR"] - b["FPR"]) for a, b in pairs),
                "final_delta": {k: rows[-1][k] - reference[-1][k] for k in KEYS[2:-2]},
                "tracer_increments_delta": {
                    k: rows[-1][k] - offset[k] - reference[-1][k] for k in offset
                },
            }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--collect", action="store_true")
    mode.add_argument("--collect-switch", action="store_true")
    args = parser.parse_args()
    archive = OUT / "handoffs.json"
    output = OUT / "comparison.json"
    if args.collect:
        raw = collect(args.source)
        result = compare(raw)
        OUT.mkdir(parents=True, exist_ok=True)
        for path, record in ((archive, raw), (output, result)):
            path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    else:
        result = compare(json.loads(archive.read_text()))
        if result != json.loads(output.read_text()):
            raise ValueError("stale Eclipse comparison")
    print(result)
    if not args.collect:
        case = json.loads(archive.read_text())["cases"]["502"]
        path = OUT / "switch.json"
        if args.collect_switch:
            record = eclipse_switch.collect(args.source)
            record["errors"] = eclipse_switch.compare(record, case)
            path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        record = json.loads(path.read_text())
        errors = eclipse_switch.compare(record, case)
        if errors != record["errors"]:
            raise ValueError("stale C-1H switch comparison")
        print(errors)
