"""Offline C-1H gas-to-water diagnostics at fixed initial state and step size."""

import json
import math
from pathlib import Path

from bench.norne import datum, pressure
from bench.norne.full_compare import sha

DATA = Path(__file__).resolve().parents[2] / ".data"
TIGHT = [
    "--tolerance-cnv=0.0001",
    "--tolerance-cnv-relaxed=0.0001",
    "--tolerance-mb-relaxed=1e-7",
]
CELLS = [(26, 44, k) for k in (16, 18, 19, 20)]
SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"


def flow_row(report):
    h = report["INTEHEAD"]
    count, capacity = h[16:18]
    if h[2] != 1 or h[11] != 44431 or count != 9 or h[68] != report["seqnum"]:
        raise ValueError("wrong Norne restart report")

    def row(name, index, width, largest, windows):
        if width <= largest or len(report[name]) != width * windows:
            raise ValueError(f"invalid {name} dimensions")
        return report[name][index * width : (index + 1) * width]

    (j,) = [i for i in range(count) if row("ZWEL", i, h[27], 0, count)[0] == "C-1H"]
    well = row("XWEL", j, h[26], 6, count)
    n = row("IWEL", j, h[24], 4, count)[4]
    if not 0 < n <= capacity:
        raise ValueError("invalid completion count")
    connections = []
    for i in range(j * capacity, j * capacity + n):
        icon = row("ICON", i, h[32], 5, count * capacity)
        if icon[5] > 0:
            x = row("XCON", i, h[34], 34, count * capacity)
            connections.append([*icon[1:4], x[34], -x[1]])
    return {
        "day": report["DOUBHEAD"][0],
        "report": report["seqnum"],
        "bhp_bar": well[6],
        "water_sm3_d": -well[1],
        "connections": sorted(connections),
    }


def collect(source):
    raw = json.loads((DATA / "switch.json").read_text())
    record = {
        "source_sha256": pressure.source_digest(source),
        "darcy": {
            "run": {
                k: raw[k]
                for k in (
                    "active",
                    "accepted",
                    "rejected",
                    "newton",
                    "linear",
                    "setup_s",
                    "simulation_s",
                    "gpu_assemblies",
                    "max_cnv",
                    "max_balance",
                )
            },
            "rows": [
                {
                    "day": s["TIME"],
                    "bhp_bar": s["WBHP_C-1H"],
                    "water_sm3_d": s["WWIR_C-1H"],
                    "connections": sorted(
                        [*p["ijk"], p["pressure_bara"], -p["rates"][1]]
                        for p in s["completions"]
                        if p["well"] == "C-1H"
                    ),
                }
                for s in raw["reports"]
            ],
        },
    }
    for variant, path in [("default", "examine-switch"), ("tight", "strict-switch")]:
        root = DATA / path / "control-502"
        rst = root / "NORNE_ATW2013.UNRST"
        record[variant] = {
            "run": json.loads((root / "timing.json").read_text()),
            "unrst_sha256": sha(rst),
            "rows": [flow_row(r) for r in datum.restart_reports(rst)],
        }
    return record


def compare(record, case):
    control = case["flow_flow"]["run"]
    darcy = record["darcy"]
    measured = darcy["run"]
    if any(
        measured[k] != case["flow_darcy"]["run"][k]
        for k in (
            "active",
            "accepted",
            "rejected",
            "newton",
            "linear",
            "gpu_assemblies",
        )
    ):
        raise ValueError("different Darcy work")
    for name in ("darcy", "default", "tight"):
        rows = record[name]["rows"]
        if [r["day"] for r in rows] != [503, 504, 505]:
            raise ValueError("wrong daily endpoints")
        for r in rows:
            connections = r["connections"]
            if [tuple(p[:3]) for p in connections] != CELLS or not all(
                len(p) == 5 and all(math.isfinite(x) and x > 0 for x in p[3:])
                for p in connections
            ):
                raise ValueError("invalid C-1H completions")
            if not (
                abs(r["water_sm3_d"] - 6314.1) < 1e-6
                and abs(sum(p[4] for p in connections) - r["water_sm3_d"]) < 0.081
            ):
                raise ValueError("wrong C-1H water rate")
    inputs = record["default"]["run"]["input_sha256"]
    if inputs[SCHEDULE] == control["input_sha256"][SCHEDULE] or any(
        inputs[k] != v for k, v in control["input_sha256"].items() if k != SCHEDULE
    ):
        raise ValueError("wrong report schedule or initial state")
    errors = {}
    for name, flags in (("default", []), ("tight", TIGHT)):
        run = record[name]["run"]
        if (
            run["exit"]
            or run["steps"] != 3
            or run["package"] != control["package"]
            or run["input_sha256"] != inputs
            or run["command"] != control["command"] + flags
        ):
            raise ValueError("mismatched Flow inputs or tolerances")
        errors[name] = []
        for i, (d, f) in enumerate(
            zip(darcy["rows"], record[name]["rows"], strict=True)
        ):
            if (
                f["report"] != 41 + i
                or d["bhp_bar"] != case["flow_darcy"]["rows"][i]["WBHP_C-1H"]
                or not math.isfinite(f["bhp_bar"])
                or (
                    name == "default"
                    and abs(f["bhp_bar"] - case["flow_flow"]["rows"][i]["WBHP_C-1H"])
                    > 2e-5
                )
            ):
                raise ValueError("failed to reproduce phase-switch pressures")
            pairs = list(zip(d["connections"], f["connections"], strict=True))
            errors[name].append(
                {
                    "day": d["day"],
                    "bhp_bar": abs(d["bhp_bar"] - f["bhp_bar"]),
                    "max_connection_bar": max(abs(a[3] - b[3]) for a, b in pairs),
                    "max_water_sm3_d": max(abs(a[4] - b[4]) for a, b in pairs),
                }
            )
    return errors
