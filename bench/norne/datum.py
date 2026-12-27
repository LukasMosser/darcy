"""Resolve the C-4H BHP discrepancy at the shallowest open perforation."""

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from bench.flow.run import arrays
from bench.norne import full_compare as fc
from bench.norne import pressure

OUT = ROOT / "results/norne/datum"
FLOW = ROOT / ".data/norne-datum-flow"
RAW = ROOT / ".data/datum-darcy.json"
WELL = "C-4H"
DAYS = (417.0, 417.25, 417.5, 417.75)
CONNECTIONS = {(11, 35, k) for k in range(16, 20)} | {(12, 35, 20)}


def restart_reports(path):
    """Retain just well and connection records from the four Flow reports."""
    keep = {
        "INTEHEAD",
        "DOUBHEAD",
        "ZWEL",
        "IWEL",
        "SWEL",
        "XWEL",
        "ICON",
        "SCON",
        "XCON",
    }
    report = None
    for key, values in arrays(path):
        if key == "SEQNUM":
            if report is not None:
                yield report
            report = {"seqnum": values[0]}
        elif key in keep:
            if report is None or key in report:
                raise ValueError("missing SEQNUM or duplicate well array")
            report[key] = values
    if report is not None:
        yield report


def flow_sample(r):
    if r["seqnum"] not in range(58, 62) or r["DOUBHEAD"][0] != DAYS[r["seqnum"] - 58]:
        raise ValueError("wrong report or elapsed day")
    return stopped_sample(r)


def stopped_sample(r, *, all_rates=False):
    h = r["INTEHEAD"]
    if len(h) < 35 or h[2] != 1 or h[11] != 44431:
        raise ValueError("expected METRIC Norne grid")
    n, capacity = h[16:18]
    # Record width, last accessed offset and number of fixed-size windows.
    layout = {
        "IWEL": (h[24], 4, n),
        "SWEL": (h[25], 9, n),
        "XWEL": (h[26], 6, n),
        "ZWEL": (h[27], 0, n),
        "ICON": (h[32], 5, n * capacity),
        "SCON": (h[33], 1, n * capacity),
        "XCON": (h[34], 34, n * capacity),
    }

    def row(name, i):
        stride, offset, count = layout[name]
        if stride <= offset or len(r[name]) != stride * count or i >= count:
            raise ValueError(f"unexpected {name} window")
        return r[name][i * stride : (i + 1) * stride]

    (well,) = [i for i in range(n) if row("ZWEL", i)[0] == WELL]
    xw = row("XWEL", well)
    count = row("IWEL", well)[4]
    if not 0 < count <= capacity or not all(abs(rate) <= 1e-6 for rate in xw[:3]):
        raise ValueError("expected connected well at zero surface rate")
    entries = []
    for j in range(well * capacity, well * capacity + count):
        icon = row("ICON", j)
        if icon[5] <= 0:
            continue
        entries.append(
            {
                "ijk": list(icon[1:4]),
                "depth_m": row("SCON", j)[1],
                "flow_bar": row("XCON", j)[34],
                "flow_gas_sm3_d": row("XCON", j)[2],
            }
        )
        if all_rates:
            entries[-1]["rates_sm3_d"] = list(row("XCON", j)[:3])
    return {
        "seqnum": r["seqnum"],
        "day": r["DOUBHEAD"][0],
        "datum_m": row("SWEL", well)[9],
        "flow_bhp_bar": xw[6],
        "connections": sorted(entries, key=lambda c: c["depth_m"]),
    }


def align(sample, report):
    if report["TIME"] != sample["day"] or not all(
        abs(report[k + "_" + WELL]) <= 1e-7 for k in fc.WELL[1:]
    ):
        raise ValueError("Darcy sample is off date or flowing")
    perfs = [p for p in report["completions"] if p["well"] == WELL]
    cells = {tuple(p["ijk"]): p for p in perfs}
    if (
        len(cells) != len(perfs)
        or cells.keys() != CONNECTIONS
        or {tuple(p["ijk"]) for p in sample["connections"]} != CONNECTIONS
    ):
        raise ValueError("wrong or duplicate completion")
    connections = []
    for p in sample["connections"]:
        cell = cells[tuple(p["ijk"])]
        connections.append(
            {
                **p,
                "darcy_bar": cell["pressure_bara"],
                "darcy_gas_sm3_d": cell["rates"][2],
            }
        )
    return {
        **sample,
        "darcy_bhp_bar": report["WBHP_" + WELL],
        "connections": connections,
    }


def darcy_history(path):
    darcy = json.loads(path.read_text())
    reports = darcy.pop("reports")
    history = {s["TIME"]: s for s in reports}
    targets = [
        float(t)
        for t in (pressure.OUT / "shut-steps.txt").read_text().split()
        if float(t) <= 421
    ]
    if (
        darcy["active"] != 44431
        or darcy["gpu_assemblies"]
        or len(history) != len(reports)
        or len(history) != darcy["accepted"]
        or sorted(history) != list(history)
        or sum(s["report"] for s in reports) != 32
        or reports[-1]["TIME"] != 421
        or not set(targets).issubset(history)
    ):
        raise ValueError("incomplete Darcy history")
    if (
        not darcy["max_cnv"] <= 1e-4
        or not darcy["max_balance"] <= 1e-7
        or len(darcy["inventory_error"]) != 3
        or not all(abs(v) <= 1e-7 for v in darcy["inventory_error"])
    ):
        raise ValueError("Darcy convergence or conservation regression")
    return history, {
        **{
            k: darcy[k]
            for k in (
                "active",
                "accepted",
                "rejected",
                "newton",
                "linear",
                "inventory_error",
                "max_balance",
                "max_cnv",
            )
        },
        "raw_sha256": fc.sha(path),
        "targets": len(targets),
    }


def collect(source):
    path = (FLOW / fc.DECK).with_suffix(".UNRST")
    stats = json.loads((FLOW / "timing.json").read_text())
    summary = pressure.flow_rows(FLOW)
    if stats["exit"] or summary[-1]["TIME"] != 421 or len(summary) != stats["steps"]:
        raise ValueError("incomplete Flow history")
    stats["binary_sha256"] = {
        ext: fc.sha(path.with_suffix("." + ext))
        for ext in ("SMSPEC", "UNSMRY", "UNRST")
    }
    history, darcy = darcy_history(RAW)
    samples = []
    for r in restart_reports(path):
        sample = flow_sample(r)
        day = sample["day"]
        (row,) = [s for s in summary if s["TIME"] == day]
        if not abs(row["WBHP_" + WELL] - sample["flow_bhp_bar"]) <= 1e-4:
            raise ValueError("summary and restart BHP differ")
        samples.append(align(sample, history[day]))
    return {
        "flow": stats,
        "darcy": {**darcy, "source_sha256": pressure.source_digest(source)},
        "well": WELL,
        "samples": samples,
    }


def diagnose(data):
    """Split D−F BHP into top-perforation D−F and column head F−D."""
    samples = data["samples"]
    if data["well"] != WELL or [s["day"] for s in samples] != list(DAYS):
        raise ValueError("incomplete C-4H pressure sequence")
    measurements = []
    geometry = None
    for i, s in enumerate(samples, start=58):
        cells = s["connections"]
        if (
            s["seqnum"] != i
            or len(cells) != len(CONNECTIONS)
            or {tuple(p["ijk"]) for p in cells} != CONNECTIONS
        ):
            raise ValueError("wrong Flow report or completion")
        # In the restart the original deeper connections precede the new top.
        cells = sorted(cells, key=lambda p: p["depth_m"])
        top = cells[0]
        depth = top["depth_m"] - s["datum_m"]
        current = (s["datum_m"], [(p["ijk"], p["depth_m"]) for p in cells])
        if geometry is None:
            geometry = current
        if current != geometry or top["ijk"] != [11, 35, 16] or not 132 < depth < 133:
            raise ValueError("unexpected datum or changed completion geometry")
        m = {"day": s["day"]}
        for model in ("flow", "darcy"):
            bhp = s[model + "_bhp_bar"]
            pressures = [p[model + "_bar"] for p in cells]
            if not all(math.isfinite(x) and x > 0 for x in [bhp, *pressures]):
                raise ValueError("invalid pressure")
            gas = [p[model + "_gas_sm3_d"] for p in cells]
            if not all(map(math.isfinite, gas)) or not min(gas) < 0 < max(gas):
                raise ValueError("expected connected crossflow")
            head = pressures[0] - bhp
            m[model + "_bhp_bar"] = bhp
            m[model + "_top_bar"] = pressures[0]
            m[model + "_head_bar"] = head
            m[model + "_equivalent_density_kg_m3"] = head * 1e5 / (9.80665 * depth)
            m[model + "_net_completion_gas_sm3_d"] = math.fsum(gas)
        m["bhp_error_bar"] = m["darcy_bhp_bar"] - m["flow_bhp_bar"]
        m["head_contribution_bar"] = m["flow_head_bar"] - m["darcy_head_bar"]
        m["top_error_bar"] = m["darcy_top_bar"] - m["flow_top_bar"]
        m["darcy_with_flow_head_bar"] = m["darcy_top_bar"] - m["flow_head_bar"]
        m["max_absolute_connection_error_bar"] = max(
            abs(p["darcy_bar"] - p["flow_bar"]) for p in cells
        )
        measurements.append(m)
    before, after = measurements[1:3]
    return {
        "top_ijk": top["ijk"],
        "column_height_m": depth,
        "measurements": measurements,
        "change_417_25_to_417_50_bar": {
            model + "_" + key: after[model + "_" + key + "_bar"]
            - before[model + "_" + key + "_bar"]
            for model in ("flow", "darcy")
            for key in ("bhp", "head", "top")
        },
    }


def check_darcy(result):
    """Bound perf pressures and check the stagnant column stays gas-filled."""
    for m in result["measurements"]:
        if m["max_absolute_connection_error_bar"] > 0.1:
            raise ValueError("C-4H completion pressure regression")
        if abs(m["darcy_net_completion_gas_sm3_d"]) > 0.01:
            raise ValueError("C-4H gas crossflow imbalance")
        if not 180 < m["darcy_equivalent_density_kg_m3"] < 200:
            raise ValueError("C-4H stagnant column regression")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--collect", action="store_true", help="Read local Flow and Darcy exports"
    )
    mode.add_argument(
        "--check-darcy",
        type=Path,
        help="Test a fresh Darcy replay using archived Flow data",
    )
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT,
        help="Darcy source tree used for collection",
    )
    args = parser.parse_args()
    raw = OUT / "measurements.json"
    output = OUT / "comparison.json"
    data = collect(args.source) if args.collect else json.loads(raw.read_text())
    if args.check_darcy:
        history, _ = darcy_history(args.check_darcy)
        data["samples"] = [align(s, history[s["day"]]) for s in data["samples"]]
    result = diagnose(data)
    check_darcy(result)
    if args.collect:
        OUT.mkdir(parents=True, exist_ok=True)
        for path, value in ((raw, data), (output, result)):
            path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    elif not args.check_darcy and result != json.loads(output.read_text()):
        raise ValueError("C-4H datum comparison differs from archive")
    print(
        "C-4H day 417.25 to 417.50 changes (bar)", result["change_417_25_to_417_50_bar"]
    )


if __name__ == "__main__":
    main()
