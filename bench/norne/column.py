"""Predict C-4H stopped-column pressure from the preceding Flow restart."""

import argparse
import itertools
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from bench.norne import datum

OUTPUT = datum.OUT / "column.json"
PVT = "INCLUDE/PVT/PVT-WET-GAS.INC"
# Region 1 of the pinned PVT file. Pressure, saturated Rv, Bg at Rv=0,
# and saturated Rs. Use only the range traversed by this stopped column.
TABLE = (
    (250.80, 0.00004756, 0.005032, 110.41),
    (268.42, 0.00005757, 0.004754, 120.32),
    (285.33, 0.00006853, 0.004525, 130.23),
    (301.59, 0.00008041, 0.004332, 140.12),
    (317.23, 0.00009313, 0.004169, 150.01),
)


def lerp(x, left, right):
    a, b = left
    c, d = right
    return b + (d - b) * ((x - a) / (c - a))


def density(p, net):
    """METRIC kg/m³. Surface rates are oil, water, gas in standard m³/day."""
    if not TABLE[0][0] <= p <= TABLE[-1][0] or not all(map(math.isfinite, net)):
        raise ValueError("invalid C-4H column input")
    a, b = next((a, b) for a, b in itertools.pairwise(TABLE) if a[0] <= p <= b[0])
    bg = 1 / lerp(p, (a[0], 1 / a[2]), (b[0], 1 / b[2]))
    # Stock Flow uses zero Rs and Rv for the FVF at zero surface rates.
    # Extrapolate the first two PVTO branches in 1/Bo to Rs = 0.
    bo = 1 / lerp(
        0,
        (20.59, lerp(p, (125, 1 / 1.09351), (150, 1 / 1.08984))),
        (28.19, lerp(p, (145, 1 / 1.11191), (170, 1 / 1.10804))),
    )
    dp = (p - 277) * 4.67e-5
    bw = 1.038 / (1 + dp + dp * dp / 2)
    # Normalization by abs(sum(net)) cancels in the density ratio.
    # At exact zero this gas injector falls back to pure gas.
    oil, water, gas = map(abs, net) if sum(net) else (0.0, 0.0, 1.0)
    rs = min(lerp(p, (a[0], a[3]), (b[0], b[3])), gas / oil) if oil else 0.0
    rv = min(lerp(p, (a[0], a[1]), (b[0], b[1])), oil / gas) if gas else 0.0
    mass = 859.5 * oil + 1033 * water + 0.854 * gas
    volume = water * bw + ((oil - gas * rv) * bo + (gas - oil * rs) * bg) / (
        1 - rs * rv
    )
    return mass / volume


def collect(folder):
    path = folder / "NORNE_ATW2013.UNRST"
    stats = json.loads((folder / "timing.json").read_text())
    stats["unrst_sha256"] = datum.fc.sha(path)
    stats["pvt_sha256"] = datum.fc.sha(ROOT / ".data/norne" / PVT)
    rows = [
        datum.stopped_sample(r, all_rates=True) for r in datum.restart_reports(path)
    ]
    return {"run": stats, "rows": rows}


def diagnose(data):
    rows = data["rows"]
    stats = data["run"]
    manifest = json.loads((ROOT / "bench/norne/inputs.json").read_text())
    if (
        stats["exit"]
        or stats["pvt_sha256"] != manifest[PVT]
        or stats["package"] != "2024.10+ds-6"
    ):
        raise ValueError("unexpected Flow or PVT input")
    if [(r["day"], r["seqnum"]) for r in rows] != [
        (414 + i / 4, 46 + i) for i in range(1, 29)
    ]:
        raise ValueError("missing quarter-day report")
    predictions = []
    retained = None
    for r in rows:
        conns = r["connections"]
        if len(conns) != 5 or {tuple(c["ijk"]) for c in conns} != datum.CONNECTIONS:
            raise ValueError("unexpected connections")
        top = min(conns, key=lambda c: c["depth_m"])
        height = top["depth_m"] - r["datum_m"]
        if tuple(top["ijk"]) != (11, 35, 16) or abs(height - 132.861084) > 1e-5:
            raise ValueError("changed datum")
        rates = [c["rates_sm3_d"] for c in conns]
        if any(
            len(q) != 3 or c["flow_gas_sm3_d"] != q[2] or not all(map(math.isfinite, q))
            for c, q in zip(conns, rates, strict=True)
        ):
            raise ValueError("invalid connection rates")
        p, bhp = top["flow_bar"], r["flow_bhp_bar"]
        if not (math.isfinite(p) and p > bhp > 0):
            raise ValueError("invalid pressure")
        r_head = p - bhp
        if predictions:
            prior = predictions[-1]
            prior["next_head_bar"] = r_head
            prior["error_bar"] = prior["predicted_head_bar"] - r_head
        net = [math.fsum(q) for q in zip(*rates, strict=True)]
        gross = sum(abs(q[2]) for q in rates)
        if not gross > 0 or abs(net[2]) > 1e-5 * gross:
            raise ValueError("unexpected gas imbalance")
        mid = (p + bhp) / 2
        factor = height * 9.80665e-5
        # Counterfactual on the same top-connection trajectory. Seed the
        # head once, then use the resulting midpoint on subsequent steps.
        if retained is None:
            retained = r_head
        retained = factor * density(p - retained / 2, [0.0, 0.0, 0.0])
        predictions.append(
            {
                "from_day": r["day"],
                "net_sm3_d": net,
                "relative_gas_residual": abs(net[2]) / gross,
                "predicted_head_bar": factor * density(mid, net),
                "retained_gas_head_bar": retained,
            }
        )
    predictions.pop()  # no successor inside the stop
    return {
        "predictions": predictions,
        "max_abs_bar": max(abs(x["error_bar"]) for x in predictions),
        "rmse_bar": math.sqrt(
            math.fsum(x["error_bar"] ** 2 for x in predictions) / len(predictions)
        ),
        "max_relative_gas_residual": max(
            x["relative_gas_residual"] for x in predictions
        ),
    }


def verify(data):
    default = json.loads((datum.OUT / "measurements.json").read_text())
    refined = json.loads((datum.OUT / "workover.json").read_text())["runs"]["original"]
    if set(data) != {"default", "refined"}:
        raise ValueError("both pressure runs required")
    for mode, archive in [("default", default), ("refined", refined)]:
        case = data[mode]
        for key in ("input_sha256", "command", "steps"):
            if case["run"][key] != archive["flow"][key]:
                raise ValueError("changed Flow control")
        result = diagnose(case)
        if result["max_abs_bar"] > 0.0001 or result != case["result"]:
            raise ValueError("pressure reconstruction regression")
    raw, retained = [], []
    case = data["refined"]
    for prediction, row, (t, flow, darcy, _) in zip(
        case["result"]["predictions"],
        case["rows"][1:],
        refined["readings"][1:],
        strict=True,
    ):
        if row["day"] != t or abs(row["flow_bhp_bar"] - flow) > 0.001:
            raise ValueError("refined pressure path changed")
        raw.append(abs(row["flow_bhp_bar"] - darcy))
        top = min(row["connections"], key=lambda c: c["depth_m"])
        retained.append(
            abs(top["flow_bar"] - prediction["retained_gas_head_bar"] - darcy)
        )
    return {"raw_peak_bar": max(raw), "retained_gas_peak_bar": max(retained)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", action="store_true")
    if parser.parse_args().collect:
        data = {}
        for mode, suffix in [("default", ""), ("refined", "-refined")]:
            data[mode] = collect(
                ROOT / ".data" / ("norne-datum-flow" + suffix + "-week")
            )
            data[mode]["result"] = diagnose(data[mode])
        verify(data)
        OUTPUT.write_text(
            json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
        )
    data = json.loads(OUTPUT.read_text())
    print(verify(data))
    for mode, case in data.items():
        result = case["result"]
        print(
            mode,
            result["max_abs_bar"],
            result["rmse_bar"],
            result["max_relative_gas_residual"],
        )
