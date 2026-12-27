"""Independent HTO mass and production checks for the full Norne history."""

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from bench.flow.run import arrays
from bench.norne import crossflow as c

OUT = ROOT / "results/norne/transport/measurements.json"


def flow_inventory(folder=c.EVENT, *, pulse_day=None):
    """Reconstruct surface water volume from OPM's own METRIC exports."""
    stem = folder / "NORNE_ATW2013"
    grid = stem.with_suffix(".EGRID")
    if pulse_day is None:
        init = ROOT / ".data/norne-flow/NORNE_ATW2013.INIT"
        state = stem.with_suffix(".UNRST")
        day, seq = 3312, 533
    else:
        init = stem.with_suffix(".INIT")
        state = stem.with_suffix(f".{pulse_day}.UNRST")
        day, seq = pulse_day, {685: 102, 725: 108}[pulse_day]
    pv = dict(arrays(init))["PORV"]
    active = dict(arrays(grid))["ACTNUM"]
    r = dict(arrays(state))
    if (
        len(pv) != 46 * 112 * 22
        or len(active) != len(pv)
        or sum(active) != 44431
        or r["DOUBHEAD"][0] != day
        or r["SEQNUM"][0] != seq
        or r["INTEHEAD"][2] != 1
    ):
        raise ValueError("wrong Flow grid or restart report")
    volumes = [v for v, on in zip(pv, active, strict=True) if on]
    # ROCK 277 bar, 4.84e-5 per bar in both regions of the pinned deck.
    terms = []
    for v, sw, b, p, x in zip(
        volumes, r["SWAT"], r["1OVERBW"], r["PRESSURE"], r["HTOF"], strict=True
    ):
        dp = (p - 277) * 4.84e-5
        if not (v > 0 and 0 <= sw <= 1 and b > 0 and p > 0 and x >= 0):
            raise ValueError("nonphysical inventory input")
        terms.append(v * (1 + dp + 0.5 * dp * dp) * sw * b * x)
    return {
        "inventory": math.fsum(terms),
        "files": {
            p.suffix: c.fc.sha(p)
            for p in [init, grid, state, stem.with_suffix(".UNSMRY")]
        },
    }


def collect(raw, source):
    meta = json.loads(raw.read_text())
    if (
        meta.get("audit_species") != "HTO"
        or not meta.get("endpoint_continuation")
        or meta.get("audit_tolerance") != 0.01
    ):
        raise ValueError("expected an HTO audit")
    rows = meta.pop("reports")
    meta.pop("completions", None)
    meta.update(
        source_sha256=c.pressure.source_digest(source), raw_sha256=c.fc.sha(raw)
    )
    meta["max_imbalance"] = c.check_tracer(rows)
    meta["pulse"] = c.pulse(rows)
    meta["step_grid_sha256"] = c.digest([r["TIME"] for r in rows])
    selected = c.fc.project([r for r in rows if r["report"]])
    c.fc.check_dates(selected)
    fm, fr = c.load(c.OUT / "flow-events.json")
    meta["relative_final"] = c.comparison(selected, fr)["relative_final"]
    if not (
        meta["active"] == 44431
        and not meta["gpu_assemblies"]
        and meta["accepted"] == len(rows)
    ):
        raise ValueError("wrong benchmark configuration")
    series = []
    for r in rows:
        audit_sum = math.fsum(v for k, v in r.items() if k.startswith("audit_rate_"))
        series.append(
            [
                r["TIME"],
                r.get("FTPRHTO", 0.0),
                r.get("WTPRHTO_B-2H", 0.0),
                audit_sum,
                r.get("audit_rate_B-2H", 0.0),
                r["audit_reduction"],
                r.get("WWPR_B-2H", 0.0),
            ]
        )

    def totals(prefix):
        last = rows[-1]
        keys = (
            [
                "audit_injected",
                "audit_inventory",
                "audit_produced",
                "audit_lost",
                "audit_clipped",
            ]
            if prefix == "audit"
            else ["FTITHTO", "HTO_in_place", "FTPTHTO", "HTO_crossflow_loss"]
        )
        return {
            name: last[k]
            for name, k in zip(
                ["injected", "inventory", "produced", "lost", "clipped"], keys
            )
        }

    flow = flow_inventory()
    flow.update(
        produced=fr[-1]["FTPTHTO"],
        injected=fr[-1]["FTITHTO"],
        well=fm["HTO_well_production"]["B-2H"],
    )
    return {
        "flow": flow,
        "darcy": totals("darcy"),
        "audit": totals("audit"),
        "run": meta,
        "series": series,
    }


def verify(data):
    m = data["run"]
    fm, fr = c.load(c.OUT / "flow-events.json")
    flow = data["flow"]
    if (
        flow["produced"] != fr[-1]["FTPTHTO"]
        or flow["injected"] != fr[-1]["FTITHTO"]
        or flow["well"] != fm["HTO_well_production"]["B-2H"]
        or flow["files"][".UNSMRY"] != fm["binary_sha256"]["UNSMRY"]
    ):
        raise ValueError("different Flow reference")
    times = [r[0] for r in data["series"]]
    if (
        not times
        or times[-1] != 3312
        or len(times) != m["accepted"]
        or c.digest(times) != m["step_grid_sha256"]
        or not {r[0] for r in fm["HTO_B2H"]} <= set(times)
    ):
        raise ValueError("missing accepted time")
    if max(m["max_imbalance"].values()) > 1e-9:
        raise ValueError("conservative tracer regression")
    result = {
        "flow_excess_excluding_losses": flow["inventory"]
        + flow["produced"]
        - flow["injected"]
    }
    for label, column in [("darcy", 1), ("audit", 3)]:
        totals = data[label]
        producer = []
        start = well = field = 0.0
        for row in data["series"]:
            t = row[0]
            q, w = row[column : column + 2]
            if not (t > start and 0 <= w <= q + 1e-10 and 0 <= row[5] <= 1e-2):
                raise ValueError("invalid rate or residual")
            if row[6] < 0 or (not row[6] and w != 0):
                raise ValueError("inconsistent water rate")
            producer.append([t, row[6], w / row[6] if row[6] else 0.0, w])
            well += (t - start) * w
            field += (t - start) * q
            start = t
        if not math.isclose(
            totals["injected"], flow["injected"], rel_tol=1e-9
        ) or not math.isclose(field, totals["produced"], abs_tol=1e-6, rel_tol=1e-11):
            raise ValueError("inconsistent tracer integral")
        excess = totals["inventory"] + field + totals["lost"] - totals["injected"]
        if label == "darcy" and abs(excess) > 1e-9 * flow["injected"]:
            raise ValueError("conservative mass regression")
        result[label] = {
            "B2H_difference": c.attribute(producer, fm["HTO_B2H"]),
            "B2H": well,
            "relative_B2H": well / flow["well"] - 1,
            "relative_produced": field / flow["produced"] - 1,
            "excess": excess,
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", type=Path)
    parser.add_argument("--source", type=Path, default=ROOT)
    args = parser.parse_args()
    if args.collect:
        data = collect(args.collect, args.source)
        data["comparison"] = verify(data)
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n")
    data = json.loads(OUT.read_text())
    if data["comparison"] != verify(data):
        raise ValueError("stale comparison")
    print(data["comparison"])
