"""Compare controlled serial Flow solves with Darcy on the refined Norne grid."""

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from bench.norne import crossflow as c
from bench.norne import tracer_audit as audit

OUT = audit.OUT.with_name("control.json")
TOLS = ("1e-2", "1e-9")
# TRACER declaration order in the checksum-verified input. All are water tracers.
BATCH = ("SEA", "HTO", "S36", "2FB", "4FB", "DFB", "TFB")


def residuals(lines, tol, steps):
    """Integrate true signed residual b - M dx before Flow subtracts dx."""
    if len(lines) != len(steps) * len(BATCH):
        raise ValueError("incomplete Flow tracer batches")
    totals = dict.fromkeys(BATCH, 0.0)
    series = []
    prev = 0.0
    for step, (t, dt) in enumerate(steps):
        if (
            not t > prev
            or not dt > 0
            or not math.isclose(t - prev, dt, abs_tol=0.00025)
        ):
            raise ValueError("out-of-order Flow time")
        for i, tracer in enumerate(BATCH):
            txt = lines[step * len(BATCH) + i]
            eps, index, n, rate, it, success = txt.split()
            q = float(rate)
            if (
                float(eps) != float(tol)
                or int(index) != i
                or int(n) != 44431
                or not math.isfinite(q)
                or not 0 <= int(it) <= 100
                or int(success) != 1
            ):
                raise ValueError("unexpected Flow tracer solve")
            # TIMESTEP avoids subtracting two large single-precision times.
            totals[tracer] += q * dt * 86400.0
            if tracer == "HTO":
                series.append([q, int(it), dt])
        prev = t
    return totals, series


def reservoir_digest(rows):
    # Retain the time grid, field production, injection, pressure and all
    # well pressure and phase rates. Omit timing and tracer summaries.
    prefixes = tuple(key + "_" for key in c.fc.WELL)
    return c.digest(
        [
            {k: v for k, v in row.items() if k in c.fc.FIELD or k.startswith(prefixes)}
            for row in rows
        ]
    )


def flow_control(folder, tol):
    stem = folder / c.fc.DECK
    meta = json.loads((folder / "timing.json").read_text())
    rows = c.pressure.flow_rows(folder)
    work = c.flow_work(stem.with_suffix(".log").read_text(), meta["steps"], len(rows))
    meta.update(work)
    path = stem.with_suffix(".tsv")
    meta["residual_sha256"] = c.fc.sha(path)
    defects, solves = residuals(
        path.read_text().splitlines(), tol, [(r["TIME"], r["TIMESTEP"]) for r in rows]
    )
    result = audit.flow_inventory(folder)
    result.update(
        run=meta,
        reservoir_sha256=reservoir_digest(rows),
        tracer_sha256=c.digest([[r[k] for k in c.fc.TRACE] for r in rows]),
        totals={n: rows[-1]["FTPT" + n] for n in BATCH},
        injected=rows[-1]["FTITHTO"],
        produced=c.well_production(rows, "HTO")["B-2H"],
        defects=defects,
        series=[
            [*well, r["FTPRHTO"], *solve]
            for well, r, solve in zip(
                c.producer_series(rows), rows, solves, strict=True
            )
        ],
    )
    return result


def darcy_control(path, tol, source):
    meta = json.loads(path.read_text())
    rows = meta.pop("reports")
    meta.pop("completions", None)
    if not (
        meta["active"] == 44431
        and not meta["gpu_assemblies"]
        and meta["accepted"] == len(rows)
        and meta["audit_species"] == "HTO"
        and meta["endpoint_continuation"]
        and meta["audit_tolerance"] == float(tol)
    ):
        raise ValueError("unexpected Darcy HTO configuration")
    meta.update(
        max_imbalance=c.check_tracer(rows),
        raw_sha256=c.fc.sha(path),
        source_sha256=c.pressure.source_digest(source),
    )
    c.fc.check_dates(c.fc.project([r for r in rows if r["report"]]))
    primary = [{k: v for k, v in r.items() if not k.startswith("audit_")} for r in rows]
    series = []
    for r in rows:
        field = math.fsum(v for k, v in r.items() if k.startswith("audit_rate_"))
        series.append(
            [
                r["TIME"],
                field,
                r.get("audit_rate_B-2H", 0.0),
                r["audit_reduction"],
                r["audit_linear_defect"],
                r["audit_refinements"],
            ]
        )
    end = rows[-1]
    return {
        "run": meta,
        "primary_sha256": c.digest(primary),
        "series": series,
        "physical_totals": {n: end["FTPT" + n] for n in BATCH},
        "physical_series_sha256": c.digest(
            [
                [
                    r["TIME"],
                    r["FTPRHTO"],
                    r.get("WTPRHTO_B-2H", 0.0),
                    r.get("WWPR_B-2H", 0.0),
                ]
                for r in rows
            ]
        ),
        "audit": {
            k: end["audit_" + k]
            for k in (
                "inventory",
                "produced",
                "injected",
                "lost",
                "clipped",
                "linear_defect",
            )
        },
    }


def integrate(series):
    """Field and well rates are end-of-step, piecewise constant."""
    prev = well = field = 0.0
    for t, q, w in series:
        if not (t > prev and 0 <= w <= q + 1e-8 and all(map(math.isfinite, (t, q, w)))):
            raise ValueError("invalid HTO rate or time")
        well += (t - prev) * w
        field += (t - prev) * q
        prev = t
    return field, well


def check_darcy(control, tol, baseline):
    meta = control["run"]
    series = control["series"]
    old = baseline["series"]
    if (
        len(series) != len(old)
        or meta["accepted"] != len(series)
        or [r[0] for r in series] != [r[0] for r in old]
        or control["physical_series_sha256"]
        != c.digest([[r[0], r[1], r[2], r[6]] for r in old])
    ):
        raise ValueError("changed conservative HTO history")
    if (
        not meta["endpoint_continuation"]
        or meta["audit_species"] != "HTO"
        or meta["audit_tolerance"] != float(tol)
        or max(meta["max_imbalance"].values()) > 1e-9
        or not all(
            0 <= r[3] <= float(tol) and math.isfinite(r[4]) and 0 <= r[5] <= 256
            for r in series
        )
    ):
        raise ValueError("invalid Darcy audit or tracer balance")
    field, well = integrate([r[:3] for r in series])
    a = control["audit"]
    if (
        not math.isclose(field, a["produced"], abs_tol=1e-6, rel_tol=1e-11)
        or not math.isclose(a["injected"], baseline["darcy"]["injected"], rel_tol=1e-12)
        or a["clipped"] != 0
        or a["linear_defect"] != series[-1][4]
        or abs(a["inventory"] + field + a["lost"] - a["injected"] - a["linear_defect"])
        > 1e-4
    ):
        raise ValueError("signed audit residual does not close ledger")
    return {
        "field": field,
        "B2H": well,
        "linear_defect": a["linear_defect"],
        "refined_steps": [[r[0], r[5]] for r in series if r[5]],
    }


def check_flow(control, tol, fm):
    meta = control["run"]
    series = control["series"]
    if (
        meta["exit"]
        or meta["package"] != fm["package"]
        or meta["tolerance"] != tol
        or meta["input_sha256"] != fm["input_sha256"]
        or meta["command"][4:] != fm["command"][1:]
        or any(
            meta[k] != fm[k]
            for k in ("steps", "accepted", "rejected", "newton", "linear")
        )
        or len(series) != fm["accepted"]
        or c.digest([r[0] for r in series]) != fm["step_grid_sha256"]
    ):
        raise ValueError("changed Flow inputs, solver work or times")
    pulse = {}
    defect = prev = 0.0
    for r, stock in zip(series, fm["HTO_B2H"], strict=True):
        t, water, _, _, _, q, it, dt = r
        if (
            t != stock[0]
            or water != stock[1]
            or not (dt > 0 and math.isclose(t - prev, dt, abs_tol=0.00025))
            or not math.isfinite(q)
            or not 0 <= it <= 100
            or (t < 685 and (q or it))
        ):
            raise ValueError("changed B-2H water path or bad tracer residual")
        defect += q * dt * 86400.0
        if t in (685, 725):
            pulse[str(int(t))] = defect
        prev = t
    field, well = integrate([[r[0], r[4], r[3]] for r in series])
    if (
        not math.isclose(field, control["totals"]["HTO"], rel_tol=1e-6)
        or not math.isclose(well, control["produced"], abs_tol=1e-6)
        or control["injected"] != 6_898_000
        or defect != control["defects"]["HTO"]
    ):
        raise ValueError("inconsistent Flow HTO integral")
    excess = control["inventory"] + control["totals"]["HTO"] - control["injected"]
    return {
        "field": control["totals"]["HTO"],
        "B2H": well,
        "linear_defect": defect,
        "pulse_defect": pulse,
        "excess_before_losses": excess,
        "implied_loss": defect - excess,
    }


def stock_pulse(release):
    folder = ROOT / ".data" / ("norne-pulse-" + release)
    meta = json.loads((folder / "timing.json").read_text())
    rows = c.pressure.flow_rows(folder)
    meta.update(
        c.flow_work(
            (folder / "NORNE_ATW2013.log").read_text(), meta["steps"], len(rows)
        )
    )
    if rows[-1]["TIME"] != 725:
        raise ValueError("incomplete pulse history")
    result = {"run": meta}
    for day in (685, 725):
        (row,) = [r for r in rows if r["TIME"] == day]
        result[str(day)] = {
            **audit.flow_inventory(folder, pulse_day=day),
            "injected": row["FTITHTO"],
            "produced": row["FTPTHTO"],
        }
    return result


def check_pulse(data, fm):
    out = {}
    for release in ("2024.10", "2026.10"):
        stock = data[release]
        meta = stock["run"]
        if (
            meta["exit"]
            or release not in meta["version"]
            or meta["command"] != fm["command"]
            or meta["input_sha256"] != data["2024.10"]["run"]["input_sha256"]
            or meta["input_sha256"][c.fc.DECK] != fm["input_sha256"][c.fc.DECK]
            or meta["reports"] != {"685": 102, "725": 108}
        ):
            raise ValueError("changed stock pulse controls")
        out[release] = {}
        for day in ("685", "725"):
            record = stock[day]
            if (
                record["injected"] != 6_898_000
                or not 0 <= record["produced"] < 1
                or not record["inventory"] > 0
            ):
                raise ValueError("unexpected pulse dose or production")
            out[release][day] = (
                record["inventory"] + record["produced"] - record["injected"]
            )
    return out


def verify(data):
    fm, _ = c.load(c.OUT / "flow-events.json")
    baseline = json.loads(audit.OUT.read_text())
    primary = audit.verify(baseline)
    loose, tight = (data[t] for t in TOLS)
    flow, other = loose["flow"], tight["flow"]
    if (
        flow["run"]["installed_header_sha256"]
        != other["run"]["installed_header_sha256"]
        or flow["run"]["configured_header_sha256"]
        == other["run"]["configured_header_sha256"]
        or flow["run"]["build"] != other["run"]["build"]
        or flow["reservoir_sha256"] != other["reservoir_sha256"]
        or flow["reservoir_sha256"] != data["stock"]["reservoir_sha256"]
        or flow["tracer_sha256"] != data["stock"]["tracer_sha256"]
        or [r[:4] for r in flow["series"]] != fm["HTO_B2H"]
    ):
        raise ValueError("Flow control failed to reproduce the stock trajectory")
    if (
        loose["darcy"]["primary_sha256"] != tight["darcy"]["primary_sha256"]
        or loose["darcy"]["run"]["source_sha256"]
        != tight["darcy"]["run"]["source_sha256"]
        or loose["darcy"]["physical_totals"] != tight["darcy"]["physical_totals"]
    ):
        raise ValueError("audit affected the primary solution")
    result = {}
    for tol in TOLS:
        d, f = data[tol]["darcy"], data[tol]["flow"]
        rust = check_darcy(d, tol, baseline)
        opm = check_flow(f, tol, fm)
        flow_well = [r[:4] for r in f["series"]]
        physical = [
            [t, w, q / w if w else 0.0, q] for t, _, q, _, _, _, w in baseline["series"]
        ]
        result[tol] = {
            "flow": opm,
            "darcy_audit": rust,
            "physical_B2H_difference": c.attribute(physical, flow_well),
            "relative_B2H": primary["darcy"]["B2H"] / opm["B2H"] - 1,
            "relative_field": {
                n: d["physical_totals"][n] / f["totals"][n] - 1 for n in BATCH
            },
        }
    result["stock_pulse_excess"] = check_pulse(data["pulse"], fm)
    for day, defect in result["1e-2"]["flow"]["pulse_defect"].items():
        if abs(defect - result["stock_pulse_excess"]["2024.10"][day]) > 2.0:
            raise ValueError("signed defect differs from stock pulse balance")
    return result


def collect(source):
    rows = c.pressure.flow_rows(c.EVENT)
    fm, _ = c.load(c.OUT / "flow-events.json")
    if (
        c.fc.sha((c.EVENT / c.fc.DECK).with_suffix(".UNSMRY"))
        != fm["binary_sha256"]["UNSMRY"]
    ):
        raise ValueError("unexpected stock summary")
    data = {
        "stock": {
            "reservoir_sha256": reservoir_digest(rows),
            "tracer_sha256": c.digest([[r[k] for k in c.fc.TRACE] for r in rows]),
        }
    }
    for t in TOLS:
        data[t] = {
            "darcy": darcy_control(ROOT / ".data" / f"audit-{t}.json", t, source),
            "flow": flow_control(ROOT / ".data" / f"flow-linear-{t}", t),
        }
    data["pulse"] = {
        release: stock_pulse(release) for release in ("2024.10", "2026.10")
    }
    data["comparison"] = verify(data)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", type=Path, metavar="DARCY_SOURCE")
    args = parser.parse_args()
    if args.collect:
        OUT.write_text(
            json.dumps(collect(args.collect), separators=(",", ":"), allow_nan=False)
            + "\n"
        )
    data = json.loads(OUT.read_text())
    if verify(data) != data["comparison"]:
        raise ValueError("stale tracer comparison")
    print(json.dumps(data["comparison"], indent=2))
