"""Verify pressure transients and seven tracer histories without paid calls."""

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from bench.norne import full_compare as fc
from bench.norne import pressure, shutdown

OUT = fc.OUTPUT.parent / "crossflow"
EVENT = ROOT / ".data/norne-full-flow-events"
MODES = ("fast", "event", "replay", "shutdown")
GRIDS = {
    "replay": pressure.OUT / "steps.txt",
    "shutdown": pressure.OUT / "shut-steps.txt",
    "refined": OUT / "event-steps.txt",
}
WINDOWS = ("event", "shutdown", "refined")


def load(path):
    return fc.decode(path.read_text())


def store(label, meta, rows):
    fc.check_dates(rows)
    meta["selected_sha256"] = digest(rows)
    (OUT / (label + ".json")).write_text(fc.compact(meta, rows))


def digest(rows):
    return hashlib.sha256(
        json.dumps(rows, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def check_tracer(rows):
    result = {}
    for name in fc.TRACERS:
        worst = fc.tracer_history(rows, name, gross=True)
        # Reintegrate every accepted step separately, including cutbacks.
        start = produced = injected = 0.0
        for row in rows:
            dt = row["TIME"] - start
            if not dt > 0 or min(row["FTPR" + name], row["FTIR" + name]) < 0:
                raise ValueError("unordered events")
            produced += dt * row["FTPR" + name]
            injected += dt * row["FTIR" + name]
            start = row["TIME"]
            for value, key in [(produced, "FTPT"), (injected, "FTIT")]:
                if not math.isclose(
                    value, row[key + name], abs_tol=1e-9, rel_tol=1e-11
                ):
                    raise ValueError(f"inconsistent integral of {key}{name} at {start}")
        result[name] = worst
    return result


def well_production(rows, tracer):
    prefix = "WTPR" + tracer + "_"
    totals = {}
    start = 0.0
    for row in rows:
        dt = row["TIME"] - start
        if not dt > 0:
            raise ValueError("invalid well history")
        for k, rate in row.items():
            if k.startswith(prefix):
                name = k[len(prefix) :]
                totals[name] = totals.get(name, 0.0) + rate * dt
        start = row["TIME"]
    if not math.isclose(
        math.fsum(totals.values()), rows[-1]["FTPT" + tracer], rel_tol=1e-6
    ):
        raise ValueError("well tracer rates do not reproduce the field total")
    return {k: v for k, v in sorted(totals.items()) if v}


def producer_series(rows, tracer="HTO", well="B-2H"):
    keys = ["WWPR_" + well, "WTPC" + tracer + "_" + well, "WTPR" + tracer + "_" + well]
    return [[r["TIME"], *(r.get(k, 0.0) for k in keys)] for r in rows]


def attribute(actual, reference):
    """Symmetric product difference with backward Euler substep weights."""
    if not actual or not reference or actual[-1][0] != reference[-1][0]:
        raise ValueError("producer history length mismatch")
    start = 0.0
    j = 0
    water = concentration = net = 0.0
    for t, q, x, production in actual:
        if j >= len(reference):
            raise ValueError("trailing step")
        end, r, y, base = reference[j]
        if not start < t <= end:
            raise ValueError("missing or out-of-order target")
        for rate, c, p in [(q, x, production), (r, y, base)]:
            if not math.isclose(rate * c, p, rel_tol=2e-6, abs_tol=1e-8):
                raise ValueError("producer concentration inconsistent with rate")
        dt = t - start
        water += dt * (q - r) * (x + y) * 0.5
        concentration += dt * (x - y) * (q + r) * 0.5
        net += dt * (production - base)
        start = t
        if t == end:
            j += 1
    if j != len(reference) or abs(water + concentration - net) > 0.001:
        raise ValueError("inconsistent HTO attribution")
    return {"water_rate": water, "concentration": concentration, "net": net}


def outside_tracer_screen(pair, mode):
    limit = 0.01 if mode in GRIDS else 0.015
    return {
        t: v for t in fc.TRACERS if abs(v := pair["relative_final"]["FTPT" + t]) > limit
    }


def extract_darcy(label, path):
    meta = json.loads(path.read_text())
    rows = meta.pop("reports")
    meta.pop("completions", None)
    mode = label.split("-")[-1]
    gpu = label.startswith("gpu-")
    args = meta["command"]
    if (
        mode not in (*MODES, "refined")
        or meta["manifest_sha256"] != fc.MANIFEST
        or meta["active"] != 44431
        or not meta["accepted"] == len(rows)
        or gpu != bool(meta["gpu_assemblies"])
        or "--flow-tracers" not in args
        or gpu != ("--gpu" in args)
    ):
        raise ValueError(f"incomplete or wrong backend in {label}")
    by_day = shutdown.indexed(rows)
    if mode in GRIDS:
        path = GRIDS[mode]
        if (
            args[args.index("--endpoints") + 1] != path.name
            or not set(map(float, path.read_text().split())) <= by_day.keys()
        ):
            raise ValueError("missing replay time")
    elif (
        "--endpoints" in args
        or args[args.index("--max-dt") + 1] != "3"
        or ("--event-steps" if mode == "event" else "--newton-only") not in args
    ):
        raise ValueError("expected independent run")
    meta["max_tracer_imbalance"] = check_tracer(rows)
    if mode == "refined":
        meta["HTO_well_production"] = well_production(rows, "HTO")
        meta["HTO_B2H"] = producer_series(rows)
        if label == "cpu-track-refined":
            meta["pulse"] = pulse(rows)
    reports = [r for r in rows if r["report"]]
    selected = fc.project(reports)
    for old, keep in zip(reports, selected, strict=True):
        for t in fc.TRACERS:
            label_t = "sea" if t == "SEA" else t
            for suffix in (
                "in_place",
                "opening_balance",
                "crossflow_loss",
                "balance_error",
            ):
                key = f"{label_t}_{suffix}"
                keep[key] = old.get(key, 0.0)
    meta["step_grid_sha256"] = digest([r["TIME"] for r in rows])
    meta["step_max_days"] = max(
        t - s for s, t in zip([0.0, *list(by_day)[:-1]], by_day, strict=True)
    )
    if mode in WINDOWS:
        meta["transients"] = transients(by_day)
    store(label, meta, selected)


def stops():
    return json.loads((pressure.OUT / "shut.json").read_text())["traces"]


def transients(by_day):
    data = []
    for event in stops():
        well = event["well"]
        for t, _, _ in event["values"]:
            if t not in by_day:
                continue
            r = by_day[t]
            if any(abs(r.get(k + "_" + well, 0)) > 1e-7 for k in fc.WELL[1:]):
                raise ValueError(f"flowing in stop window {well} on {t}")
            data.append([well, t, r["WBHP_" + well]])
    return data


def pulse(rows):
    """Summary values at the first HTO pulse, before tracer breakthrough."""
    (row,) = [s for s in rows if s["TIME"] == 685]
    keys = ("WOPR_B-1H", "WBHP_B-1H", "WBHP_B-2H", "WWIR_C-1H", "FTITHTO")
    if not all(math.isfinite(row[k]) for k in keys) or not math.isclose(
        row["FTITHTO"], 6_898_000, rel_tol=1e-7
    ):
        raise ValueError("invalid first HTO pulse")
    return {k: row[k] for k in keys}


def flow_work(log, attempts, accepted):
    # Flow counts failed trials, but UNSMRY only records accepted steps.
    starts = len(re.findall(r"(?m)^Starting time step ", log))
    cuts = len(re.findall(r"(?m)^Timestep chopped to ", log))
    if starts != attempts or accepted + cuts != attempts:
        raise ValueError("unexplained difference between attempts and summary rows")
    return {"accepted": accepted, "rejected": cuts}


def collect_flow():
    raw = pressure.flow_rows(EVENT)
    by_day = shutdown.indexed(raw)
    meta = json.loads((EVENT / "timing.json").read_text())
    log = (EVENT / fc.DECK).with_suffix(".log").read_text()
    meta.update(flow_work(log, meta["steps"], len(raw)))
    meta["HTO_well_production"] = well_production(raw, "HTO")
    meta["HTO_B2H"] = producer_series(raw)
    original = load(fc.OUTPUT / "flow.json")[1]
    if (
        meta["exit"]
        or meta["input_sha256"]
        != json.loads((pressure.OUT / "shut.json").read_text())["flow"]["input_sha256"]
        or "--solver-max-time-step-in-days=3" not in meta["command"]
    ):
        raise ValueError("unexpected event reference")
    meta["binary_sha256"] = {
        k: fc.sha((EVENT / fc.DECK).with_suffix("." + k)) for k in ("SMSPEC", "UNSMRY")
    }
    meta["step_max_days"] = max(
        t - s for s, t in zip([0.0, *list(by_day)[:-1]], by_day, strict=True)
    )
    meta["transients"] = transients(by_day)
    meta["step_grid_sha256"] = digest(list(by_day))
    GRIDS["refined"].write_text("".join(f"{t}\n" for t in by_day))
    meta["oscillating_controls"] = fc.control_events(log)
    store("flow-events", meta, fc.project([by_day[r["TIME"]] for r in original]))


def transient_metrics(values, reference):
    lookup = {(w, t): b for w, t, b in reference}
    if (
        len(lookup) != 496
        or len(values) != 496
        or len(values) != len({(w, t) for w, t, _ in values})
    ):
        raise ValueError("incorrect transient count")
    points = []
    for w, t, a in values:
        if (w, t) not in lookup or not all(
            math.isfinite(x) and x > 0 for x in (a, lookup[w, t])
        ):
            raise ValueError("incorrect transient")
        points.append((w, t, a, lookup[w, t]))
    return fc.pressure_stats(points)


def short(rows, reference):
    by_day = shutdown.indexed(rows)
    wanted = {(e["well"], e["day"]) for e in stops()}
    points = [
        (w, t, by_day[t]["WBHP_" + w], b) for w, t, b in reference if (w, t) in wanted
    ]
    if len(points) != 30 or not all(
        by_day[t].get("STOP_" + w) for w, t, _, _ in points
    ):
        raise ValueError("missing a short stop")
    return fc.pressure_stats(points)


def comparison(rows, ref):
    data = fc.measure(rows, ref, ref)
    del data["bhp"]["worst_connected_by_well"]
    return data


def check_run(path, mode):
    """Validate an unfiltered CLI history against both reference grids."""
    result = json.loads(path.read_text())
    rows = result["reports"]
    if result["accepted"] != len(rows) or result["active"] != 44431:
        raise ValueError("expected the full, unfiltered Norne history")
    days = shutdown.indexed(rows)
    if (
        mode in GRIDS
        and not set(map(float, GRIDS[mode].read_text().split())) <= days.keys()
    ):
        raise ValueError("missing replay time")
    if mode not in GRIDS and any(
        t - s > 3 for s, t in zip([0.0, *list(days)[:-1]], days, strict=True)
    ):
        raise ValueError("independent step exceeds three days")
    check_tracer(rows)
    selected = fc.project([r for r in rows if r["report"]])
    fc.check_dates(selected)
    ref_meta, refined = load(OUT / "flow-events.json")
    original = load(fc.OUTPUT / "flow.json")[1]
    reference = original if mode in ("shutdown", "replay") else refined
    pair = comparison(selected, reference)
    for k in ("FOPT", "FWPT", "FGPT"):
        if abs(pair["relative_final"][k]) > 0.005:
            raise ValueError("cumulative field production outside regression bounds")
    if mode in WINDOWS:
        quarter = [[e["well"], t, v] for e in stops() for t, v, _ in e["values"]]
        ref = quarter if mode == "shutdown" else ref_meta["transients"]
        transient = transient_metrics(transients(days), ref)
        if transient["rmse_bar"] > 2.65 or short(selected, ref)["rmse_bar"] > 2.3:
            raise ValueError("shutdown pressures outside regression bounds")
    both = pair["bhp"]["both_zero_rate"]
    if both["count"] < 575 or (
        mode in ("event", "replay", "refined") and both["rmse_bar"] > 0.85
    ):
        raise ValueError("connected stop count or pressure outside regression bounds")
    failures = outside_tracer_screen(pair, mode)
    if failures:
        raise ValueError(
            f"tracer production outside regression bounds (relative error) {failures}"
        )
    print("verified", path, mode, result["accepted"], "steps", both["count"], "stops")


def compare():
    base = load(fc.OUTPUT / "flow.json")[1]
    meta, flow = load(OUT / "flow-events.json")
    targets = list(map(float, GRIDS["refined"].read_text().split()))
    if (
        meta["selected_sha256"] != digest(flow)
        or meta["step_grid_sha256"] != digest(targets)
        or meta["accepted"] != len(targets)
        or meta["steps"] != meta["accepted"] + meta["rejected"]
        or meta["step_max_days"] > 3
        or not {r["TIME"] for r in flow} <= set(targets)
        or not {
            "--solver-max-time-step-in-days=3",
            "--tolerance-cnv=0.0001",
            "--tolerance-cnv-relaxed=0.0001",
            "--tolerance-mb-relaxed=1e-7",
        }
        <= set(meta["command"])
    ):
        raise ValueError("changed reference")
    refined = meta["transients"]
    quarter = [[e["well"], t, v] for e in stops() for t, v, _ in e["values"]]
    data = {}
    experiments = {
        p.stem: p for p in sorted(OUT.glob("*-*.json")) if p.stem != "flow-events"
    }
    expected = {
        f"{prefix}-{mode}" for prefix in ("cpu-before", "gpu") for mode in MODES
    }
    if set(experiments) != expected | {
        "cpu-replay",
        "cpu-shutdown",
        "cpu-event",
        "cpu-refined",
        "cpu-track-event",
        "cpu-track-refined",
        "cpu-track-replay",
    }:
        raise ValueError("missing or unrecognized run in crossflow archive")
    for label, path in {
        "original": fc.OUTPUT / "flow.json",
        "previous-fast": fc.OUTPUT / "darcy-fast.json",
        "previous-adaptive": fc.OUTPUT / "darcy-adaptive.json",
        "previous-replay": pressure.OUT / "replay.json",
        **experiments,
    }.items():
        m, rows = load(path)
        pair = {
            "original_flow": comparison(rows, base),
            "event_flow": comparison(rows, flow),
            "short_stops": short(rows, quarter),
            "short_stops_event_flow": short(rows, refined),
        }
        if label.startswith(("cpu-", "gpu-")):
            mode = label.split("-")[-1]
            device = label.startswith("gpu-")
            if (
                bool(m["gpu_assemblies"]) != device
                or device != ("--gpu" in m["command"])
                or device != bool(m["gpu_tracer_steps"])
                or ("transients" in m) != (mode in WINDOWS)
                or ("--endpoints" in m["command"]) != (mode in GRIDS)
                or "--flow-tracers" not in m["command"]
                or m["manifest_sha256"] != fc.MANIFEST
                or m["active"] != 44431
                or not re.fullmatch("[0-9a-f]{64}", m["source_sha256"])
                or (
                    mode in GRIDS
                    and m["command"][m["command"].index("--endpoints") + 1]
                    != GRIDS[mode].name
                )
                or (
                    mode not in GRIDS
                    and (
                        m["step_max_days"] > 3
                        or ("--event-steps" if mode == "event" else "--newton-only")
                        not in m["command"]
                    )
                )
                or m["accepted"] < 247
                or m["process_s"] < m["simulation_s"]
                or m["peak_rss_kib"] <= 0
                or m["selected_sha256"] != digest(rows)
            ):
                raise ValueError(f"changed results in {label}")
            reference = (
                "original_flow" if mode in ("shutdown", "replay") else "event_flow"
            )
            pair["tracer_screen_failures"] = outside_tracer_screen(
                pair[reference], mode
            )
            if mode == "refined":
                a, b = m["HTO_well_production"], meta["HTO_well_production"]
                breakdown = attribute(m["HTO_B2H"], meta["HTO_B2H"])
                if (
                    not math.isclose(
                        breakdown["net"], a["B-2H"] - b["B-2H"], abs_tol=1e-6
                    )
                    or [t[0] for t in meta["HTO_B2H"]] != targets
                    or digest([t[0] for t in m["HTO_B2H"]]) != m["step_grid_sha256"]
                ):
                    raise ValueError("B-2H rates or sample times differ")
                pair["HTO_B2H_difference_sm3"] = breakdown
                for totals, row in ((a, rows[-1]), (b, flow[-1])):
                    if not math.isclose(
                        math.fsum(totals.values()), row["FTPTHTO"], rel_tol=1e-6
                    ):
                        raise ValueError("inconsistent HTO well total")
                pair["HTO_well_difference_sm3"] = {
                    k: a.get(k, 0.0) - b.get(k, 0.0)
                    for k in sorted(a.keys() | b.keys())
                }
            for t in fc.TRACERS:
                if (
                    fc.tracer_history(rows, t, gross=True)
                    > m["max_tracer_imbalance"][t] + 1e-14
                ):
                    raise ValueError("invalid balance")
            if "transients" in m:
                pair["quarter_day"] = transient_metrics(m["transients"], quarter)
                pair["quarter_day_event_flow"] = transient_metrics(
                    m["transients"], refined
                )
        data[label] = pair
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect-flow", action="store_true")
    parser.add_argument(
        "--collect",
        type=Path,
        help="Directory containing fast, event, replay and shutdown results",
    )
    parser.add_argument(
        "--prefix", choices=("gpu", "cpu", "cpu-before", "cpu-track"), default="cpu"
    )
    parser.add_argument(
        "--modes", nargs="+", choices=(*MODES, "refined"), default=MODES
    )
    parser.add_argument(
        "--check-run",
        type=Path,
        help="Check a fresh darcy-history JSON with one --modes value",
    )
    args = parser.parse_args()
    if args.check_run:
        if args.collect or args.collect_flow or len(args.modes) != 1:
            parser.error("check one run and specify one mode")
        check_run(args.check_run, args.modes[0])
        sys.exit()
    if args.collect or args.collect_flow:
        OUT.mkdir(exist_ok=True, parents=True)
        if args.collect:
            for mode in args.modes:
                extract_darcy(
                    args.prefix + "-" + mode,
                    args.collect / (mode + ".json"),
                )
        if args.collect_flow:
            collect_flow()
    if args.collect and not (OUT / "flow-events.json").exists():
        sys.exit()
    info = compare()
    report = OUT / "comparison.json"
    if args.collect or args.collect_flow:
        report.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    elif info != json.loads(report.read_text()):
        raise ValueError("stale crossflow archive")
    for label, pair in info.items():
        print(
            label,
            "short stop RMSE (bar)",
            pair["short_stops"]["rmse_bar"],
            pair["short_stops_event_flow"]["rmse_bar"],
        )
