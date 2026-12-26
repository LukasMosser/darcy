"""Pressure transient study for all Norne injector stops up to eight days."""

import argparse
import itertools
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from bench.norne import full_compare as fc
from bench.norne import pressure

OUT = pressure.OUT
REFERENCE = ROOT / ".data/norne-full-flow-shut"
RAW = ROOT / ".data/full-shut-replay.json"


def stops(rows, flow):
    """Identify events by prior injection and zero flow at a connected well."""
    by_day = {r["TIME"]: r for r in rows}
    for prev, row in itertools.pairwise(flow):
        start, end = prev["TIME"], row["TIME"]
        if end - start > 8:
            continue
        before = by_day[start]
        wells = sorted(
            k[5:]
            for k, v in row.items()
            if k.startswith("STOP_")
            and v
            and any(before.get(prefix + k[5:], 0) > 0 for prefix in ("WGIR_", "WWIR_"))
        )
        if wells:
            yield int(start), int(end), wells


def targets(times, events):
    grid = set(times)
    for start, end, _ in events:
        if not (start in grid and end in grid and start < end):
            raise ValueError("invalid shutdown window")
        grid = {t for t in grid if not start < t < end}
        grid.update(start + i / 4 for i in range(1, 4 * (end - start)))
    return sorted(grid)


def study():
    raw = pressure.flow_rows(fc.FLOW)
    _, flow = fc.decode((fc.OUTPUT / "flow.json").read_text())
    events = list(stops(raw, flow))
    if len(events) != 18 or sum(e - s for s, e, _ in events) != 76:
        raise ValueError("unexpected stop count or length")
    times = targets(map(float, pressure.endpoints(raw).split()), events)
    return events, "".join(f"{t}\n" for t in times)


def indexed(rows):
    result = {r["TIME"]: r for r in rows}
    if len(rows) != len(result) or rows[-1]["TIME"] != 3312:
        raise ValueError("duplicate or incomplete steps")
    return result


def collect(source):
    events, steps = study()
    raw = pressure.flow_rows(REFERENCE)
    flow = indexed(raw)
    info = json.loads((REFERENCE / "timing.json").read_text())
    if info["steps"] != len(raw) or info["exit"]:
        raise ValueError("incomplete Flow output")
    replay = json.loads(RAW.read_text())
    rows = indexed(replay.pop("reports"))
    if not set(map(float, steps.split())).issubset(rows):
        raise ValueError("Darcy did not visit all target boundaries")
    if (
        replay["active"] != 44431
        or replay["accepted"] != len(rows)
        or replay["gpu_assemblies"]
    ):
        raise ValueError("wrong CPU replay metadata")
    replay.pop("completions", None)
    replay["source_sha256"] = pressure.source_digest(source)
    if (
        replay["source_sha256"]
        != fc.decode((OUT / "replay.json").read_text())[0]["source_sha256"]
    ):
        raise ValueError("different replay source")
    traces = []
    for start, end, wells in events:
        for w in wells:
            values = []
            for n in range(1, 4 * (end - start) + 1):
                t = start + n / 4
                a, b = flow[t], rows[t]
                for trial in [a, b]:
                    if (
                        any(abs(trial.get(k + "_" + w, 0)) > 1e-7 for k in fc.WELL[1:])
                        or trial["WBHP_" + w] <= 0
                    ):
                        raise ValueError(f"{w} not stopped and connected on day {t}")
                values.append([t, a["WBHP_" + w], b["WBHP_" + w]])
            traces.append({"start": start, "day": end, "well": w, "values": values})
    record = {
        "flow": info,
        "replay": replay,
        "columns": ["day", "flow_bar", "replay_bar"],
        "traces": traces,
    }
    (OUT / "shut-steps.txt").write_text(steps)
    (OUT / "shut.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


def compare():
    record = json.loads((OUT / "shut.json").read_text())
    steps = list(map(float, (OUT / "shut-steps.txt").read_text().split()))
    original = indexed(fc.decode((fc.OUTPUT / "flow.json").read_text())[1])
    data = {
        label: indexed(fc.decode(path.read_text())[1])
        for label, path in {
            "original": fc.OUTPUT / "flow.json",
            "adaptive": fc.OUTPUT / "darcy-adaptive.json",
            "fast": fc.OUTPUT / "darcy-fast.json",
            "baseline_replay": OUT / "replay.json",
        }.items()
    }
    traces = record["traces"]
    windows = {(s["start"], s["day"]) for s in traces}
    if (
        len(windows) != 18
        or len({(s["well"], s["day"]) for s in traces}) != 30
        or len(traces) != 30
    ):
        raise ValueError("unexpected number of samples")
    if len(steps) != 637 or sorted(set(steps)) != steps or steps[-1] != 3312:
        raise ValueError("incorrect target times")
    points = {k: [] for k in (*data, "refined_replay", "replay_substeps")}
    for event in traces:
        w, start, day = event["well"], event["start"], event["day"]
        if (
            not original[day].get("STOP_" + w)
            or original[start].get("STOP_" + w)
            or not 0 < day - start <= 8
        ):
            raise ValueError("invalid shutdown")
        expected = [start + i / 4 for i in range(1, 4 * (day - start) + 1)]
        if expected != [r[0] for r in event["values"]] or expected != [
            t for t in steps if start < t <= day
        ]:
            raise ValueError("missing quarter-day samples")
        for t, p, a in event["values"]:
            if not (math.isfinite(p) and math.isfinite(a) and 0 < min(p, a)):
                raise ValueError("invalid BHP")
            points["replay_substeps"].append((w, t, a, p))
        _, p, a = event["values"][-1]
        points["refined_replay"].append((w, day, a, p))
        for name, rows in data.items():
            if not rows[day].get("STOP_" + w):
                raise ValueError("inconsistent well status")
            points[name].append((w, day, rows[day]["WBHP_" + w], p))
    return {k: fc.pressure_stats(v) for k, v in points.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--collect", action="store_true")
    mode.add_argument("--endpoints", type=Path)
    args = parser.parse_args()
    if args.endpoints:
        args.endpoints.write_text(study()[1])
    else:
        if args.collect:
            collect(args.source)
        result = compare()
        path = OUT / "shut-comparison.json"
        if args.collect:
            path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        elif result != json.loads(path.read_text()):
            raise ValueError("stale shut-in comparison")
        print(result)
