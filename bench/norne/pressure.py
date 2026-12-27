"""Separate time discretization from control selection in the Norne BHP comparison."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.flow.run import arrays
from bench.norne import full_compare as fc

OUT = ROOT / "results/norne/pressure"
REPLAY = ROOT / ".data/full-final.json"
CONTROLS = ROOT / ".data/norne-full-flow-controls"
EVENTS = ((2521, "C-1H", "WWIR"), (2764, "E-3CH", "WOPR"))
SHUT = ((345, "C-1H"), (421, "C-4H"))


def flow_rows(folder):
    base = folder / fc.DECK
    spec = dict(arrays(base.with_suffix(".SMSPEC")))
    names = [
        f"{k}_{w}" if k.startswith("W") else k
        for k, w in zip(spec["KEYWORDS"], spec["WGNAMES"], strict=True)
    ]
    return [
        dict(zip(names, v, strict=True))
        for k, v in arrays(base.with_suffix(".UNSMRY"))
        if k == "PARAMS"
    ]


def endpoints(rows):
    t = [r["TIME"] for r in rows]
    if (
        len(t) != 351
        or t[-1] != 3312
        or any(a >= b for a, b in zip([0, *t[:-1]], t, strict=True))
    ):
        raise ValueError("unexpected Flow step grid")
    return "".join(f"{round(x) if abs(x - round(x)) < 1e-4 else x}\n" for x in t)


def lookup(rows, day, well, rate):
    (row,) = [v for v in rows if v["TIME"] == day]
    return {"bar": row["WBHP_" + well], rate: row[rate + "_" + well]}


def source_digest(source):
    files = [Path("Cargo.toml"), Path("Cargo.lock"), Path("build.rs")]
    for pattern in ["src/**/*.rs", "cuda/*.cu", "cuda/*.cuh"]:
        files.extend(path.relative_to(source) for path in source.glob(pattern))
    digest = hashlib.sha256()
    for path in sorted(files, key=lambda p: p.as_posix()):
        digest.update(path.as_posix().encode() + b"\0" + (source / path).read_bytes())
    return digest.hexdigest()


def collect(source):
    base = flow_rows(fc.FLOW)
    newer = flow_rows(fc.FLOW_GPU)
    modified = flow_rows(CONTROLS)
    stats = json.loads((CONTROLS / "timing.json").read_text())
    if stats["steps"] != len(modified) or stats["exit"] or modified[-1]["TIME"] != 3312:
        raise ValueError("incomplete control sensitivity")
    for start, stop in ((2510, 2521), (2733, 2764)):
        if not set(range(start, stop + 1)).issubset({x["TIME"] for x in modified}):
            raise ValueError("daily control check incomplete")
    meta = json.loads(REPLAY.read_text())
    meta["source_sha256"] = source_digest(source)
    if (
        meta["source_sha256"]
        != fc.decode((fc.OUTPUT / "darcy-adaptive.json").read_text())[0][
            "source_sha256"
        ]
    ):
        raise ValueError("replay source and GPU source differ")
    meta["command"] = [
        "darcy-history",
        fc.DECK,
        "--all",
        "--endpoints",
        "steps.txt",
        "--reports-only",
        "--cells",
        "final.csv",
        "--verbose",
    ]
    rows = meta.pop("reports")
    meta.pop("completions", None)
    fc.check_dates(rows)
    if meta["active"] != 44431 or meta["accepted"] < 351 or meta["gpu_assemblies"]:
        raise ValueError("expected full CPU replay")
    flow, reference = fc.decode((fc.OUTPUT / "flow.json").read_text())
    if flow["binary_sha256"]["UNSMRY"] != fc.sha(
        (fc.FLOW / fc.DECK).with_suffix(".UNSMRY")
    ):
        raise ValueError("different source endpoints")
    if len(reference) != len(rows):
        raise ValueError("missing report dates")
    out = {
        "control_run": stats,
        "control_log": fc.control_events(
            (CONTROLS / fc.DECK).with_suffix(".log").read_text()
        ),
        "events": [],
    }
    for day, well, rate in EVENTS:
        entry = {
            "day": day,
            "well": well,
            "original": lookup(base, day, well, rate),
            "gpu_flow": lookup(newer, day, well, rate),
            "daily": lookup(modified, day, well, rate),
            "replay": lookup(rows, day, well, rate),
        }
        out["events"].append(entry)
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "steps.txt").write_text(endpoints(base))
    (OUT / "controls.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    (OUT / "replay.json").write_text(fc.compact(meta, fc.project(rows)))


def compare():
    _, flow = fc.decode((fc.OUTPUT / "flow.json").read_text())
    meta, rows = fc.decode((OUT / "replay.json").read_text())
    dates = list(map(float, (OUT / "steps.txt").read_text().split()))
    if len(dates) != 351 or not {r["TIME"] for r in flow}.issubset(dates):
        raise ValueError("missing schedule endpoints")
    result = {
        "targets": len(dates),
        "actual": meta["accepted"],
        "rejected": meta["rejected"],
    }
    if meta["accepted"] < len(dates):
        raise ValueError("too few accepted steps")
    cases = {"cpu_replay": rows}
    for path in sorted(fc.OUTPUT.glob("darcy-*.json")):
        cases[path.stem] = fc.decode(path.read_text())[1]
    fine = json.loads(fc.FINE.read_text())["reports"]
    old = json.loads((fc.FINE.parent / "h100.json").read_text())["adaptive"][
        "validation"
    ]["reports"]
    for key, values in cases.items():
        data = fc.pressures(values, flow, flow, require_all=True, paired_rates=True)
        data.pop("worst_connected_by_well")
        result[key] = data
    controls = json.loads((OUT / "controls.json").read_text())
    if len(controls["events"]) != len(EVENTS) or controls["control_run"]["exit"]:
        raise ValueError("incomplete control comparison")
    result["events"] = []
    for row, (day, well, rate) in zip(controls["events"], EVENTS, strict=True):
        if (row["day"], row["well"]) != (day, well):
            raise ValueError("wrong control event")
        event = {"day": day, "well": well}
        for key, values in {
            "flow": flow,
            "gpu_flow": fc.decode((fc.OUTPUT / "flow_gpu.json").read_text())[1],
            **cases,
        }.items():
            (p,) = [r["WBHP_" + well] for r in values if r["TIME"] == day]
            event[key] = p
        for label, expected in (
            ("flow", "original"),
            ("gpu_flow", "gpu_flow"),
            ("cpu_replay", "replay"),
        ):
            if event[label] != row[expected]["bar"]:
                raise ValueError("control archive mismatch")
        event["daily_flow"] = row["daily"]["bar"]
        result["events"].append(event)
    result["winter"] = []
    for day, name in SHUT:
        entry = {"well": name, "day": day}
        for label, v in {
            "quarter_day_flow": fine,
            "flow": flow,
            "winter_adaptive": old,
            **cases,
        }.items():
            (sample,) = [r for r in v if r["TIME"] == day]
            entry[label] = sample["WBHP_" + name]
        result["winter"].append(entry)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT)
    g = parser.add_mutually_exclusive_group()
    g.add_argument("--collect", action="store_true")
    g.add_argument("--write", action="store_true")
    g.add_argument("--endpoints", type=Path)
    args = parser.parse_args()
    if args.endpoints:
        args.endpoints.write_text(endpoints(flow_rows(fc.FLOW)))
    else:
        if args.collect:
            collect(args.source)
        result = compare()
        path = OUT / "comparison.json"
        if args.write or args.collect:
            path.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
        elif result != json.loads(path.read_text()):
            raise ValueError("stale pressure comparison")
        print(result["winter"], result["cpu_replay"]["both_zero_rate"])
