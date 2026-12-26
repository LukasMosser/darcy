"""Regress pressure-controlled production at gas startup in both SPE10 sectors."""

import argparse
import hashlib
import json
import os
import sys
import tempfile
from itertools import accumulate
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from bench.scale import check, run, schedule

OUT = check.ROOT / "startup"


def collect_refined():
    """Repeat the existing six-decimal CPU endpoint refinement with identical deck bytes."""
    os.environ["DARCY_AMG_THREADS"] = "1"
    folder = OUT / "refined"
    folder.mkdir(exist_ok=True, parents=True)
    for case in check.CASES:
        cpu, _ = check.read(case, "startup/cpu")
        reference, _ = check.read(case, "refined")
        deck, parent, durations = schedule.prepare(case, refine=True)
        sha = hashlib.sha256(deck).hexdigest()
        command = run.command_for("cpu", case)
        check.require(
            parent == check.CASES[case][1]
            and sha == reference["deck_sha256"]
            and durations == reference["durations"],
            "refined deck differs from Flow input",
        )
        check.require(
            command == cpu["command"]
            and run.digest(Path(command[0])) == cpu["binary_sha256"],
            "use the same CPU build as the independent run",
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / f"{case}.DATA"
            path.write_bytes(deck)
            command[1] = str(path)
            out = folder / f"{case}.csv"
            measurement = run.trial(command, out)
        command[1] = path.name
        meta = {
            "command": command,
            "binary_sha256": cpu["binary_sha256"],
            "deck_sha256": sha,
            "csv_sha256": run.digest(out),
            "with_output": measurement,
        }
        out.with_suffix(".json").write_text(
            json.dumps(meta, indent=2, allow_nan=False) + "\n"
        )
        print(case, measurement, flush=True)


def compare_rates(rows, reference):
    errors = check.compare(rows, reference)
    check.require(
        not errors["outside_limits"],
        f"failed sector screens {errors['outside_limits']}",
    )
    return errors


def verify_startup(meta, rows):
    """A one-day first step has a single endpoint rate and a single mass transfer."""
    check.require(
        rows[0]["day"] == 1
        and all(
            abs(rows[0][total] - rows[0][rate]) < 1e-7
            for total, rate in (("FOPT", "FOPR"), ("FGPT", "FGPR"), ("FGIT", "FGIR"))
        ),
        "first step has internal cuts or double-counted transfers",
    )
    check.require(
        len(meta["runs"]) == 3
        and all(
            measurement["darcy"]["rejected_steps"] == 0
            for measurement in [meta["with_output"], *meta["runs"]]
        ),
        "expected three trials without cutbacks",
    )


def refined(case, binary):
    """Check the whole refined trajectory and the eight aligned daily reports."""
    daily_flow, _ = check.matched(case, "refined")
    ref, reference = check.read(case, "refined")
    meta, rows = check.read(case, "startup/refined")
    check.require(
        meta["deck_sha256"] == ref["deck_sha256"] and meta["binary_sha256"] == binary,
        "refined input or CPU build changed",
    )
    times = list(accumulate(ref["durations"]))
    check.require(times == [r["day"] for r in rows], "misaligned refinement")
    check.validate_rows(case, rows)
    stats = meta["with_output"]["darcy"]
    check.validate_darcy_stats(case, "cpu", stats, len(times))
    aligned = [dict(r, requested_day=t) for r, t in zip(reference, times, strict=True)]
    return {
        "reports": len(times),
        "actual_steps": stats["accepted_steps"],
        "flow_steps": ref["with_output"]["steps"],
        "all": compare_rates(rows, aligned),
        "daily": compare_rates([r for r in rows if r["day"].is_integer()], daily_flow),
    }


def compare(engines):
    if "cpu" not in engines:
        raise ValueError("the refined comparison needs a CPU run")
    data = {}
    sources = {}
    for case in check.CASES:
        reference, _ = check.process(case, "flow")
        fine, _ = check.matched(case, "refined")
        values = {
            "flow_day_one_oil": reference[0]["FOPR"],
            "fine_flow_day_one_oil": fine[0]["FOPR"],
            "flow_resolution_effect": check.compare(reference, fine),
        }
        for engine in engines:
            meta, _ = check.read(case, "startup/" + engine)
            rows, stats = check.process(case, "startup/" + engine)
            check.require(
                meta["engine"] == engine
                and meta["command"] == run.command_for(engine, case)
                and sources.setdefault(engine, meta["source_sha256"])
                == meta["source_sha256"],
                "inconsistent backend, solver options or source",
            )
            verify_startup(meta, rows)
            stats.update(
                day_one_oil=rows[0]["FOPR"],
                vs_flow=compare_rates(rows, reference),
                # Cross-grid sensitivity only. Flow also changes rate across schedules.
                vs_fine_flow=check.compare(rows, fine),
            )
            values[engine] = stats
            if engine == "cpu":
                accepted = meta["with_output"]["darcy"]["accepted_steps"]
                ends = list(
                    map(float, (OUT / engine / (case + ".steps")).read_text().split())
                )
                check.require(
                    len(ends) == accepted
                    and sorted(set(ends)) == ends
                    and ends[0] == 1
                    and ends[-1] == 8
                    and set(range(1, 9)).issubset(ends),
                    "invalid CPU endpoints",
                )
                values["refined_cpu"] = refined(case, meta["binary_sha256"])
        data[case] = values
    return {"sources": sources, "cases": data}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect-refined", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--engines", nargs="+", choices=["cpu", "gpu"])
    args = parser.parse_args()
    if args.collect_refined:
        collect_refined()
    path = OUT / "comparison.json"
    engines = args.engines or (["cpu", "gpu"] if (OUT / "gpu").exists() else ["cpu"])
    result = compare(engines)
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(path.read_text()):
        raise ValueError("stale sector startup comparison")
    for case, values in result["cases"].items():
        for engine in engines:
            print(case, engine, "oil rate NRMSE", values[engine]["vs_flow"]["FOPR"])
