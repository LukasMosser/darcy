"""Offline validation for the derived SPE10/SPE1 sectors, no downloaded inputs required."""

import argparse
import csv
import hashlib
import json
import math
from itertools import pairwise
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2] / "results/scale"
CASES = {
    "TARBERT": (
        64369,
        "bc2716f700cb13284b223aecb0cda92dfcc790a2c6170cc1922efad32a8b9874",
        (27064, 27234, 38822, 38999, 33451),
    ),
    "NESS": (
        64713,
        "6c557af8a6db40362897edbd3252925f1d5208ef841fc070b545b1c287185a17",
        (27070, 27716, 38762, 38634, 32673),
    ),
}
# Cross-engine screening limits specific to these short, newly derived cases.
# Express production errors as fractions and pressures in psia.
LIMITS = {
    "FOPT": 0.05,
    "FGPT": 0.05,
    "FGIT": 0.001,
    "FOPR": 0.05,
    "FGPR": 0.05,
    "FPR": 10.0,
    "WBHP": 20.0,
    "BPR": 20.0,
    "BGSAT": 0.10,
}


def require(test, message):
    if not test:
        raise ValueError(message)


def validate_rows(case, rows):
    blocks = CASES[case][2]
    require(
        all(math.isfinite(v) for row in rows for v in row.values()), "nonfinite series"
    )
    for row in rows:
        for key in ("FOPT", "FGPT", "FGIT", "FOPR", "FGPR", "FGIR", "FPR"):
            require(row[key] > 0, f"invalid {key}")
        for key in ("P1", "P2", "P3", "P4", "G1"):
            value = row[f"WBHP_{key}"]
            if key == "G1":
                require(0 < value <= 6000.01, "injector BHP limit")
            else:
                require(abs(value - 4025) < 0.01, "producer off BHP control")
        for block in blocks:
            require(row[f"BPR_{block}"] > 0, "nonpositive pressure")
            require(0 <= row[f"BGSAT_{block}"] <= 1, "invalid gas saturation")
            require(row[f"BRS_{block}"] > 0, "invalid dissolved gas ratio")
        require(abs(row["FGIT"] - 100 * row["day"]) < 0.01, "gas target not met")
    require(rows[-1][f"BGSAT_{blocks[-1]}"] > 0, "no free gas at injector")


def validate(case, engine, meta, rows):
    cells, digest, _ = CASES[case]
    require(meta["deck_sha256"] == digest, "wrong input identity")
    require([r["day"] for r in rows] == list(range(1, 9)), "missing daily reports")
    validate_rows(case, rows)
    require(meta["runs"], "no timing trials")
    for run in [meta["with_output"], *meta["runs"]]:
        require(
            all(
                math.isfinite(run[k]) and run[k] > 0 for k in ("wall_s", "peak_rss_kib")
            ),
            "invalid resources",
        )
        if engine == "flow":
            require(run["threads"] == 1 and run["steps"] >= 8, "wrong Flow run")
        else:
            stats = run["darcy"]
            require(stats["active_cells"] == cells, "incorrect active cells")
            require(
                stats["report_steps"] == 8 and stats["accepted_steps"] >= 8,
                "incorrect horizon",
            )
            require(
                0 <= stats["max_cnv"] <= 1e-4 and 0 <= stats["max_balance"] <= 1e-7,
                "solver tolerance",
            )
            require(
                len(stats["inventory_error"]) == 3
                and all(abs(err) < 1e-6 for err in stats["inventory_error"]),
                "inventory error",
            )
            if engine == "gpu":
                cpr = stats["gpu_cpr"]
                require(
                    cpr["method"] == "aggregation" and cpr["cycles"] > 0,
                    "GPU AMG not used",
                )


def nrmse(values, reference):
    peak = max(map(abs, reference))
    errors = (a - b for a, b in zip(values, reference, strict=True))
    return math.sqrt(math.fsum(e * e for e in errors) / len(values)) / peak


def averages(rows, total):
    reports = [(r["day"], r[total]) for r in rows]
    return [
        (b - a) / (end - start) for (start, a), (end, b) in pairwise([(0, 0), *reports])
    ]


def compare(rows, ref):
    errors = {}
    pairs = list(zip(rows, ref, strict=True))
    require(
        all(a["day"] == b.get("requested_day", b["day"]) for a, b in pairs),
        "misaligned dates",
    )
    for key in ("FOPT", "FGPT", "FGIT"):
        errors[key] = rows[-1][key] / ref[-1][key] - 1
    for key, total in (("FOPR", "FOPT"), ("FGPR", "FGPT")):
        errors[key] = nrmse([a[key] for a in rows], [b[key] for b in ref])
        errors[key + "_worst_day"] = max(
            pairs, key=lambda pair: abs(pair[0][key] - pair[1][key])
        )[0]["day"]
        errors[key + "_daily_average"] = nrmse(
            averages(rows, total), averages(ref, total)
        )
    for key in ("FPR", "BPR", "WBHP", "BGSAT", "BRS", "FWPT"):
        values = [
            (abs(a[k] - b[k]), k, b["day"])
            for a, b in pairs
            for k in b
            if k.split("_")[0] == key
        ]
        err, name, day = max(values)
        errors[key] = err
        errors[key + "_location"] = [name, day]
    errors["outside_limits"] = sorted(
        k for k, limit in LIMITS.items() if abs(errors[k]) > limit
    )
    return errors


def read(case, engine):
    base = ROOT / engine / case
    meta = json.loads(base.with_suffix(".json").read_text())
    path = base.with_suffix(".csv")
    if engine != "flow":
        require(
            hashlib.sha256(path.read_bytes()).hexdigest() == meta["csv_sha256"],
            "changed export",
        )
    with path.open(newline="") as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    return meta, rows


def process(case, engine):
    meta, rows = read(case, engine)
    validate(case, engine, meta, rows)
    result = {
        "csv_sha256": hashlib.sha256(
            (ROOT / engine / (case + ".csv")).read_bytes()
        ).hexdigest(),
        "median_process_s": median(r["wall_s"] for r in meta["runs"]),
        "median_peak_rss_kib": median(r["peak_rss_kib"] for r in meta["runs"]),
        "FOPT": rows[-1]["FOPT"],
        "FGPT": rows[-1]["FGPT"],
        "FPR": rows[-1]["FPR"],
    }
    return rows, result


def matched(case, variant):
    """Measure against Flow reporting on every CPU endpoint or half-step."""
    meta, rows = read(case, variant)
    require(meta["parent_deck_sha256"] == CASES[case][1], "wrong parent input")
    cpu, _ = read(case, "cpu")
    ends = list(map(float, (ROOT / "cpu" / (case + ".steps")).read_text().split()))
    require(
        len(ends) == cpu["with_output"]["darcy"]["accepted_steps"]
        and set(range(1, 9)).issubset(ends)
        and ends[-1] == 8,
        "incomplete endpoint trace",
    )
    div = 2 if variant == "refined" else 1
    durations = [(b - a) / div for a, b in pairwise([0, *ends]) for _ in range(div)]
    require(
        len(durations) == len(meta["durations"]) == len(rows)
        and all(
            d > 0 and abs(d - s) < 1e-12
            for d, s in zip(durations, meta["durations"], strict=True)
        ),
        "incorrect matched step sizes",
    )
    # Flow rounds each calendar interval to seconds and stores single-precision TIME.
    intervals = [b - a for a, b in pairwise([0, *(r["day"] for r in rows)])]
    require(
        all(
            abs(t - d) * 86400 <= 1.1 for t, d in zip(intervals, durations, strict=True)
        ),
        "misaligned Flow report",
    )
    summary_days = meta["summary_days"]
    require(
        len(summary_days) == meta["with_output"]["steps"]
        and all(a < b for a, b in pairwise([0, *summary_days]))
        and all(any(abs(t - r["day"]) < 1e-7 for t in summary_days) for r in rows),
        "incomplete Flow summary",
    )
    validate_rows(case, rows)
    daily = [
        dict(r, requested_day=day)
        for day, r in zip(ends, rows[div - 1 :: div], strict=True)
        if day.is_integer()
    ]
    return daily, {
        "requested_steps": len(durations),
        "summary_steps": len(summary_days),
        "solver_steps": meta["with_output"]["steps"],
        "max_daily_time_offset_s": max(
            abs(r["requested_day"] - r["day"]) for r in daily
        )
        * 86400,
    }


def run(engines, references=()):
    summary = {}
    for case in CASES:
        outputs = {engine: process(case, engine) for engine in engines}
        summary[case] = {engine: data for engine, (_, data) in outputs.items()}
        for variant in references:
            outputs[variant] = matched(case, variant)
            summary[case][variant] = outputs[variant][1]
        for engine in ("cpu", "gpu"):
            if engine in outputs:
                for other in ("flow", *references):
                    if other in outputs:
                        summary[case][engine]["vs_" + other] = compare(
                            outputs[engine][0], outputs[other][0]
                        )
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--engines",
        nargs="+",
        choices=("cpu", "flow", "gpu"),
        default=["cpu", "flow", "gpu"],
    )
    parser.add_argument(
        "--references",
        nargs="*",
        choices=("matched", "refined"),
        default=["matched", "refined"],
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = run(args.engines, args.references)
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    print(text, end="")
    path = ROOT / "comparison.json"
    if args.write:
        path.write_text(text)
    elif args.check:
        require(result == json.loads(path.read_text()), "stale comparison")
