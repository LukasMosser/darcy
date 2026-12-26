"""Validate five complete black-oil histories and compare Darcy CUDA against every baseline.

The sign is always Darcy GPU minus reference. Each report has equal weight.
Check both Darcy runs for convergence and conservation, and apply the
numerical regression bounds against both Flow configurations. Keep Jutul
differences as diagnostics, including the SPE1CASE1 model discrepancy.
The script runs offline, including when the .data directory is absent.
"""

import argparse
import csv
import json
import math
import sys
from decimal import Decimal
from itertools import accumulate
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from bench.compare import TOTALS, history, rms, same_day, unit

ROOT = Path(__file__).resolve().parents[2] / "results" / "blackoil"
CANDIDATE = "darcy-gpu"
REFERENCES = ("darcy-cpu", "flow-cpu", "flow-gpu", "jutul-cpu", "jutul-gpu")
# SHA-256 of the top-level input files pinned by bench/fetch.py. Check each
# simulator independently so an identical wrong deck cannot pass by agreement.
DECK_SHA256 = {
    "SPE1CASE1": "c2fbc2d9e29af0c9abcc5d27ec1fcdf9543fc23fb945d481639a0eddd950266f",
    "SPE1CASE2": "b6071774001ac05b37ef66a73fa33843fdc8e4bd517315d5bed6bae43f7b5e83",
    "SPE3CASE1": "f401847115d089d534fc40648545caf47605381f9e1e189467deebbf78602299",
    "SPE3CASE2": "7a0de34e078512cc8319c4823d32542083deb88a2fd9c051c6c6bff929638355",
    "SPE9": "fb0ff9c203b2ecdb87e75a23cb574e47eaf6576aee2a5c0730f05b13ec39f709",
}
RATES = {"FOPR", "FGPR", "FWPR", "FGIR", "FWIR"}
SATURATIONS = ("BGSAT_", "BOSAT_", "BWSAT_")
BLOCKS = ("BPR_", "BRS_", "BRV_") + SATURATIONS
PROBES = {
    "SPE1": (1, 300, 101, 201, 10, 110, 210, 100, 200),
    "SPE3": (304, 1, 81, 252, 73, 274),
    "SPE9": (1, 289, 8986),
}


def schedule(case):
    """Reconstruct the pinned TSTEP intervals to detect even shared omissions."""
    year = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    if case == "SPE9":
        steps = [10] * 90
    elif case.startswith("SPE1"):
        steps = year * 10
    else:
        first = [52] * 6 + [53] if case == "SPE3CASE1" else [Decimal("52.14285714")] * 7
        steps = first + year * 14
    return list(accumulate(steps))


def check_days(case, name, days, expected):
    if len(days) != len(expected):
        raise ValueError(f"{case} {name} has {len(days)} reports, expected {len(expected)}")
    for i, (day, target) in enumerate(zip(days, expected), 1):
        # Flow's summary TIME is float32, with second rounding on SPE3CASE2.
        if not same_day(case, day, target):
            raise ValueError(f"{case} {name} report {i} has day {day}, expected {target}")


def check_stats(case, name, meta, reports, *, cells=None):
    stats = meta.get("with_output")
    if isinstance(stats, dict):
        stats = stats.get("darcy", stats)
    if cells is None:
        cells = 9000 if case == "SPE9" else (324 if case.startswith("SPE3") else 300)
    if (
        not isinstance(stats, dict)
        or stats.get("report_steps") != reports
        or stats.get("active_cells") != cells
    ):
        raise ValueError(f"{case} {name} missing or inconsistent grid/report diagnostics")

    def finite(x):
        return type(x) in (float, int) and math.isfinite(x)

    for key, bound in (("max_cnv", 1e-4), ("max_balance", 1e-7)):
        x = stats.get(key)
        if not finite(x) or not 0 <= x <= bound:
            raise ValueError(f"{case} {name} {key}={x}, expected 0 to {bound}")
    errors = stats.get("inventory_error")
    if (
        not isinstance(errors, list)
        or len(errors) != 3
        or not all(finite(e) and abs(e) < 1e-5 for e in errors)
    ):
        raise ValueError(
            f"{case} {name} inventory_error={errors}, expected three errors below 1e-5"
        )


def load(root, case, name):
    path = root / name / f"{case}.csv"
    data = history(path)
    meta = json.loads(path.with_suffix(".json").read_text())
    if not isinstance(meta, dict) or meta.get("deck_sha256") != DECK_SHA256[case]:
        raise ValueError(f"{case} {name} missing or incorrect input hash")
    if meta.get("returncode", 0) != 0:
        raise ValueError(f"{case} {name} did not finish successfully")
    check_days(case, name, data["day"], schedule(case))
    required = RATES | {"FOPT"}
    if case == "SPE9":
        required.update(("BPR_1", "BGSAT_289", "BWSAT_8986", "WBHP_INJE1", "WBHP_PRODU2"))
    else:
        required.update(("WBHP_PROD", "WBHP_INJ"))
        if case.startswith("SPE1"):
            required.update(("BPR_1", "BPR_300", "BGSAT_1", "BGSAT_300"))
        else:
            required.update(("BOSAT_304", "BRS_304"))
    if name.startswith("darcy-"):
        check_stats(case, name, meta, len(data["day"]))
        required.update(("FPR", "FGPT", "FGIT", "FWPT", "FWIT"))
        required.update(f"{prefix}{i}" for i in PROBES[case[:4]] for prefix in BLOCKS)
        if case == "SPE9":
            required.update(f"WBHP_PRODU{i}" for i in range(2, 27))
    if missing := required - data.keys():
        raise ValueError(f"{case} {name} missing columns {sorted(missing)}")
    if name.startswith("darcy-"):
        for i in PROBES[case[:4]]:
            for day, *sats in zip(data["day"], *(data[f"{k}{i}"] for k in SATURATIONS)):
                if min(sats) < -1e-8 or max(sats) > 1.0 + 1e-8 or abs(sum(sats) - 1.0) > 1e-8:
                    raise ValueError(f"{case} {name} invalid saturations in block {i} on day {day}")
    skipped = meta.get("unsupported_keywords", [])
    if not isinstance(skipped, list) or not all(isinstance(k, str) for k in skipped):
        raise ValueError(f"{case} {name} malformed unsupported_keywords")
    notes = [f"{kw} ignored" for kw in skipped]
    if name.startswith("jutul-") and case == "SPE9":
        notes.append("interpolated TOPS")
    return data, ", ".join(notes)


def compare(case, name, candidate, reference, notes=""):
    """Aggregate all matched reports, including idle wells and zero reference series."""
    days = candidate["day"]
    check_days(case, name, reference["day"], days)
    for key in sorted(candidate.keys() & reference.keys()):
        if not key.startswith(("F", "WBHP_") + BLOCKS):
            continue
        a, b = candidate[key], reference[key]
        delta = [x - y for x, y in zip(a, b, strict=True)]
        peak = max(map(abs, b))
        worst = max(range(len(days)), key=lambda i: abs(delta[i]))
        error = rms(delta)
        ratio = error / peak if peak else None
        percent = 100 * (delta[-1] / abs(b[-1])) if key in TOTALS and b[-1] else None
        mean = math.fsum(delta) / len(days)
        if any(not math.isfinite(x) for x in (error, ratio, percent, mean) if x is not None):
            raise ValueError(f"Overflow for {case} {name} {key}")
        idle_count = idle_rmse = active_rmse = None
        rate = {"WBHP_INJ": "FGIR", "WBHP_PROD": "FGPR"}.get(key)
        if case.startswith("SPE3") and rate in reference:
            pairs = list(zip(reference[rate], delta))
            idle = [e for q, e in pairs if q == 0]
            idle_count = len(idle)
            idle_rmse = rms(idle)
            active_rmse = rms([e for q, e in pairs if q != 0])
        yield {
            "case": case,
            "candidate": CANDIDATE,
            "reference": name,
            "series": key,
            "unit": "STB/Mscf" if key.startswith("BRV_") else unit(key),
            "reports": len(days),
            "reference_peak": peak,
            "zero_peak": peak == 0,
            "rmse": error,
            "rmse_over_peak": ratio,
            "mean_delta": mean,
            "max_abs_error": abs(delta[worst]),
            "max_error_day": days[worst],
            "delta_at_max": delta[worst],
            "final_candidate": a[-1],
            "final_reference": b[-1],
            "final_delta": delta[-1],
            "final_total_error_pct": percent,
            "idle_reports": idle_count,
            "active_bhp_rmse": active_rmse,
            "idle_bhp_rmse": idle_rmse,
            "notes": notes,
        }


def check_flow(row):
    """Apply the regression limits in bench/check.py to both Flow backends."""
    key, value, label = row["series"], row["rmse"], "RMSE"
    if key in RATES:
        bound = max(1e-3, row["reference_peak"] * (0.015 if key == "FWIR" else 0.005))
    elif key.startswith(("BPR_", "WBHP_")) or key == "FPR":
        bound = 60.0
    elif key.startswith(SATURATIONS):
        bound = 0.02
    elif key in {"FOPT", "FGPT", "FGIT"}:
        value, label = abs(row["final_delta"]), "final absolute error"
        bound = max(1e-3, abs(row["final_reference"]) * 0.005)
    else:
        return
    if value > bound:
        raise ValueError(f"{row['case']} {row['reference']} {key} {label} {value} > {bound}")


def collect(root, allow_partial=False):
    groups, missing = {}, []
    for case in DECK_SHA256:
        data = {}
        for name in (CANDIDATE, *REFERENCES):
            absent = [
                ext for ext in ("csv", "json") if not (root / name / f"{case}.{ext}").is_file()
            ]
            if absent:
                missing.append(f"{name}/{case} ({', '.join(absent)})")
                continue
            data[name] = load(root, case, name)
        if CANDIDATE not in data:
            continue
        candidate, _ = data[CANDIDATE]
        for ref in REFERENCES:
            if ref not in data:
                continue
            reference, notes = data[ref]
            rows = list(compare(case, ref, candidate, reference, notes))
            if ref.startswith("flow-"):
                for row in rows:
                    check_flow(row)
            groups[case, ref] = (rows, candidate, reference)
    if missing and not allow_partial:
        raise ValueError("Missing histories or metadata " + ", ".join(missing))
    if not groups:
        raise ValueError("No complete case/reference pairs")
    return groups, missing


def write_results(groups, output, daily=None):
    if daily and output.resolve() == daily.resolve():
        raise ValueError("Choose different summary and daily paths")
    rows = [r for series, _, _ in groups.values() for r in series]
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if daily:
        with daily.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(
                (
                    "case",
                    "candidate",
                    "reference",
                    "day",
                    "reference_day",
                    "series",
                    "unit",
                    "candidate_value",
                    "reference_value",
                    "delta",
                )
            )
            for (case, ref), (series, a, b) in groups.items():
                for i, day in enumerate(a["day"]):
                    for row in series:
                        key = row["series"]
                        x, y = a[key][i], b[key][i]
                        writer.writerow(
                            (case, CANDIDATE, ref, day, b["day"][i], key, row["unit"], x, y, x - y)
                        )
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=ROOT, help="directory containing solver folders"
    )
    parser.add_argument("--output", type=Path, help="summary CSV, default <root>/accuracy.csv")
    parser.add_argument("--daily", type=Path, help="optional CSV with every signed report error")
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="skip absent CSV/JSON pairs, still require all dates in each comparison",
    )
    args = parser.parse_args()
    try:
        groups, missing = collect(args.root, args.allow_partial)
        output = args.output or args.root / "accuracy.csv"
        count = write_results(groups, output, args.daily)
    except (OSError, ValueError, ArithmeticError, csv.Error) as exc:
        parser.error(str(exc))
    if missing:
        print("Missing histories or metadata " + ", ".join(missing), file=sys.stderr)
    print(f"Validated {len(groups)} pairs and compared {count} series in {output}")


if __name__ == "__main__":
    main()
