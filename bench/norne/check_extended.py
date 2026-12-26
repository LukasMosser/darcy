"""Check the seven-date archive offline. Pass --cells to re-read the raw exports."""

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "results/norne/extended"
sys.path.insert(0, str(ROOT))
from bench.norne.check_history import CELL_RMSE, check
from bench.norne.extended_compare import DAYS, compare, compare_reports
from bench.norne.fetch import MANIFEST

STEPS = list(map(float, Path(__file__).with_name("steps.txt").read_text().split()))
METRICS = (
    "process_s",
    "setup_s",
    "simulation_s",
    "assembly_s",
    "linear_s",
    "peak_rss_kib",
)


def check_stats(actual, expected, label):
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError(f"Different keys in {label}")
        for key, value in expected.items():
            check_stats(actual[key], value, f"{label}.{key}")
    elif isinstance(expected, list):
        for a, b in zip(actual, expected, strict=True):
            check_stats(a, b, label)
    elif not math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-14):
        raise ValueError(f"Different {label}: {actual} vs {expected}")


def validate(run, mode, flow):
    if (
        run["active"] != 44431
        or run["threshold_faces"] != 95
        or len(run["completions"]) != 27
        or [row["TIME"] for row in run["reports"]] != STEPS
        or run["rejected"]
        or run["assemblies"] != run["newton"] + len(STEPS)
        or run["gpu_assemblies"] != (run["assemblies"] if mode == "gpu" else 0)
    ):
        raise ValueError(f"Unexpected work for {mode}")
    if mode == "cpu":
        if run["levels"] or run["cycles"]:
            raise ValueError("Unexpected GPU counters")
    elif run["levels"] < 2 or run["cycles"] < run["linear"] or not run["linear"]:
        raise ValueError("Missing GPU pressure solves")
    check(run["max_cnv"], 1e-4, "local volume residual")
    check(run["max_balance"], 1e-7, "material balance")
    errors = compare_reports(run, flow)
    check(max(errors["max_inventory_error"]), 1e-6, "component balance")
    check(max(errors["max_wbhp_error_bar"].values()), 0.05, "well pressure")
    check(errors["max_fpr_error_bar"], 0.01, "field pressure")
    check(max(errors["peak_normalized_rate_rmse"].values()), 0.001, "rates")
    for key in ("FOPT", "FWPT", "FGPT", "FGIT"):
        check(errors["signed_final_errors"][key] / flow["reports"][-1][key], 0.001, key)
    return errors


def timings(trials, medians):
    if not trials:
        raise ValueError("Missing timing samples")
    for key in METRICS:
        samples = [r[key] for r in trials]
        if any(not math.isfinite(x) or x <= 0 for x in samples):
            raise ValueError(f"Invalid {key}")
        check_stats(medians[key], statistics.median(samples), key)


def diagnostics(flow, cells):
    adaptive, julia = (
        json.loads((ARCHIVE / f"{name}.json").read_text())
        for name in ("adaptive", "jutul")
    )
    if (
        any(r["manifest_sha256"] != MANIFEST for r in (adaptive, julia))
        or julia["status"] != "complete"
        or julia["comparable"] is not False
        or julia["final"] != julia["reports"][-1]
        or [r["TIME"] for r in julia["reports"]] != list(DAYS)
    ):
        raise ValueError("Unexpected diagnostic inputs or scope")
    for report, ref in zip(julia["reports"], flow["reports"], strict=True):
        check(
            (report["FGIT"] - ref["FGIT"]) / max(1, ref["FGIT"]),
            1e-6,
            "Julia injection",
        )
    errors = compare_reports(adaptive["validation"], flow)
    check_stats(adaptive["errors"], errors, "adaptive")
    check(max(errors["max_inventory_error"]), 1e-6, "adaptive balance")
    if cells:
        for day in DAYS:
            path = ROOT / ".data/norne-143/adaptive" / f"day-{day}.csv"
            check_stats(
                adaptive["cell_errors"][str(day)], compare(path, day), "adaptive"
            )
    print("Checked independent timesteps and JutulDarcy diagnostic")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", action="store_true")
    args = parser.parse_args()
    flow, h100, paired = (
        json.loads((ARCHIVE / f"{name}.json").read_text())
        for name in ("flow", "h100", "paired")
    )
    if (
        any(r["manifest_sha256"] != MANIFEST for r in (flow, h100, paired))
        or h100["source_sha256"] != paired["source_sha256"]
        or paired["package"] != flow["timing"]["package"]
        or [row["TIME"] for row in flow["substeps"]] != STEPS
        or paired["endpoints"] != STEPS
        or h100["endpoints"] != STEPS
    ):
        raise ValueError("Reference, input hashes, build or endpoints differ")
    diagnostics(flow, args.cells)
    audit = h100["verification"]
    validate(audit, "gpu", flow)
    for key in ("max_matrix_difference", "max_residual_difference"):
        check(audit[key], 1e-7, key)
    for mode in ("cpu", "linear", "gpu"):
        group = h100[mode]
        baseline = group["validation"]
        check_stats(group["errors"], validate(baseline, mode, flow), mode)
        timings(group["trials"], group["medians"])
        for trial in group["trials"]:
            # Reports were checked for equality before compacting the archive.
            validate({**baseline, **trial}, mode, flow)
        for day in DAYS:
            stats = group["cell_errors"][str(day)]
            for name, limit in CELL_RMSE.items():
                check(stats[name]["rmse"], limit, f"{mode}, day {day}, {name}")
            if args.cells:
                path = ROOT / ".data/norne-143" / mode / f"day-{day}.csv"
                check_stats(stats, compare(path, day), f"{mode}, day {day}")
        print(
            f"{mode}: seven dates, pressure RMSE at day 143 = {stats['pressure']['rmse']:.6g} bar"
        )
    for pair in [paired["warmup"], *paired["trials"]]:
        check_stats(paired["errors"], validate(pair["darcy"], "cpu", flow), "one core")
        for key in ("exit", "steps", "newton", "linear"):
            if pair["flow"][key] != flow["with_output"][key]:
                raise ValueError(f"Different Flow {key}")
    for name in ("darcy", "flow"):
        timings([r[name] for r in paired["trials"]], paired["medians"][name])
    print(
        f"Passed {audit['gpu_assemblies']} assembly checks and both timing comparisons"
    )


if __name__ == "__main__":
    main()
