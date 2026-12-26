"""Check the 252-day archive without network access. Use --cells for raw exports."""

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.norne.check_extended import check_stats, timings
from bench.norne.check_history import check
from bench.norne.extended_compare import compare_reports
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare

ARCHIVE = ROOT / "results/norne/events"
RAW = ROOT / ".data/norne-252"
DAYS = (
    8,
    25,
    41,
    56,
    87,
    115,
    143,
    144,
    146,
    168,
    176,
    201,
    202,
    207,
    220,
    229,
    230,
    237,
    252,
)
STEPS = list(map(float, (ARCHIVE / "steps.txt").read_text().split()))


def read(name):
    data = json.loads((ARCHIVE / f"{name}.json").read_text())
    if data["manifest_sha256"] != MANIFEST:
        raise ValueError(f"Wrong deck manifest in {name}")
    return data


def events(rows, *, darcy):
    if [row["TIME"] for row in rows] != list(DAYS):
        raise ValueError("Expected 19 consecutive reports")
    for row in rows:
        if not all(map(math.isfinite, row.values())):
            raise ValueError("Nonfinite report")
        day = row["TIME"]
        for well, start, end in (
            ("B-4H", 143, 168),
            ("D-4H", 201, 220),
            ("C-1H", 229, 252),
        ):
            if day <= start:
                continue
            shut = day <= end
            if darcy and row.get(f"SHUT_{well}", False) is not shut:
                raise ValueError(f"{well} status differs on day {day}")
            if shut:
                for phase in "OWG":
                    check(row[f"W{phase}PR_{well}"], 1e-7, f"{well} shut rate")
                for phase in "WG":
                    if (key := f"W{phase}IR_{well}") in row:
                        check(row[key], 1e-7, f"{well} shut injection")
                if darcy:
                    check(row[f"WBHP_{well}"], 0.0, f"{well} shut BHP")
            elif row[f"WOPR_{well}"] <= 0 or row[f"WBHP_{well}"] <= 0:
                raise ValueError(f"{well} failed to reopen")


def validate(run, mode, flow):
    matched = mode not in ("adaptive", "legacy")
    if (
        run["active"] != 44431
        or run["threshold_faces"] != 95
        or run["rejected"]
        or run["assemblies"] != run["newton"] + run["accepted"]
        or run["gpu_assemblies"] != (0 if mode == "cpu" else run["assemblies"])
        or run["gpu_updates"] != (0 if mode in ("cpu", "assembly") else run["newton"])
    ):
        raise ValueError(f"Unexpected work in {mode}")
    if mode == "cpu":
        if run["levels"] or run["cycles"]:
            raise ValueError("GPU cycles in CPU mode")
    elif run["levels"] < 2 or run["cycles"] < run["linear"] or run["linear"] <= 0:
        raise ValueError("Missing CPR-AMG cycles")
    times = [r["TIME"] for r in run["reports"]]
    if matched and times != STEPS:
        raise ValueError("Substeps differ from Flow")
    if not matched and any(t - p > 10 + 1e-10 for p, t in zip([0, *times], times)):
        raise ValueError("Controller exceeded deck maximum")
    reports = [r for r in run["reports"] if r["report"]]
    events(reports, darcy=True)
    for well in ("B-4H", "D-4H"):
        key = f"WOPR_{well}"
        peak = max(abs(row[key]) for row in flow["reports"])
        for row, ref in zip(reports, flow["reports"], strict=True):
            if ref[key] > 0:
                check(
                    (row[key] - ref[key]) / peak,
                    0.001 if matched else 0.02,
                    f"{well} reopened oil rate at day {row['TIME']}",
                )
    wells = flow["open_connections"]["252"]
    expected = {(name, tuple(c)) for name, cells in wells.items() for c in cells}
    actual = {(c["well"], tuple(c["ijk"])) for c in run["completions"]}
    if expected != actual or len(expected) != 37 or len(run["completions"]) != 37:
        raise ValueError("Final open completions differ from Flow")
    check(run["max_cnv"], 1e-4, "local residual")
    check(run["max_balance"], 1e-7, "global residual")
    errors = compare_reports(run, flow, DAYS)
    check(max(errors["max_inventory_error"]), 1e-6, "component imbalance")
    check(errors["max_fpr_error_bar"], 0.01 if matched else 0.10, "field pressure")
    check(
        max(errors["peak_normalized_rate_rmse"].values()),
        0.001 if matched else 0.01,
        "field rates",
    )
    check(
        max(errors["max_wbhp_error_bar"].values()),
        0.05 if matched else 1.0,
        "well pressure",
    )
    for key in ("FOPT", "FGPT", "FWPT", "FGIT"):
        check(
            errors["signed_final_errors"][key] / flow["reports"][-1][key],
            0.001 if matched else 0.015,
            key,
        )
    return errors


def check_cells(group, mode, raw):
    days = DAYS if mode == "gpu" else (252,)
    for day in days:
        stats = group["cell_errors"][str(day)]
        matched = mode not in ("adaptive", "legacy")
        check(stats["pressure"]["rmse"], 0.01 if matched else 0.25, "pressure RMSE")
        if matched:
            for key, limit in (
                ("sw", 1e-4),
                ("sg", 1e-4),
                ("rv_gas", 1e-7),
                ("rs_oil", 1.5),
            ):
                check(stats[key]["rmse"], limit, key)
        if raw:
            restart = (
                RAW.with_name("norne-252-flow")
                / f"day-{day}"
                / Path(DECK).with_suffix(".UNRST")
            )
            values = compare(
                RAW / mode / f"day-{day}.csv",
                restart,
                seqnum=DAYS.index(day) + 1,
                day=day,
            )
            check_stats(stats, values, f"day {day} {mode}")


def check_flow_gpu(cpu):
    gpu = read("flow_gpu")
    events(gpu["reports"], darcy=False)
    for sample in (gpu["with_output"], *gpu["trials"]):
        markers = " ".join(sample["gpu_log"])
        if any(
            k not in markers for k in ("GPU: NVIDIA H100", "DILU update", "DILU apply")
        ):
            raise ValueError("Missing Flow CUDA markers")
        if sample["steps"] != len(gpu["endpoints"]):
            raise ValueError("Inconsistent Flow GPU steps")
    for key, value in gpu["medians"].items():
        check_stats(value, statistics.median(r[key] for r in gpu["trials"]), key)
    for key, value in gpu["signed_final_errors"].items():
        check_stats(value, gpu["reports"][-1][key] - cpu["reports"][-1][key], key)
    return gpu["input_sha256"]


def check_julia(hashes):
    for name in ("jutul", "jutul_modal", "jutul_gpu", "jutul_gpu_flat"):
        j = read(name)
        if (
            j["comparable"]
            or j["deck_sha256"] != hashes[DECK]
            or j["schedule_sha256"] != hashes["INCLUDE/BC0407_HIST01122006.SCH"]
        ):
            raise ValueError("Unexpected Julia inputs or scope")
        complete = j["status"] == "complete"
        if name.startswith("jutul_gpu"):
            if j["secondary_scheme"] != ("flat" if name.endswith("_flat") else "fused"):
                raise ValueError("Unexpected Julia kernel configuration")
            if not complete:
                if j.get("medians") or j["returncode"] == 0:
                    raise ValueError("Invalid failed CUDA diagnostic")
                count = len(j.get("trials", []))
                print(f"{name}: {j['status']}, {count} completed warm calls")
                if not count:
                    continue
            if (
                j["proof"]["reservoir_execution"] != "SolveFullyOnDevice"
                or "CuArray" not in j["proof"]["linear_residual_type"]
                or j["active"] != 44431
                or j["days"][-1] != DAYS[-1]
                or j["mode"] != "ka_cuda"
            ):
                raise ValueError("Unexpected Julia device execution or grid")
        elif j["active"] != 44417 or j["status"] != "complete":
            raise ValueError("Unexpected CPU Julia results")
        if (complete and len(j["trials"]) != 3) or j["final"] != j["reports"][-1]:
            raise ValueError("Incomplete Julia benchmark")
        events(j["reports"], darcy=False)
        for trial in j["trials"]:
            if trial["accepted"] != len(j["days"]) or trial["simulation_s"] <= 0:
                raise ValueError("Unexpected Julia step count or simulation time")
            check_stats(
                trial["total_s"], trial["setup_s"] + trial["simulation_s"], name
            )
        for k, v in j.get("medians", {}).items():
            check_stats(v, statistics.median(t[k] for t in j["trials"]), name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", action="store_true")
    args = parser.parse_args()
    flow, paired, h100 = (read(name) for name in ("flow", "paired", "h100"))
    events(flow["reports"], darcy=False)
    if (
        paired["source_sha256"] != h100["source_sha256"]
        or paired["package"] != flow["with_output"]["package"]
        or [r["TIME"] for r in flow["substeps"]] != STEPS
        or paired["endpoints"] != STEPS
        or h100["endpoints"] != STEPS
    ):
        raise ValueError("Inputs differ")
    for pair in [paired["warmup"], *paired["trials"]]:
        check_stats(paired["errors"], validate(pair["darcy"], "cpu", flow), "paired")
        for k in ("steps", "newton", "linear", "exit"):
            if pair["flow"][k] != flow["with_output"][k]:
                raise ValueError(f"Different Flow {k}")
    for name in ("darcy", "flow"):
        timings([pair[name] for pair in paired["trials"]], paired["medians"][name])
    audit = h100["verification"]
    validate(audit, "gpu", flow)
    for key in (
        "max_matrix_difference",
        "max_residual_difference",
        "max_update_difference",
    ):
        check(audit[key], 1e-9 if "update" in key else 1e-7, key)
    for mode in ("cpu", "assembly", "gpu", "adaptive", "legacy"):
        group = h100[mode]
        timings(group["trials"], group["medians"])
        check_stats(
            group["medians"]["update_s"],
            statistics.median(t["update_s"] for t in group["trials"]),
            mode,
        )
        run = group["validation"]
        check_stats(group["errors"], validate(run, mode, flow), mode)
        for trial in group["trials"]:
            validate({**run, **trial}, mode, flow)
        check_cells(group, mode, args.cells)
        print(
            f"{mode}: {run['accepted']} steps, {run['gpu_updates']} CUDA updates, {group['medians']['process_s']:.3f} s"
        )
    if (
        h100["adaptive"]["validation"]["accepted"]
        >= h100["legacy"]["validation"]["accepted"]
    ):
        raise ValueError("No step count reduction")
    check_julia(check_flow_gpu(flow))
    print(
        f"Passed {audit['gpu_assemblies']} assembly and {audit['gpu_updates']} primary update checks"
    )


if __name__ == "__main__":
    main()
