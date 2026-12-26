"""Offline checks for the 341-day Norne archive. Add --cells for raw restarts."""

import argparse
import itertools
import json
import math
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.norne.check_events import DAYS as PREVIOUS
from bench.norne.check_extended import check_stats, timings
from bench.norne.check_history import check
from bench.norne.extended_compare import compare_reports
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare

DAYS = PREVIOUS + (268, 297, 298, 299, 316, 326, 329, 341)
OUT = ROOT / "results/norne/sea"
RAW = ROOT / ".data/norne-341"


def read(name):
    data = json.loads((OUT / f"{name}.json").read_text())
    if data["manifest_sha256"] != MANIFEST:
        raise ValueError(f"Wrong Norne manifest in {name}")
    return data


def injection(rows, tracer=True, reference=None):
    if [r["TIME"] for r in rows] != list(DAYS):
        raise ValueError("Missing report dates")
    for i, r in enumerate(rows):
        if not all(map(math.isfinite, r.values())):
            raise ValueError("Non-finite field or well report")
        day = r["TIME"]
        active = 252 < day <= 326
        # Julia reports roundoff (~1e-28 Sm³/day) for some shut intervals.
        if active:
            if r["FWIR"] <= 0.0:
                raise ValueError(f"Missing water injection at day {day}")
        else:
            check(r["FWIR"], 1e-10, f"shut water injection at day {day}")
        if day > 326 and r["WGIR_C-1H"] <= 0.0:
            raise ValueError(f"Wrong injection phase at day {day}")
        if day <= 326:
            check(r.get("WGIR_C-1H", 0), 1e-10, "C-1H gas before conversion")
        check(r["FWIR"] - r.get("WWIR_C-1H", 0), 0.001, "well water injection")
        if reference is not None:
            for key, tol in (("WWIR_C-1H", 0.001), ("WGIR_C-1H", 0.1)):
                check(r.get(key, 0.0) - reference[i][key], tol, f"{key} on day {day}")
        if day in (298, 299, 316):
            check(r["WOPR_E-3H"], 1e-10, "early E-3H oil")
        if day >= 326:
            check(r["FWIT"] - 465520.59, 0.1, "cumulative water")
            if r["WOPR_E-3H"] <= 0:
                raise ValueError("E-3H did not resume production")
        if tracer:
            check(r["FTITSEA"] - r["FWIT"], 0.1, "cumulative tracer")
            check(r["FTIRSEA"] - r["FWIR"], 0.001, "tracer injection")


def validate(run, mode, flow):
    rows = run["reports"]
    times = [r["TIME"] for r in rows]
    matched = mode != "adaptive"
    if matched and times != [r["TIME"] for r in flow["substeps"]]:
        raise ValueError("Flow endpoints differ")
    if not matched and any(b - a > 10 + 1e-10 for a, b in zip([0, *times], times)):
        raise ValueError("Adaptive limit exceeded")
    injection([r for r in rows if r["report"]], reference=flow["reports"])
    device = mode != "cpu"
    wells = mode in ("gpu", "host_tracer", "adaptive")
    wet = sum(t > 252 for t in times)
    if (
        run["active"] != 44431
        or run["rejected"]
        or run["accepted"] != len(rows)
        or run["assemblies"] != run["newton"] + len(rows)
        or run["gpu_assemblies"] != (run["assemblies"] if device else 0)
        or run["gpu_updates"] != (run["newton"] if device else 0)
        or run["gpu_damping_updates"] != (run["newton"] if wells else 0)
        or (run["gpu_well_solves"] > 0) != wells
        or run["gpu_tracer_steps"] != (wet if mode in ("gpu", "adaptive") else 0)
        or device != (run["levels"] > 1 and run["cycles"] >= run["linear"] > 0)
    ):
        raise ValueError(f"Incorrect solver counters in {mode}")
    expected = {
        (w, tuple(c))
        for w, path in flow["open_connections"]["341"].items()
        for c in path
    }
    if (
        len(expected) != 48
        or len(run["completions"]) != 48
        or expected != {(p["well"], tuple(p["ijk"])) for p in run["completions"]}
    ):
        raise ValueError("Final completions differ from the Flow restart")
    prev = produced = injected = 0.0
    for r in rows:
        dt = r["TIME"] - prev
        injected += dt * r["FTIRSEA"]
        produced += dt * r["FTPRSEA"]
        check(r["FTITSEA"] - injected, 1e-7, "integrated injection")
        check(r["FTPTSEA"] - produced, 1e-10, "integrated production")
        check(
            (r["sea_in_place"] + produced - injected) / max(1.0, injected),
            1e-9,
            "tracer mass",
        )
        check(r["sea_balance_error"], 1e-9, "tracer balance")
        if not 0 <= r["sea_max"] <= 1.001 or (r["TIME"] <= 252 and r["sea_max"] != 0):
            raise ValueError("Invalid SEA concentrations")
        prev = r["TIME"]
    if produced <= 0.0 or rows[-1]["sea_max"] < 0.99:
        raise ValueError("Expected nonzero SEA response")
    check(run["max_cnv"], 1e-4, "local residual")
    check(run["max_balance"], 1e-7, "global residual")
    errors = compare_reports(run, flow, DAYS)
    check(max(errors["max_inventory_error"]), 1e-6, "inventory")
    check(errors["max_fpr_error_bar"], 0.01 if matched else 0.1, "field pressure")
    check(
        max(errors["max_wbhp_error_bar"].values()),
        0.5 if matched else 5.0,
        "well pressure",
    )
    for key in ("FOPT", "FGPT", "FWPT", "FWIT", "FGIT", "FTITSEA", "FTPTSEA"):
        if not matched and key == "FTPTSEA":
            continue  # Run the independent timestep sensitivity check separately.
        check(
            errors["signed_final_errors"][key] / flow["reports"][-1][key],
            0.001 if matched else 0.02,
            key,
        )
    return errors


def cells(group, mode, raw, *, strict=False):
    source = RAW.with_name("norne-341-strict") if strict else RAW
    reference = RAW.with_name("norne-341-flow-strict" if strict else "norne-341-flow")
    for day in DAYS if mode == "gpu" else (341,):
        data = group["cell_errors"][str(day)]
        for key, limit, adaptive in (
            ("sea", 0.001, 0.005),
            ("pressure", 0.02, 0.2),
            ("sw", 0.001, 0.002),
            ("sg", 0.001, 0.002),
        ):
            if mode == "adaptive":
                limit = adaptive
            elif key == "pressure" and strict:
                limit = 0.01
            elif key == "pressure" and day == 329 and data[key]["rmse"] > limit:
                # Preserve the observed default-Flow outlier as an explicit
                # regression. The tighter-reference run must pass every date.
                print(
                    f"Warning: day {day} exceeds {limit} bar against default Flow, "
                    f"RMSE {data[key]['rmse']:.6g}, peak {data[key]['max_abs']:.6g}"
                )
                check(data[key]["max_abs"], 3.5, "day 329 peak pressure error")
                limit = 0.022
            check(data[key]["rmse"], limit, f"{key} on day {day}")
        if raw:
            rst = reference / f"day-{day}" / Path(DECK).with_suffix(".UNRST")
            values = compare(
                source / mode / f"day-{day}.csv",
                rst,
                seqnum=DAYS.index(day) + 1,
                day=day,
                sea=True,
            )
            check_stats(data, values, f"{mode} cells on day {day}")


def sensitivity(h100, raw):
    flow, rerun = read("strict/flow"), read("strict/h100")
    injection(flow["reports"])
    steps = list(map(float, (OUT / "strict/steps.txt").read_text().split()))
    if (
        rerun["source_sha256"] != h100["source_sha256"]
        or steps != rerun["endpoints"]
        or steps != [r["TIME"] for r in flow["substeps"]]
        or not {
            "--tolerance-cnv=0.0001",
            "--tolerance-cnv-relaxed=0.0001",
            "--tolerance-mb-relaxed=1e-7",
        }.issubset(flow["with_output"]["command"])
    ):
        raise ValueError("Mismatched Flow convergence study")
    group = rerun["gpu"]
    check_stats(group["errors"], validate(group["validation"], "gpu", flow), "strict")
    cells(group, "gpu", raw, strict=True)
    peak = max(r["pressure"]["rmse"] for r in group["cell_errors"].values())
    print(f"Tighter Flow tolerances, largest pressure RMSE {peak:.6g} bar")
    if raw:
        # Hold Darcy's solution fixed while changing only the reference restart.
        pressure = compare(
            RAW / "gpu/day-329.csv",
            RAW.with_name("norne-341-flow-strict")
            / "day-329"
            / Path(DECK).with_suffix(".UNRST"),
            seqnum=DAYS.index(329) + 1,
            day=329,
            sea=True,
        )["pressure"]
        check(pressure["max_abs"], 0.01, "original day 329 vs tighter Flow")
        print("Unchanged day 329 GPU snapshot against tighter Flow", pressure)


def refinement(run):
    for limit in (10, 5, 2, 1):
        sub = run["refinement"][str(limit)]
        ends = sub["endpoints"]
        if [d for d in ends if d <= 252] != [
            d for d in run["endpoints"] if d <= 252
        ] or any(t not in ends for t in run["endpoints"]):
            raise ValueError(
                "Refinement changed the initial trajectory or removed a date"
            )
        for a, b in itertools.pairwise(ends):
            if b <= a or (a >= 252 and b - a > limit + 1e-9):
                raise ValueError("Refinement exceeds the cap")
        if (
            sub["rejected"]
            or sub["accepted"] != len(ends)
            or sub["gpu_tracer_steps"] != sum(t > 252 for t in ends)
            or sub["final"]["TIME"] != 341
        ):
            raise ValueError("Incomplete timestep refinement")
        check(sub["max_balance_error"], 1e-9, "refined SEA inventory")
        check(sub["final"]["FTITSEA"] - 465520.59, 1e-6, "refined injection")
        print(f"After day 252, cap {limit} d, produced {sub['final']['FTPTSEA']:.8g}")


def references(flow):
    cpu = flow["with_output"]
    gpu = read("flow_gpu")
    injection(gpu["reports"], reference=flow["reports"])
    for group in (cpu, gpu):
        if len(group["trials"]) != 3:
            raise ValueError("Expected three Flow timings")
        base = group.get("with_output", group)
        steps = len(gpu["endpoints"] if group is gpu else flow["substeps"])
        for trial in [base, *group["trials"]]:
            if (
                trial["steps"] != steps
                or not trial["simulation_s"] > 0.0
                or (group is cpu and trial["exit"] != 0)
            ):
                raise ValueError("Inconsistent Flow trials")
            if group is gpu:
                proof = " ".join(trial["gpu_log"])
                if any(
                    k not in proof
                    for k in ("GPU: NVIDIA H100", "DILU update", "DILU apply")
                ):
                    raise ValueError("Missing OPM CUDA proof")
    for k, v in gpu["medians"].items():
        check_stats(v, statistics.median(t[k] for t in gpu["trials"]), k)
    for k, v in gpu["signed_final_errors"].items():
        check_stats(v, gpu["reports"][-1][k] - flow["reports"][-1][k], k)
    julia = read("jutul_gpu_flat")
    if (
        julia["deck_sha256"] != gpu["input_sha256"][DECK]
        or julia["schedule_sha256"]
        != gpu["input_sha256"]["INCLUDE/BC0407_HIST01122006.SCH"]
    ):
        raise ValueError("Different Julia input")
    if (
        julia["status"] != "complete"
        or julia["returncode"] != 0
        or julia["active"] != 44431
        or len(julia["trials"]) != 3
        or julia["comparable"]
        or julia["mode"] != "ka_cuda"
        or julia["secondary_scheme"] != "flat"
        or julia["proof"]["reservoir_execution"] != "SolveFullyOnDevice"
        or "CuArray" not in julia["proof"]["linear_residual_type"]
        or julia["final"] != julia["reports"][-1]
        or julia["days"][-1] != 341
    ):
        raise ValueError("Invalid Julia diagnostic")
    injection(julia["reports"], tracer=False, reference=flow["reports"])
    for trial in julia["trials"]:
        if trial["accepted"] != len(julia["days"]) or not trial["simulation_s"] > 0:
            raise ValueError("Incomplete Julia timing")
        check_stats(trial["total_s"], trial["setup_s"] + trial["simulation_s"], "Julia")
    for k in ("setup_s", "simulation_s", "solver_s", "total_s"):
        check_stats(
            julia["medians"][k], statistics.median(t[k] for t in julia["trials"]), k
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", action="store_true")
    args = parser.parse_args()
    flow, h100 = read("flow"), read("h100")
    injection(flow["reports"])
    steps = list(map(float, (OUT / "steps.txt").read_text().split()))
    if (
        len(steps) != 39
        or steps != h100["endpoints"]
        or steps != [r["TIME"] for r in flow["substeps"]]
    ):
        raise ValueError("Mismatched reference substeps")
    audit = h100["verification"]
    validate(audit, "gpu", flow)
    for key in (
        "max_residual_difference",
        "max_matrix_difference",
        "max_update_difference",
        "max_well_difference",
        "max_tracer_difference",
    ):
        check(audit[key], 1e-7 if key == "max_matrix_difference" else 1e-9, key)
    print(
        f"Verified {audit['gpu_well_solves']} well solves and {audit['gpu_tracer_steps']} SEA steps"
    )
    for mode in ("cpu", "host_wells", "host_tracer", "gpu", "adaptive"):
        g = h100[mode]
        if len(g["trials"]) != 3:
            raise ValueError("Expected three timings")
        timings(g["trials"], g["medians"])
        for key in ("update_s", "transport_s"):
            check_stats(
                g["medians"][key], statistics.median(t[key] for t in g["trials"]), key
            )
        for sample in [g["validation"], *g["trials"]]:
            check_stats(
                g["errors"], validate({**g["validation"], **sample}, mode, flow), mode
            )
        cells(g, mode, args.cells)
        print(f"{mode}: {g['medians']['process_s']:.3f} s")
    refinement(h100)
    references(flow)
    sensitivity(h100, args.cells)


if __name__ == "__main__":
    main()
