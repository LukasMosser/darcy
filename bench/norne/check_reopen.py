"""Check the 360-day Norne archive offline. Add --cells for raw restarts."""

import argparse
import hashlib
import itertools
import json
import math
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.flow.run import arrays
from bench.norne.check_extended import check_stats, timings
from bench.norne.check_history import check
from bench.norne.check_sea import DAYS as PREVIOUS
from bench.norne.check_sea import injection
from bench.norne.extended_compare import compare_reports
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare
from bench.norne.reopen_connections import shutdown_c1h

OUT = ROOT / "results/norne/reopen"
RAW = ROOT / ".data/norne-360"
FLOW = RAW.with_name("norne-360-flow")
DAYS = PREVIOUS + (345, 360)
PRODUCERS = ("B-2H", "B-4H", "D-1H", "D-2H", "D-4H", "E-3H")
TARGETS = {"C-1H": 543718.785, "C-4H": 1991812.448}


def read(name):
    data = json.loads((OUT / f"{name}.json").read_text())
    if data["manifest_sha256"] != MANIFEST:
        raise ValueError(f"Wrong deck manifest in {name}")
    return data


def controls(rows, flow, *, darcy=False, julia=False):
    if [r["TIME"] for r in rows] != list(DAYS):
        raise ValueError("Missing report dates")
    injection(rows[:-2], tracer=not julia, reference=flow["reports"][:-2])
    before, stop, after = rows[-3:]
    for row in (stop, after):
        if not all(map(math.isfinite, row.values())):
            raise ValueError("Nonfinite report")
        check(row["FWIR"], 1e-8, "water injection")
        check(row["FWIT"] - 465520.59, 0.1, "cumulative water")
    for key in ("FOPR", "FGPR", "FWPR", "FGIR", "WGIR_C-4H", "WGIR_C-1H"):
        check(stop[key], 1e-7, f"shutdown {key}")
    for key in ("FOPT", "FWPT", "FGPT", "FGIT"):
        check(stop[key] - before[key], 1e-6, f"shutdown {key}")
    for well in PRODUCERS:
        for phase in "OWG":
            check(stop[f"W{phase}PR_{well}"], 1e-7, f"shutdown {well}")
        if after[f"WOPR_{well}"] <= 0:
            raise ValueError(f"{well} did not restart")
    if julia:
        # The Julia summary keeps the last flowing C-4H pressure on
        # this date. Its zero surface flux is still checked above.
        check(stop["WBHP_C-4H"] - before["WBHP_C-4H"], 1e-8, "held C-4H pressure")
    else:
        check(stop["WBHP_C-4H"], 0, "disconnected C-4H pressure")
    if any(stop[f"WBHP_{w}"] <= 0 for w in (*PRODUCERS, "C-1H")):
        raise ValueError("Missing crossflow well pressure")
    if darcy and (not stop.get("SHUT_C-4H") or after.get("SHUT_C-4H")):
        raise ValueError("C-4H status")
    if darcy:
        check(
            after["FGIT"] - stop["FGIT"] - 15 * sum(TARGETS.values()),
            1e-4,
            "reopened cumulative gas",
        )
    for w, target in TARGETS.items():
        check(after[f"WGIR_{w}"] - target, 0.1, f"reopened {w}")
    check(after["FGIR"] - sum(TARGETS.values()), 0.1, "reopened field")


def transport(rows):
    previous = injected = produced = 0.0
    for r in rows:
        day = r["TIME"]
        dt = day - previous
        injected += dt * r["FTIRSEA"]
        produced += dt * r["FTPRSEA"]
        check(r["FTIRSEA"] - r["FWIR"], 1e-7, "net SEA injection")
        check(r["FTITSEA"] - injected, 1e-7, "integrated SEA injection")
        check(r["FTPTSEA"] - produced, 1e-10, "integrated SEA production")
        check(
            (r["sea_in_place"] + produced - injected) / max(1, injected),
            1e-9,
            "SEA mass",
        )
        check(r["sea_balance_error"], 1e-9, "SEA balance")
        if not 0 <= r["sea_max"] <= 1.001 or (day <= 252 and r["sea_max"]):
            raise ValueError("Invalid SEA concentration")
        if 341 < day <= 345:
            for key in ("FTPRSEA", "FTIRSEA", "FGIR", "FWIR", "FOPR", "FWPR", "FGPR"):
                check(r[key], 1e-9, f"shutdown {key}")
        if day > 345:
            for w, target in TARGETS.items():
                check(r[f"WGIR_{w}"] - target, 1e-5, f"reopened {w}")
        previous = day
    if produced <= 0 or rows[-1]["sea_max"] < 0.99:
        raise ValueError("Incomplete SEA response")


def validate(run, mode, flow):
    rows = run["reports"]
    matched = mode in ("gpu", "cpu")
    if matched and [r["TIME"] for r in rows] != [r["TIME"] for r in flow["substeps"]]:
        raise ValueError("Substeps differ from Flow")
    if not matched:
        for a, b in itertools.pairwise([0, *(r["TIME"] for r in rows)]):
            cap = 0.5 if a >= 252 and mode == "adaptive" else 10
            if b - a > cap + 1e-9:
                raise ValueError(f"{mode} exceeded the timestep cap")
    controls([r for r in rows if r["report"]], flow, darcy=True)
    transport(rows)
    gpu = mode != "cpu"
    if (
        run["active"] != 44431
        or run["threshold_faces"] != 95
        or run["rejected"]
        or run["accepted"] != len(rows)
        or run["assemblies"] != run["newton"] + len(rows)
        or run["gpu_assemblies"] != (run["assemblies"] if gpu else 0)
        or run["gpu_updates"] != (run["newton"] if gpu else 0)
        or run["gpu_damping_updates"] != run["gpu_updates"]
        or (run["gpu_well_solves"] > 0) != gpu
        or run["gpu_tracer_steps"] != (sum(r["TIME"] > 252 for r in rows) if gpu else 0)
        or (gpu and not (run["levels"] > 1 and run["cycles"] >= run["linear"] > 0))
        or (not gpu and (run["levels"] or run["cycles"]))
    ):
        raise ValueError(f"Invalid solver counters in {mode}")
    expected = {
        (w, tuple(c))
        for w, path in flow["open_connections"]["360"].items()
        for c in path
    }
    actual = {(p["well"], tuple(p["ijk"])) for p in run["completions"]}
    if len(actual) != 48 or len(run["completions"]) != 48 or actual != expected:
        raise ValueError("Wrong final completions")
    check(run["max_cnv"], 1e-4, "local residual")
    check(run["max_balance"], 1e-7, "global residual")
    errors = compare_reports(run, flow, DAYS)
    adaptive = mode == "adaptive"
    check(max(errors["max_inventory_error"]), 1e-6, "inventory")
    check(errors["max_fpr_error_bar"], 0.01 if matched else 0.1, "field pressure")
    check(
        max(errors["max_wbhp_error_bar"].values()),
        0.5 if matched else (12 if adaptive else 5),
        "well pressure",
    )
    check(
        max(errors["peak_normalized_rate_rmse"].values()),
        0.001 if matched else 0.01,
        "rates",
    )
    for key in ("FOPT", "FGPT", "FWPT", "FWIT", "FGIT", "FTITSEA", "FTPTSEA"):
        if not matched and key == "FTPTSEA":
            continue  # Compare independent steps to the half-day Flow run below.
        if matched or key in ("FWIT", "FGIT", "FTITSEA"):
            limit = 0.001
        else:
            limit = 0.03 if adaptive and key == "FWPT" else 0.01
        check(errors["signed_final_errors"][key] / flow["reports"][-1][key], limit, key)
    return errors


def restart(day):
    return FLOW / f"day-{day}" / Path(DECK).with_suffix(".UNRST")


def cells(group, mode, raw):
    for day in DAYS if mode == "gpu" else (360,):
        stats = group["cell_errors"][str(day)]
        for key, limit, independent in (
            ("pressure", 0.02, 0.2),
            ("sw", 0.001, 0.002),
            ("sg", 0.001, 0.002),
            ("sea", 0.001, 0.005),
            ("rs_oil", 1.5, 1.5),
            ("rv_gas", 3e-6, 3e-6),
        ):
            if mode == "adaptive" and key == "pressure":
                # Finer time discretization changes the pressure field
                # relative to the 42-step default Flow reference.
                limit = 0.4
            elif mode in ("newton", "adaptive"):
                limit = independent
            elif day == 329 and key == "pressure":
                # The documented default-Flow outlier also appears in the day-341 run.
                check(stats[key]["max_abs"], 3.5, "day 329 peak pressure")
                limit = 0.022
            check(stats[key]["rmse"], limit, f"{mode} {key} on day {day}")
        if raw:
            values = compare(
                RAW / mode / f"day-{day}.csv",
                restart(day),
                seqnum=DAYS.index(day) + 1,
                day=day,
                sea=True,
            )
            check_stats(stats, values, f"{mode} cells on day {day}")


def crossflow(flow, raw):
    data = flow["shutdown_c1h"]
    stop, final = flow["reports"][-2:]
    paths = flow["open_connections"]
    if [paths[str(day)]["C-4H"] for day in (341, 345, 360)] != [
        [[11, 35, 1], [11, 35, 2]],
        [],
        [[11, 35, 19], [12, 35, 20]],
    ]:
        raise ValueError("Unexpected C-4H workover")
    rows = data["connections"]
    if [r["ijk"] for r in rows] != paths["345"]["C-1H"]:
        raise ValueError("C-1H connections differ")
    rates = [r["water_sm3_d"] for r in rows]
    returned = -math.fsum(q for q in rates if q < 0)
    check_stats(data["net_water_sm3_d"], math.fsum(rates), "net C-1H flow")
    check_stats(data["returning_water_sm3_d"], returned, "gross C-1H return")
    check(data["net_water_sm3_d"], 1e-5, "C-1H water rate")
    if returned <= 0:
        raise ValueError("Missing C-1H crossflow")
    for key in ("FTIRSEA", "WTIRSEA_C-1H"):
        check(stop[key] - returned, 1e-5, f"gross return {key}")
    check(final["FTITSEA"] - final["FWIT"] - 4 * returned, 0.1, "gross SEA total")
    if raw:
        grid = FLOW / Path(DECK).with_suffix(".EGRID")
        if hashlib.sha256(grid.read_bytes()).hexdigest() != flow["grid_sha256"]:
            raise ValueError("Flow grid hash mismatch")
        for day in DAYS:
            if (
                hashlib.sha256(restart(day).read_bytes()).hexdigest()
                != flow["restart_sha256_by_day"][str(day)]
            ):
                raise ValueError(f"Flow restart hash mismatch on day {day}")
        check_stats(data, shutdown_c1h(dict(arrays(restart(345))), stop), "C-1H")
    print(f"Day 345 C-1H water return {returned:.6g} Sm³/d, zero net surface injection")


def medians(group, keys):
    trials = group["trials"]
    if len(trials) != 3:
        raise ValueError("Expected three timing trials")
    for key in keys:
        values = [t[key] for t in trials]
        if any(not math.isfinite(v) or v <= 0 for v in values):
            raise ValueError(f"Invalid {key}")
        check_stats(group["medians"][key], statistics.median(values), key)


def references(flow):
    cpu, gpu = flow["with_output"], read("flow_gpu")
    controls(flow["reports"], flow)
    controls(gpu["reports"], flow)
    if len(cpu["trials"]) != 3 or cpu["input_sha256"] != gpu["input_sha256"]:
        raise ValueError("Inconsistent Flow benchmarks")
    for sample in [cpu, *cpu["trials"]]:
        if sample["steps"] != 42 or sample["exit"] or not sample["simulation_s"] > 0:
            raise ValueError("Invalid Flow CPU timing")
    for sample in [gpu["with_output"], *gpu["trials"]]:
        proof = " ".join(sample["gpu_log"])
        if sample["steps"] != len(gpu["endpoints"]) or not all(
            marker in proof
            for marker in ("GPU: NVIDIA H100", "DILU update", "DILU apply")
        ):
            raise ValueError("Missing Flow CUDA proof")
    medians(gpu, ("wall_s", "simulation_s", "assembly_s", "linear_s", "peak_rss_kib"))
    check_stats(
        gpu["signed_final_errors"],
        {
            k: v - flow["reports"][-1][k]
            for k, v in gpu["reports"][-1].items()
            if k != "TIME"
        },
        "Flow GPU errors",
    )
    for label, data in (("CPU", flow), ("GPU", gpu)):
        stop = data["reports"][-2]
        print(
            f"Flow {label} day 345 SEA, injection {stop['FTIRSEA']:.6g} Sm³/d, "
            f"production {stop['FTPRSEA'] + 0.0:.6g} Sm³/d"
        )
    julia = read("jutul_gpu_flat")
    if (
        julia["deck_sha256"] != gpu["input_sha256"][DECK]
        or julia["schedule_sha256"]
        != gpu["input_sha256"]["INCLUDE/BC0407_HIST01122006.SCH"]
        or julia["status"] != "complete"
        or julia["returncode"]
        or julia["comparable"]
        or julia["active"] != 44431
        or julia["mode"] != "ka_cuda"
        or julia["secondary_scheme"] != "flat"
        or julia["proof"]["reservoir_execution"] != "SolveFullyOnDevice"
        or "CuArray" not in julia["proof"]["linear_residual_type"]
        or julia["final"] != julia["reports"][-1]
        or julia["days"][-1] != 360
    ):
        raise ValueError("Invalid JutulDarcy diagnostic")
    controls(julia["reports"], flow, julia=True)
    for t in julia["trials"]:
        if t["accepted"] != len(julia["days"]):
            raise ValueError("Incomplete Julia run")
        check_stats(t["total_s"], t["setup_s"] + t["simulation_s"], "Julia timing")
    medians(julia, ("setup_s", "simulation_s", "solver_s", "total_s"))
    print(
        "JutulDarcy CUDA checked without SEA transport, day 345 C-4H holds "
        f"its previous {julia['reports'][-2]['WBHP_C-4H']:.6g} bar"
    )


def totals(rows):
    reports = [r for r in rows if r.get("report", True)]
    if [r["TIME"] for r in reports] != list(DAYS):
        raise ValueError("Expected 29 refinement reports")
    amounts = [r["FTPTSEA"] for r in reports]
    if any(not math.isfinite(n) or n < 0 for n in amounts) or amounts != sorted(
        amounts
    ):
        raise ValueError("Invalid cumulative tracer production")
    if not 0 < amounts[-3] == amounts[-2] < amounts[-1]:
        raise ValueError("Invalid SEA totals across the shutdown")
    return {day: amounts[DAYS.index(day)] for day in (341, 360)}


def refined_flow(data, cap):
    steps, timing = data["endpoints"], data["with_output"]
    dates = set(DAYS) | {252 + cap * i for i in range(1, int(108 / cap) + 1)}
    if (
        data["cap_days"] != cap
        or data["added_reports"] != len(dates) - len(DAYS)
        or not dates.issubset(steps)
        or len(steps) != timing["steps"]
        or timing["exit"]
        or any(
            b <= a or (a >= 252 and b - a > cap + 1e-6)
            for a, b in itertools.pairwise(steps)
        )
        or not {
            "--tolerance-cnv=0.0001",
            "--tolerance-cnv-relaxed=0.0001",
            "--tolerance-mb-relaxed=1e-7",
        }.issubset(timing["command"])
    ):
        raise ValueError("Invalid refined Flow trajectory")
    last = data["reports"][-1]
    check(last["FWIT"] - 465520.59, 0.1, "refined water")
    check(
        last["FTITSEA"] - last["FWIT"] - data["shutdown_integrated_ftirsea_sm3"],
        0.1,
        "refined gross tracer",
    )
    return totals(data["reports"])


def refinement(run, fine):
    reference = refined_flow(fine, 0.5)
    before = [
        [r["TIME"] for r in run[mode]["validation"]["reports"] if r["TIME"] <= 252]
        for mode in ("newton", "adaptive")
    ]
    if before[0] != before[1]:
        raise ValueError("Controllers differ before SEA injection")
    amounts = {
        mode: totals(run[mode]["validation"]["reports"])
        for mode in ("gpu", "newton", "adaptive")
    }
    for cap in (1, 0.5, 0.25):
        part = run["refinement"][str(cap)]
        ends = part["endpoints"]
        expected = []
        for a, b in itertools.pairwise([0, *run["endpoints"]]):
            count = 1 if a < 252 else math.ceil((b - a) / cap)
            expected.extend(a + (b - a) * i / count for i in range(1, count))
            expected.append(b)
        if ends != expected:
            raise ValueError("Different refined trajectory")
        if (
            part["accepted"] != len(ends)
            or part["rejected"]
            or part["gpu_tracer_steps"] != sum(t > 252 for t in ends)
        ):
            raise ValueError("Incomplete refinement")
        check(part["max_balance_error"], 1e-9, "refined SEA balance")
        check(part["final"]["FTITSEA"] - 465520.59, 1e-6, "refined injection")
        for key, value in part["reports"][-1].items():
            check_stats(part["final"][key], value, f"refined {key}")
        amounts[str(cap)] = totals(part["reports"])
    for day, ref in reference.items():
        errors = {mode: total[day] / ref - 1 for mode, total in amounts.items()}
        if abs(errors["adaptive"]) >= abs(errors["newton"]):
            raise ValueError(f"No improvement over Newton-only FTPTSEA on day {day}")
        check(errors["adaptive"], 0.15, f"adaptive FTPTSEA on day {day}")
        check(errors["0.5"], 0.01, f"half-day FTPTSEA on day {day}")
        if not amounts["0.25"][day] < amounts["0.5"][day] < amounts["1"][day]:
            raise ValueError(f"Unexpected SEA refinement trend on day {day}")
        print(
            f"Day {day} FTPTSEA vs 0.5 d Flow ({ref:.8g} Sm³)",
            ", ".join(f"{mode} {error:+.2%}" for mode, error in errors.items()),
        )
    return amounts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", action="store_true")
    args = parser.parse_args()
    flow, h100 = read("flow"), read("h100")
    steps = list(map(float, (OUT / "steps.txt").read_text().split()))
    if (
        len(steps) != 42
        or steps != h100["endpoints"]
        or steps != [r["TIME"] for r in flow["substeps"]]
        or flow["reports"] != [r for r in flow["substeps"] if r["TIME"] in DAYS]
        or "H100" not in h100["accelerator"]
    ):
        raise ValueError("Wrong device or mismatched reference endpoints")
    crossflow(flow, args.cells)
    references(flow)
    audit = h100["verification"]
    validate(audit, "gpu", flow)
    for kind in ("residual", "matrix", "update", "well", "tracer"):
        key = f"max_{kind}_difference"
        check(audit[key], 1e-7 if kind == "matrix" else 1e-9, key)
    print(
        f"Verified {audit['gpu_well_solves']} CUDA well solves, {audit['gpu_tracer_steps']} tracer steps"
    )
    for mode in ("cpu", "gpu", "newton", "adaptive"):
        group = h100[mode]
        timings(group["trials"], group["medians"])
        medians(group, ("transport_s", "update_s"))
        for trial in [{}, *group["trials"]]:
            errors = validate({**group["validation"], **trial}, mode, flow)
            check_stats(group["errors"], errors, mode)
        cells(group, mode, args.cells)
        print(
            f"{mode} {group['validation']['accepted']} steps in {group['medians']['process_s']:.3f} s, "
            f"max BHP error vs default Flow {max(errors['max_wbhp_error_bar'].values()):.4g} bar, "
            f"day 360 pressure RMSE {group['cell_errors']['360']['pressure']['rmse']:.4g} bar, "
            f"relative inventory error {max(errors['max_inventory_error']):.4g}"
        )
    amounts = refinement(h100, read("refined_flow"))
    for day, ref in refined_flow(read("refined_flow-4"), 0.25).items():
        quarter = amounts["0.25"][day] / ref - 1
        check(quarter, 0.01, f"quarter-day FTPTSEA on day {day}")
        print(
            f"Day {day} FTPTSEA vs 0.25 d Flow ({ref:.8g} Sm³), "
            f"adaptive {amounts['adaptive'][day] / ref - 1:+.2%}, "
            f"0.25 d {quarter:+.2%}"
        )


if __name__ == "__main__":
    main()
