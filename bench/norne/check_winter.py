"""Check the day-502 Norne archive offline. Add --cells to read raw restarts."""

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
from bench.norne import check_reopen as reopen
from bench.norne.check_extended import METRICS, check_stats
from bench.norne.check_history import check
from bench.norne.extended_compare import compare_reports
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare
from bench.norne.reopen_connections import shutdown_c1h

OUT = ROOT / "results/norne/winter"
RAW = ROOT / ".data/norne-502"
FLOW = RAW.with_name("norne-502-flow")
SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"
# End of control interval -> (C-1H gas, C-1H water, C-2H water, C-4H gas, C-4H water).
RATES = {
    390: (1018088.046, 0, 0, 3677762.050, 0),
    414: (1770183.448, 0, 0, 2331130.508, 0),
    421: (4017466.429, 0, 0, 0, 0),
    424: (830100.762, 0, 0, 2901544.479, 0),
    439: (0, 7389.180, 0, 4232328.967, 0),
    441: (713342.156, 0, 0, 2345625.148, 0),
    452: (734190.426, 0, 3301.100, 3221026.009, 0),
    475: (2410918.701, 0, 6975.617, 2683441.250, 0),
    480: (4218303.000, 0, 6197.360, 0, 9255.840),
    484: (4201928.500, 0, 5403.300, 0, 8434.375),
    502: (1545428.007, 0, 6061.889, 3333218.481, 0),
}
DAYS = (*reopen.DAYS, *RATES)
CAPS = {"previous": 0.5, "adaptive": 0.25}


def read(name):
    data = json.loads((OUT / f"{name}.json").read_text())
    if data["manifest_sha256"] != MANIFEST:
        raise ValueError(f"Wrong deck manifest in {name}")
    return data


def prefix(flow):
    return {**flow, "reports": flow["reports"][: len(reopen.DAYS)]}


def controls(rows, flow, *, darcy=False, julia=False, refined=False):
    reports = [r for r in rows if r.get("report", True)]
    if [r["TIME"] for r in reports] != list(DAYS):
        raise ValueError("Expected 40 Norne report dates")
    if not refined:  # The refined Flow summary omits producer rate vectors.
        reopen.controls(
            reports[: len(reopen.DAYS)], prefix(flow), darcy=darcy, julia=julia
        )
    else:
        for row, coarse in zip(reports, flow["reports"], strict=True):
            if row["TIME"] > 360:
                break
            for key, tol in (
                ("FWIR", 0.002),
                ("FGIR", 0.5),
                ("FWIT", 0.1),
                ("FGIT", 128),
            ):
                check(
                    row[key] - coarse[key], tol, f"refined {key} on day {row['TIME']}"
                )
    for row in rows:
        day = row["TIME"]
        if not all(map(math.isfinite, row.values())):
            raise ValueError(f"Nonfinite report on day {day}")
        if day <= 360:
            continue
        end = next(t for t in RATES if day <= t)
        g1, w1, w2, g4, w4 = RATES[end]
        gas = water = 0.0
        for well, g, w in (("C-1H", g1, w1), ("C-2H", 0, w2), ("C-4H", g4, w4)):
            bhp = row.get("WBHP_" + well, 0)
            if well == "C-2H" and day <= 441:
                check(bhp, 0, "premature C-2H")
            elif not 0 < bhp <= 600.01 or row.get("SHUT_" + well):
                raise ValueError(f"Invalid {well} status or pressure on day {day}")
            for phase, target in (("G", g), ("W", w)):
                key = f"W{phase}IR_{well}"
                rate = row.get(key, 0)
                # WCONINJE RATE can switch to the 600 bar pressure limit.
                tol = max(1e-7, target * (1e-10 if darcy else 1e-6))
                if target and bhp >= 599.99:
                    if not 0 < rate <= target + tol:
                        raise ValueError(f"Invalid pressure-limited {key} on day {day}")
                else:
                    check(rate - target, tol, f"{key} on day {day}")
            gas += row.get("WGIR_" + well, 0)
            water += row.get("WWIR_" + well, 0)
        check(row["FGIR"] - gas, 1e-6 if darcy else 0.5, "field gas injection")
        check(row["FWIR"] - water, 1e-7 if darcy else 0.002, "field water injection")
        if refined:
            continue
        if end == 480:
            for phase in "OWG":
                check(row[f"W{phase}PR_D-2H"], 1e-7, "D-2H stop")
            if row["WBHP_D-2H"] <= 0 or row.get("SHUT_D-2H"):
                raise ValueError("Expected connected zero-rate D-2H")
        elif row["WOPR_D-2H"] <= 0:
            raise ValueError(f"Missing D-2H production on day {day}")
    # These intervals reach their prescribed cumulative injection. Flow
    # stores summary totals as float32, so allow one ULP at the largest totals.
    for a, b in itertools.pairwise(reports[len(reopen.DAYS) - 1 :]):
        g1, w1, w2, g4, w4 = RATES[b["TIME"]]
        dt = b["TIME"] - a["TIME"]
        check(b["FWIT"] - a["FWIT"] - dt * (w1 + w2 + w4), 0.1, "cumulative water")
        check(b["FGIT"] - a["FGIT"] - dt * (g1 + g4), 128, "cumulative gas")


def transport(rows):
    # The day-345 shutdown and first C-1H gas restart are common to both studies.
    reopen.transport([r for r in rows if r["TIME"] <= 360])
    rates = ("FOP", "FWP", "FGP", "FWI", "FGI", "FTISEA", "FTPSEA")
    totals = dict.fromkeys(rates, 0.0)
    start = 0.0
    for r in rows:
        dt = r["TIME"] - start
        start = r["TIME"]
        for name in rates:
            stem, suffix = name[:3], name[3:]
            rate = r[stem + "R" + suffix]
            if rate < -1e-8:
                raise ValueError(f"Negative {name} rate on day {start}")
            totals[name] += dt * rate
            check_stats(r[stem + "T" + suffix], totals[name], f"integrated {name}")
        for well in ("C-1H", "C-2H", "C-4H"):
            check(
                r.get("WTIRSEA_" + well, 0) - r.get("WWIR_" + well, 0),
                1e-7,
                f"{well} SEA",
            )
        for phase in "OWG":
            rate = math.fsum(r.get(f"W{phase}PR_{w}", 0) for w in reopen.PRODUCERS)
            check_stats(r[f"F{phase}PR"], rate, f"field {phase} production")
        for well in reopen.PRODUCERS:
            if f"WWPR_{well}" not in r or r.get(f"SHUT_{well}"):
                continue
            concentration = r["WTPCSEA_" + well]
            if not 0 <= concentration <= 1.001:
                raise ValueError(f"Invalid {well} SEA concentration")
            check_stats(
                r["WTPRSEA_" + well],
                concentration * max(0, r["WWPR_" + well]),
                f"{well} SEA production",
            )
        check(r["FTIRSEA"] - r["FWIR"], 1e-7, "net SEA injection")
        wells = math.fsum(r.get("WTPRSEA_" + well, 0) for well in reopen.PRODUCERS)
        check(r["FTPRSEA"] - wells, 1e-10, "field SEA production")
        check_stats(
            r["FTPCSEA"],
            r["FTPRSEA"] / r["FWPR"] if r["FWPR"] > 0 else 0,
            "field SEA concentration",
        )
        injected = totals["FTISEA"]
        check(
            (r["sea_in_place"] + totals["FTPSEA"] - injected) / max(1, injected),
            1e-9,
            "SEA mass",
        )
        check(r["sea_balance_error"], 1e-9, "SEA balance")
        if not 0 <= r["sea_max"] <= 1.001:
            raise ValueError("Invalid SEA concentration")


def replay_cuts(times, endpoints):
    """Every failed prescribed step halves the distance to its Flow endpoint."""
    start = 0.0
    i = cuts = 0
    for t in times:
        if i >= len(endpoints) or not start < t <= endpoints[i] < math.inf:
            raise ValueError("Skipped Flow endpoint")
        if t == endpoints[i]:
            i += 1
        else:
            dt = endpoints[i] - start
            attempts = cuts
            while start + dt > t + 1e-10:
                dt *= 0.5
                cuts += 1
            if attempts == cuts or dt < 1e-4 or abs(start + dt - t) > 1e-10:
                raise ValueError("Invalid replay cutback")
        start = t
    if i != len(endpoints):
        raise ValueError("Incomplete Flow endpoint replay")
    return cuts


def matched_through(rows, flow):
    """Enforce the tighter tolerances until the first adaptive retry."""
    last = 0
    for a, b in zip(rows, flow["substeps"]):
        if a["TIME"] != b["TIME"]:
            break
        if a["report"]:
            last = a["TIME"]
            check(a["FPR"] - b["FPR"], 0.01, "matched field pressure")
            for key in ("FWPT", "FOPT", "FGPT", "FTPTSEA"):
                limit = 0.003 if key == "FTPTSEA" else 0.001
                check(
                    a[key] - b[key], max(1e-10, limit * abs(b[key])), f"matched {key}"
                )
            for key in b:
                if key.startswith("WBHP_"):
                    delta = a.get(key, 0) - b[key]
                    if (last, key) in ((345, "WBHP_C-1H"), (421, "WBHP_C-4H")):
                        if not abs(delta) < 0.05:
                            raise ValueError(
                                f"Zero-rate {key} differs by {delta} bar on day {last}"
                            )
                    else:
                        check(delta, 0.5, f"matched {key}")
    if last < 424:
        raise ValueError("Replay diverged before the C-4H restart")
    return last


def counters(run, mode):
    gpu = mode != "cpu"
    rows = run["reports"]
    # A nonlinear rejection ends with one more assembly. A failed linear
    # solve counts as Newton work but has no subsequent primary update.
    aborted = run["assemblies"] - run["newton"] - len(rows)
    failed = run["rejected"] - aborted
    if (
        run["active"] != 44431
        or run["threshold_faces"] != 95
        or run["accepted"] != len(rows)
        or run["linear"] <= 0
        or run["gpu_well_solves"] < 0
        or aborted < 0
        or failed < 0
        or failed >= run["newton"]
        or run["gpu_assemblies"] != (run["assemblies"] if gpu else 0)
        or run["gpu_updates"] != (run["newton"] - failed if gpu else 0)
        or run["gpu_damping_updates"] != run["gpu_updates"]
        or (run["gpu_well_solves"] > 0) != gpu
        or run["gpu_tracer_steps"] != (sum(r["TIME"] > 252 for r in rows) if gpu else 0)
        or (gpu and not (run["levels"] > 1 and run["cycles"] >= run["linear"] > 0))
        or (not gpu and (run["levels"] or run["cycles"]))
    ):
        raise ValueError(f"Invalid solver counters in {mode}")
    check(run["max_cnv"], 1e-4, "local residual")
    check(run["max_balance"], 1e-7, "global residual")


def validate(run, mode, flow):
    rows = run["reports"]
    times = [r["TIME"] for r in rows]
    replay = mode in ("cpu", "gpu")
    if replay:
        cuts = replay_cuts(times, [r["TIME"] for r in flow["substeps"]])
        if cuts != run["rejected"]:
            raise ValueError("Inconsistent replay rollback count")
        matched_through(rows, flow)
    else:
        cap = CAPS[mode]
        wet = [b - a for a, b in itertools.pairwise(times) if a >= 252]
        if (
            any(b - a > 10 + 1e-9 for a, b in itertools.pairwise([0, *times]))
            or max(wet) > cap + 1e-9
        ):
            raise ValueError(f"{mode} exceeded the timestep cap")
        if min(wet) >= cap - 1e-9:
            raise ValueError(f"{mode} used a fixed timestep after SEA injection")
    counters(run, mode)
    controls(rows, flow, darcy=True)
    transport(rows)
    expected = {
        (w, tuple(c))
        for w, path in flow["open_connections"]["502"].items()
        for c in path
    }
    actual = {(p["well"], tuple(p["ijk"])) for p in run["completions"]}
    if len(actual) != 54 or len(run["completions"]) != 54 or actual != expected:
        raise ValueError("Wrong final completions")
    errors = compare_reports(run, flow, DAYS)
    check(max(errors["max_inventory_error"]), 1e-6, "inventory")
    check(errors["max_fpr_error_bar"], 0.01 if replay else 0.1, "field pressure")
    check(
        max(errors["max_wbhp_error_bar"].values()), 3 if replay else 15, "well pressure"
    )
    check(
        max(errors["peak_normalized_rate_rmse"].values()),
        0.001 if replay else 0.02,
        "rates",
    )
    for key in ("FOPT", "FGPT", "FWPT", "FWIT", "FGIT"):
        limit = 0.001 if replay or key in ("FWIT", "FGIT") else 0.005
        if key == "FWPT" and not replay:
            limit = 0.03
        check(errors["signed_final_errors"][key] / flow["reports"][-1][key], limit, key)
    if replay:
        check(
            errors["signed_final_errors"]["FTPTSEA"] / flow["reports"][-1]["FTPTSEA"],
            0.02,
            "replay SEA",
        )
    return errors


def restart(day):
    return FLOW / f"day-{day}" / Path(DECK).with_suffix(".UNRST")


def gross_return(day, well, report):
    """Check gross completion water returning during gas injection."""
    rst = dict(arrays(restart(day)))
    h = rst["INTEHEAD"]
    # IWEL item 4 gives the connection count within the padded NCWMAX
    # window. XCON item 1 is signed water rate (negative into reservoir).
    w = rst["ZWEL"][:: h[27]].index(well)
    start = w * h[17]
    rates = [
        rst["XCON"][c * h[34] + 1]
        for c in range(start, start + rst["IWEL"][w * h[24] + 4])
        if rst["ICON"][c * h[32] + 5] > 0
    ]
    if not min(rates) < 0 < max(rates) or report["WGIR_" + well] <= 0:
        raise ValueError(f"Expected water crossflow in {well} on day {day}")
    returned = -math.fsum(q for q in rates if q < 0)
    check(report["WWIR_" + well], 1e-8, "surface water injection")
    check(report["WTIRSEA_" + well] - returned, 1e-5, "gross SEA return")
    print(f"Day {day} {well} water return {returned:.6g} Sm³/d during gas injection")


def cell_summary(stats, label):
    """Check summary invariants and return the Flow oil and gas mask counts."""
    masks = ("rs_oil", "rv_gas")
    if set(stats) != {"pressure", "sw", "sg", "sea", "rs", "rv", *masks}:
        raise ValueError(f"Unexpected cell fields for {label}")
    for key, values in stats.items():
        fields = {"mae", "rmse", "max_abs", "worst_global"}
        if key in masks:
            fields.add("count")
        if set(values) != fields:
            raise ValueError(f"Unexpected statistics for {key} in {label}")
        count = values.get("count", 44431)
        worst = values["worst_global"]
        mae, rms, peak = (values[k] for k in ("mae", "rmse", "max_abs"))
        # For absolute errors e in [0, peak], mean(e²) ≤ peak * mean(e).
        if (
            type(count) is not int
            or not 0 < count <= 44431
            or type(worst) is not int
            or not 0 <= worst < 46 * 112 * 22
            or not 0 <= mae <= rms <= peak < math.inf
            or peak > math.nextafter(rms * math.sqrt(count), math.inf)
            or rms * rms > math.nextafter(mae * peak, math.inf)
        ):
            raise ValueError(f"Invalid {key} statistics for {label}")
    return tuple(stats[k]["count"] for k in masks)


def cells(group, mode, raw):
    expected = DAYS if mode == "gpu" else (502,)
    if set(group["cell_errors"]) != set(map(str, expected)):
        raise ValueError(f"Wrong cell report dates for {mode}")
    for day in expected:
        stats = group["cell_errors"][str(day)]
        for key, coarse, independent in (
            ("pressure", 0.02, 0.5),
            ("sw", 0.001, 0.003),
            ("sg", 0.001, 0.004),
            ("sea", 0.001, 0.005),
            ("rs_oil", 1.5, 1.5),
            ("rv_gas", 3e-6, 3e-6),
        ):
            limit = independent if mode in CAPS else coarse
            if day == 329 and key == "pressure":
                check(stats[key]["max_abs"], 3.5, "day 329 peak pressure")
                limit = 0.022
            if mode not in CAPS and day > 424 and key == "pressure":
                # After the first retry the time grids differ.
                limit = 0.05 if day == 502 else 0.2
            check(stats[key]["rmse"], limit, f"{mode} {key} on day {day}")
        cell_summary(stats, f"{mode} day {day}")
        if raw:
            values = compare(
                RAW / mode / f"day-{day}.csv",
                restart(day),
                seqnum=DAYS.index(day) + 1,
                day=day,
                sea=True,
            )
            check_stats(stats, values, f"{mode} cells on day {day}")


def connections(flow, raw):
    early = prefix(flow)
    reopen.crossflow(early, False)
    for day in RATES:
        wells = flow["open_connections"][str(day)]
        c4 = [(11, 35, k) for k in range(16 if day > 414 else 19, 20)] + [(12, 35, 20)]
        c2 = [(24, 14, 19), (24, 14, 20), (24, 13, 20)] if day > 441 else []
        for name, path in (("C-4H", c4), ("C-2H", c2)):
            if sorted(map(tuple, wells.get(name, []))) != sorted(path):
                raise ValueError(f"Unexpected {name} connections on day {day}")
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
        check_stats(
            flow["shutdown_c1h"],
            shutdown_c1h(dict(arrays(restart(345))), early["reports"][-2]),
            "C-1H",
        )
        for day, well in ((424, "C-1H"), (502, "C-4H")):
            gross_return(day, well, flow["reports"][DAYS.index(day)])


def trajectory(times):
    if (
        not times
        or times[-1] != 502
        or not set(DAYS).issubset(times)
        or any(not a < b for a, b in itertools.pairwise([0, *times]))
    ):
        raise ValueError("Incomplete day-502 trajectory")


def accounting(data):
    end, totals = data["reports"][-1], data["water_accounting"]
    gross = totals["integrated_ftirsea_sm3"]
    net = totals["integrated_fwir_sm3"]
    for row in data.get("substeps", data["reports"]):
        total = sum(row[f"WTIRSEA_C-{i}H"] for i in (1, 2, 4))
        check(total - row["FTIRSEA"], 0.002, "well SEA injections")
    if "substeps" in data:
        rows = data["substeps"]
        # Only the CPU archive includes the full substep vectors. Its gross
        # amounts include water recirculating in gas injectors.
        for key, cumulative, value in (
            ("FTIRSEA", "FTITSEA", gross),
            ("FWIR", "FWIT", net),
        ):
            start = total = 0.0
            for r in rows:
                total += (r["TIME"] - start) * r[key]
                start = r["TIME"]
                check(total - r[cumulative], 0.1, cumulative)
            check_stats(value, total, key)
    check(gross - end["FTITSEA"], 0.5, "gross SEA total")
    check(net - end["FWIT"], 0.5, "net water total")
    check_stats(
        totals["integrated_ftirsea_minus_fwir_sm3"],
        gross - net,
        "integrated SEA excess",
    )
    check_stats(
        totals["ftitsea_minus_fwit_sm3"],
        end["FTITSEA"] - end["FWIT"],
        "gross SEA excess",
    )


def refined_flow(data, flow):
    times, timing = data["endpoints"], data["with_output"]
    trajectory(times)
    dates = set(DAYS) | {252 + i / 4 for i in range(1, 1001)}
    if (
        data["cap_days"] != 0.25
        or data["added_reports"] != len(dates) - len(DAYS)
        or not dates.issubset(times)
        or timing["steps"] != len(times)
        or timing["exit"]
        or timing["input_sha256"][DECK] != flow["with_output"]["input_sha256"][DECK]
        or timing["input_sha256"][SCHEDULE]
        == flow["with_output"]["input_sha256"][SCHEDULE]
        or data["seqnum"] != len(dates)
        or data["grid_sha256"] != flow["grid_sha256"]
        or not {
            "--tolerance-cnv=0.0001",
            "--tolerance-cnv-relaxed=0.0001",
            "--tolerance-mb-relaxed=1e-7",
        }.issubset(timing["command"])
    ):
        raise ValueError("Invalid quarter-day Flow trajectory")
    controls(data["reports"], flow, refined=True)
    accounting(data)
    early = prefix(data)["reports"][-1]
    check(
        early["FTITSEA"] - early["FWIT"] - data["shutdown_integrated_ftirsea_sm3"],
        0.1,
        "shutdown gross SEA",
    )


def references(flow, gpu, julia):
    cpu = flow["with_output"]
    controls(flow["reports"], flow)
    controls(gpu["reports"], flow)
    accounting(flow)
    accounting(gpu)
    trajectory(gpu["endpoints"])
    if (
        len(cpu["trials"]) != 3
        or cpu["input_sha256"] != gpu["input_sha256"]
        or flow["units"] != gpu["units"]
        or "--threads-per-process=1" not in cpu["command"]
        or "--threads-per-process=1" not in gpu["command"]
        or "--linear-solver-accelerator=gpu" not in gpu["command"]
        or "--linear-solver=dilu" not in gpu["command"]
        or cpu["timed_options"] != gpu["timed_options"]
        or "--enable-ecl-output=false" not in cpu["timed_options"]
    ):
        raise ValueError("Inconsistent Flow benchmarks")
    for sample in [cpu, *cpu["trials"]]:
        if (
            sample["steps"] != len(flow["substeps"])
            or sample["exit"]
            or any(not 0 < sample[key] < math.inf for key in METRICS)
        ):
            raise ValueError("Invalid Flow CPU timing")
    for sample in [gpu["with_output"], *gpu["trials"]]:
        proof = " ".join(sample["gpu_log"])
        if sample["steps"] != len(gpu["endpoints"]) or not all(
            marker in proof
            for marker in ("GPU: NVIDIA H100", "DILU update", "DILU apply")
        ):
            raise ValueError("Missing Flow CUDA proof")
    reopen.medians(
        gpu, ("wall_s", "simulation_s", "assembly_s", "linear_s", "peak_rss_kib")
    )
    check_stats(
        gpu["signed_final_errors"],
        {
            k: v - flow["reports"][-1][k]
            for k, v in gpu["reports"][-1].items()
            if k != "TIME"
        },
        "Flow GPU errors",
    )
    check_stats(
        gpu["max_wbhp_error_bar"],
        {
            k: max(
                abs(a[k] - b[k])
                for a, b in zip(gpu["reports"], flow["reports"], strict=True)
            )
            for k in gpu["reports"][-1]
            if k.startswith("WBHP_")
        },
        "Flow GPU pressures",
    )
    trajectory(julia["days"])
    if (
        julia["deck_sha256"] != gpu["input_sha256"][DECK]
        or julia["schedule_sha256"] != gpu["input_sha256"][SCHEDULE]
        or julia["status"] != "complete"
        or julia["returncode"]
        or julia["comparable"] is not False
        or julia["active"] != 44431
        or julia["mode"] != "ka_cuda"
        or julia["secondary_scheme"] != "flat"
        or julia["threads"] != 1
        or julia["blas_threads"] != 1
        or "H100" not in julia["gpu"]
        or julia["proof"]["reservoir_execution"] != "SolveFullyOnDevice"
        or "CuArray" not in julia["proof"]["linear_residual_type"]
        or julia["final"] != julia["reports"][-1]
    ):
        raise ValueError("Invalid JutulDarcy diagnostic")
    controls(julia["reports"], flow, julia=True)
    for t in julia["trials"]:
        if t["accepted"] != len(julia["days"]) or t["attempted"] < t["accepted"]:
            raise ValueError("Incomplete Julia run")
        check_stats(t["total_s"], t["setup_s"] + t["simulation_s"], "Julia timing")
    reopen.medians(julia, ("setup_s", "simulation_s", "solver_s", "total_s"))
    cuts = [t["attempted"] - t["accepted"] for t in julia["trials"]]
    print(
        f"Three-run medians, CPU Flow {statistics.median(t['process_s'] for t in cpu['trials']):.3f} s, "
        f"CUDA Flow {gpu['medians']['wall_s']:.3f} s, "
        f"warm CUDA JutulDarcy {julia['medians']['total_s']:.3f} s "
        f"({len(julia['days'])} accepted, {cuts} rejected per trial, no SEA)"
    )


def verify_device(audit, run, flow):
    validate(audit, "gpu", flow)
    check_stats(audit["reports"], run["reports"], "verification history")
    differences = []
    for kind in ("residual", "matrix", "update", "well", "tracer"):
        key = f"max_{kind}_difference"
        check(audit[key], 1e-7 if kind == "matrix" else 1e-9, key)
        differences.append(audit[key])
    # Ordinary timing runs serialize all audit fields as zero.
    if min(differences) < 0 or not any(differences):
        raise ValueError("Missing CPU/CUDA verification measurements")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", action="store_true")
    args = parser.parse_args()
    flow, h100 = read("flow"), read("h100")
    steps = list(map(float, (OUT / "steps.txt").read_text().split()))
    trajectory(steps)
    if (
        steps != h100["endpoints"]
        or steps != [r["TIME"] for r in flow["substeps"]]
        or flow["reports"] != [r for r in flow["substeps"] if r["TIME"] in DAYS]
        or "H100" not in h100["accelerator"]
        or h100["amg_threads"] != 1
    ):
        raise ValueError("Wrong device or mismatched reference endpoints")
    connections(flow, args.cells)
    references(flow, read("flow_gpu"), read("jutul_gpu_flat"))
    refined_flow(read("refined_flow-4"), flow)
    audit = h100["verification"]
    verify_device(audit, h100["gpu"]["validation"], flow)
    print(
        f"Verified {audit['gpu_well_solves']} CUDA well solves, {audit['gpu_tracer_steps']} tracer steps, {audit['rejected']} rollbacks"
    )
    before = [
        [r for r in h100[mode]["validation"]["reports"] if r["TIME"] <= 252]
        for mode in CAPS
    ]
    if before[0] != before[1]:
        raise ValueError("Controllers differ before SEA injection")
    counts = set()
    for mode in ("cpu", "gpu", *CAPS):
        group = h100[mode]
        run = group["validation"]
        reopen.medians(group, (*METRICS, "transport_s", "update_s"))
        errors = validate(run, mode, flow)
        check_stats(group["errors"], errors, mode)
        for trial in group["trials"]:
            counters({**trial, "reports": run["reports"]}, mode)
            for key in ("rejected", "newton", "linear", "inventory_error"):
                check_stats(trial[key], run[key], f"{mode} {key}")
            breakdown = sum(
                trial[k] for k in ("assembly_s", "linear_s", "update_s", "transport_s")
            )
            if (
                not breakdown
                <= trial["simulation_s"]
                <= trial["process_s"] - trial["setup_s"]
            ):
                raise ValueError(f"Inconsistent timers in {mode}")
        cells(group, mode, args.cells)
        counts.add(cell_summary(group["cell_errors"]["502"], mode))
        if mode not in CAPS:
            last = matched_through(run["reports"], flow)
            stop = next(r for r in run["reports"] if r["TIME"] == 421)
            delta = stop["WBHP_C-4H"] - flow["reports"][DAYS.index(421)]["WBHP_C-4H"]
            print(
                f"{mode} matches Flow timesteps through day {last:g}, "
                f"zero-rate C-4H BHP difference on day 421 {delta:+.4f} bar"
            )
        print(
            f"{mode} {run['accepted']} accepted, {run['rejected']} rollbacks, "
            f"median {group['medians']['process_s']:.3f} s, "
            f"max BHP error vs default Flow {max(errors['max_wbhp_error_bar'].values()):.4g} bar, "
            f"day 502 pressure RMSE {group['cell_errors']['502']['pressure']['rmse']:.4g} bar, "
            f"relative inventory error {max(errors['max_inventory_error']):.4g}"
        )
    if len(counts) != 1:
        raise ValueError("Day 502 Flow phase masks differ between modes")


if __name__ == "__main__":
    main()
