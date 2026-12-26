"""Compare Darcy, standard Flow and JutulDarcy with quarter-day Flow on Norne."""

import argparse
import bisect
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.norne.check_extended import check_stats
from bench.norne.check_history import check
from bench.norne.check_winter import (
    DAYS,
    OUT,
    RAW,
    cell_summary,
    controls,
    counters,
    read,
    refined_flow,
    trajectory,
)
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare

MODES = ("gpu", "previous", "adaptive")
TOTALS = ("FOPT", "FWPT", "FGPT", "FGIT", "FWIT")
RATES = ("FOPR", "FWPR", "FGPR", "FGIR", "FWIR")


def measure(rows, reference, *, tracer=True):
    """Use original DATES only. Positive errors mean more than refined Flow."""
    pairs = list(zip(rows, reference, strict=True))
    for history in (rows, reference):
        if [r["TIME"] for r in history] != list(DAYS):
            raise ValueError("Mismatched report dates")
        if any(not math.isfinite(v) for row in history for v in row.values()):
            raise ValueError("Nonfinite report")

    def normalized_rmse(key):
        peak = max(abs(f[key]) for f in reference)
        return math.hypot(*(r[key] - f[key] for r, f in pairs)) / (
            math.sqrt(len(pairs)) * peak
        )

    pressures = sorted(k for k in reference[-1] if k.startswith("WBHP_"))
    if len(pressures) != 9:
        raise ValueError("Expected nine well histories")
    result = {
        # Julia can hold the previous pressure while Flow writes zero
        # for a disconnected well. Compare only connected well dates.
        "max_connected_bhp_error_bar": {
            k: max(abs(r[k] - f[k]) for r, f in pairs if f[k] > 0) for k in pressures
        },
        "max_pressure_error_bar": max(abs(r["FPR"] - f["FPR"]) for r, f in pairs),
        "relative_final": {k: rows[-1][k] / reference[-1][k] - 1 for k in TOTALS},
        "peak_normalized_rmse": {k: normalized_rmse(k) for k in RATES},
    }
    if tracer:
        # Do not normalize a zero signal. Retain absolute errors even in
        # the dilute tail, where a relative error is highly sensitive.
        for k in ("FTPRSEA", "FTPCSEA", "FTPTSEA"):
            result["peak_normalized_rmse"][k] = normalized_rmse(k)
            result["relative_final"][k] = rows[-1][k] / reference[-1][k] - 1
        result["produced_sea"] = [
            {
                "day": int(f["TIME"]),
                "reference_sm3": f["FTPTSEA"],
                "difference_sm3": r["FTPTSEA"] - f["FTPTSEA"],
                **(
                    {"relative": r["FTPTSEA"] / f["FTPTSEA"] - 1}
                    if f["FTPTSEA"]
                    else {}
                ),
            }
            for r, f in pairs
        ]
    return result


def curve(times, totals, reports):
    """Check monotonicity and exact agreement with all original DATES."""
    trajectory(times)
    samples = list(zip(times, totals, strict=True))
    if any(
        not math.isfinite(b) or b < a for a, b in itertools.pairwise([0.0, *totals])
    ):
        raise ValueError("Invalid cumulative SEA")
    if [(t, q) for t, q in samples if t in DAYS] != [
        (r["TIME"], r["FTPTSEA"]) for r in reports if r.get("report", True)
    ]:
        raise ValueError("Substeps disagree with reported cumulative SEA")
    return samples


def crossings(samples):
    """Linearly interpolate threshold times between accepted steps."""
    totals = [q for _, q in samples]
    result = {}
    for ml in (1, 100, 10000, 1000000):
        target = ml * 1e-6
        j = bisect.bisect_left(totals, target)
        if j == 0 or j == len(totals):
            raise ValueError("Missing SEA crossing")
        t0, q0 = samples[j - 1]
        t1, q1 = samples[j]
        result[str(ml)] = t0 + (target - q0) * (t1 - t0) / (q1 - q0)
    return result


def breakthrough(rows, fine):
    """Sample Darcy's cumulative production on Flow's quarter-day grid."""
    samples = curve([r["TIME"] for r in rows], [r["FTPTSEA"] for r in rows], rows)
    times = [t for t, _ in samples]
    arrivals, reference = crossings(samples), crossings(fine)
    absolute = []
    relative = []
    for t, q in fine:
        if t <= 252:
            continue
        i = bisect.bisect_left(times, t)
        t0, q0 = samples[i - 1]
        t1, q1 = samples[i]
        err = q0 + (q1 - q0) * ((t - t0) / (t1 - t0)) - q
        absolute.append(abs(err))
        if q >= 1e-6:
            relative.append(abs(err) / q)
    return {
        "count": len(absolute),
        "max_abs_sm3": max(absolute),
        "max_relative_from_one_ml": max(relative),
        "rmse_sm3": math.hypot(*absolute) / math.sqrt(len(absolute)),
        "crossing_error_days_by_ml": {k: arrivals[k] - v for k, v in reference.items()},
    }


def sensitivity(gpu, data, standard):
    """Check two untimed GPU runs with the same transport cap."""
    if (
        gpu["source_sha256"] != data["source_sha256"]
        or "H100" not in data["accelerator"]
    ):
        raise ValueError("Different code or invalid device in sensitivity study")
    for name in ("verify_adaptive", "field_quarter"):
        run = data[name]
        times = run["times"]
        trajectory(times)
        if any(b - a > 0.25 + 1e-9 for a, b in itertools.pairwise(times) if a >= 252):
            raise ValueError("Exceeded quarter-day cap")
        counters({**run, "reports": [{"TIME": t} for t in times]}, name)
        controls(run["reports"], standard, darcy=True)
        check(max(run["inventory_error"]), 1e-6, "inventory")
    audit = data["verify_adaptive"]
    for kind in ("residual", "matrix", "update", "well", "tracer"):
        key = f"max_{kind}_difference"
        check(audit[key], 1e-7 if kind == "matrix" else 1e-9, key)
    if not (0 < audit["max_matrix_difference"] and 0 < audit["max_tracer_difference"]):
        raise ValueError("Missing CPU/CUDA verification")
    if audit["times"] == data["field_quarter"]["times"]:
        raise ValueError("Missing independent controller comparison")
    measured = gpu["adaptive"]["validation"]
    if audit["times"] != [r["TIME"] for r in measured["reports"]]:
        raise ValueError("Verification and timing runs used different steps")
    check_stats(
        audit["reports"],
        [r for r in measured["reports"] if r["report"]],
        "adaptive verification",
    )
    return data["field_quarter"]["reports"]


def accuracy(data):
    if len({cell_summary(data[m]["day_502"], m) for m in MODES}) != 1:
        raise ValueError("Different Flow phase masks")
    adaptive = data["adaptive"]
    arrival = adaptive["breakthrough"]
    check(arrival["max_relative_from_one_ml"], 0.01, "substep cumulative SEA")
    for volume, delta in arrival["crossing_error_days_by_ml"].items():
        check(delta, 0.25, f"{volume} mL crossing error in days")
    # One mL = 1e-6 standard m³. Use an absolute tolerance for smaller
    # arrivals and a 1% relative limit once this volume is measurable.
    for point in adaptive["produced_sea"]:
        check(
            point["difference_sm3"],
            max(1e-8, 0.01 * point["reference_sm3"]),
            f"day {point['day']} cumulative SEA",
        )
    for key in ("FTPRSEA", "FTPCSEA", "FTPTSEA"):
        check(adaptive["peak_normalized_rmse"][key], 0.01, key)
        check(adaptive["relative_final"][key], 0.01, key)
    for key in ("pressure", "sea", "sw", "sg"):
        now = adaptive["day_502"][key]["rmse"]
        old = data["previous"]["day_502"][key]["rmse"]
        if not 0 <= now < old:
            raise ValueError(f"Adaptive {key} did not improve against quarter-day Flow")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", action="store_true", help="Recompute from raw exports")
    p.add_argument(
        "--write", action="store_true", help="Create archive from raw exports"
    )
    args = p.parse_args()
    fine, gpu, standard = read("refined_flow-4"), read("h100"), read("flow")
    refined_flow(fine, standard)
    original = {} if args.write else read("comparison")
    result = {
        "manifest_sha256": MANIFEST,
        "source_sha256": gpu["source_sha256"],
        "restart_sha256": fine["restart_sha256_by_day"]["502"],
    }
    raw = RAW.with_name("norne-502-flow-refined-4")
    restart = raw / "day-502" / Path(DECK).with_suffix(".UNRST")
    if args.write or args.cells:
        for file, checksum in (
            (restart, result["restart_sha256"]),
            (raw / restart.with_suffix(".EGRID").name, fine["grid_sha256"]),
        ):
            if hashlib.sha256(file.read_bytes()).hexdigest() != checksum:
                raise ValueError(f"Changed input {file}")
    fine_curve = curve(fine["endpoints"], fine["produced_sea_sm3"], fine["reports"])
    result["flow_crossing_days_by_ml"] = crossings(fine_curve)
    for mode in MODES:
        rows = [r for r in gpu[mode]["validation"]["reports"] if r["report"]]
        data = measure(rows, fine["reports"])
        data["breakthrough"] = breakthrough(
            gpu[mode]["validation"]["reports"], fine_curve
        )
        data["day_502"] = (
            compare(
                RAW / mode / "day-502.csv",
                restart,
                seqnum=fine["seqnum"],
                day=502,
                sea=True,
            )
            if args.write or args.cells
            else original[mode]["day_502"]
        )
        result[mode] = data
        print(
            f"{mode} vs quarter-day Flow, pressure RMSE {data['day_502']['pressure']['rmse']:.6g} bar, SEA RMSE {data['day_502']['sea']['rmse']:.6g}, produced SEA error {data['relative_final']['FTPTSEA']:+.5%}"
        )
    field = sensitivity(gpu, read("sensitivity"), standard)
    result["field_quarter"] = measure(field, fine["reports"])
    for key in ("flow", "flow_gpu", "jutul_gpu_flat"):
        result[key] = measure(
            read(key)["reports"], fine["reports"], tracer=key != "jutul_gpu_flat"
        )
    accuracy(result)
    if args.write:
        (OUT / "comparison.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    else:
        if original.keys() != result.keys():
            raise ValueError("Different comparison keys")
        for key, value in result.items():
            if isinstance(value, str):
                if value != original[key]:
                    raise ValueError(f"Changed {key}")
            else:
                check_stats(value, original[key], key)


if __name__ == "__main__":
    main()
