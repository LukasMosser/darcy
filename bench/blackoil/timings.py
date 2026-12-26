"""Audit the timing and device evidence, then combine the thirty raw logs."""

import csv
import json
import math
import sys
from pathlib import Path
from statistics import median

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from bench.blackoil.compare import DECK_SHA256, ROOT, check_stats, schedule


def verified(values, expected):
    if not values or not all(math.isfinite(x) and x > 0 for x in values):
        raise ValueError("Missing or nonpositive timing")
    if not math.isclose(median(values), expected, abs_tol=1e-6):
        raise ValueError("Median does not match raw trials")
    return median(values)


def timing(case, name, d):
    if d["deck_sha256"] != DECK_SHA256[case] or d.get("returncode", 0) != 0:
        raise ValueError(f"Invalid or incomplete {name} run on {case}")
    family, device = name.split("-")
    gpu = device == "gpu"
    reports = len(schedule(case))
    process, warm = [], []
    peak = None
    if family == "jutul":
        if d["report_steps"] != reports:
            raise ValueError("Jutul report count mismatch")
        proof = d["proof"]
        if gpu and (
            proof.get("reservoir_execution") != "SolveFullyOnDevice"
            or "CuArray" not in proof.get("linear_residual_type", "")
        ):
            raise ValueError("Missing evidence of CUDA execution")
        hardware = proof["gpu"] if gpu else ""
        cpu = d["hardware"]["cpu"]
        steps, newton, linear = (
            d[key] for key in ("accepted_steps", "newton_iterations", "linear_iterations")
        )
        warm = d["warm_s"]
        peak = d["peak_rss_bytes"] / (1024**2)
    else:
        trials = d["runs"]
        hardware = d["gpu"] if gpu else ""
        cpu = d["cpu"]
        peak = median(t["peak_rss_kib"] for t in trials) / 1024
        if family == "flow":
            if gpu:
                for kernel in ("cuSolveLower", "cuSolveUpper"):
                    if not any(
                        kernel in t["kernel"] and t["launches"] > 0 and t["time_ns"] > 0
                        for t in d["cupti"]
                    ):
                        raise ValueError("Missing Flow GPU DILU activity")
            process = [t["wall_s"] for t in trials]
            steps, newton, linear = (
                median(t[k] for t in trials) for k in ("steps", "newton", "linear")
            )
        else:
            for t in trials + d["warm"] + [d["first"]]:
                check_stats(case, name, {"with_output": t}, reports)
            process = [t["process_s"] for t in trials]
            warm = [t["wall_s"] for t in d["warm"]]
            steps, newton, linear = (
                median(t[k] for t in trials)
                for k in ("accepted_steps", "newton_iterations", "linear_iterations")
            )
    return {
        "case": case,
        "solver": name,
        "reports": reports,
        "process_trials": len(process),
        "median_process_s": verified(
            process, d["median_wall_s" if family == "flow" else "median_process_s"]
        )
        if process
        else None,
        "warm_trials": len(warm),
        "median_warm_s": verified(warm, d["median_warm_s"]) if warm else None,
        "steps": steps,
        "newton": newton,
        "linear": linear,
        "host_peak_mib": round(peak, 1),
        "host_cpu": f"{cpu['vendor_id']} family {cpu['cpu family']} model {cpu['model']}",
        "accelerator": hardware.split(",")[0],
    }


def main():
    rows = []
    for case in DECK_SHA256:
        for name in ("darcy-cpu", "darcy-gpu", "flow-cpu", "flow-gpu", "jutul-cpu", "jutul-gpu"):
            path = ROOT / name / f"{case}.json"
            rows.append(timing(case, name, json.loads(path.read_text())))
    path = ROOT / "timings.csv"
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"Verified {len(rows)} timing records in {path}")


if __name__ == "__main__":
    main()
