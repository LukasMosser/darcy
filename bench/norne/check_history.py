"""Check archived first-interval results or rerun local Darcy against Flow exports."""

import argparse
import json
import math
import statistics
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "results/norne/history"
sys.path.insert(0, str(ROOT))
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare

# Regression tolerances apply separately to each matched discretization.
CELL_RMSE = {"pressure": 0.01, "sw": 1e-4, "sg": 1e-4, "rs_oil": 1.0, "rv_gas": 1e-7}
WELLS = ("C-4H", "B-2H", "D-1H")


def check(value, limit, what):
    if not math.isfinite(value) or abs(value) > limit:
        raise ValueError(f"{what} = {value} exceeds {limit}")


def completed(run, device):
    if (
        run["active"] != 44431
        or run["threshold_faces"] != 95
        or run["accepted"] != len(run["reports"])
        or run["reports"][-1]["TIME"] != 8
    ):
        raise ValueError("Incomplete Norne interval")
    if device == "gpu" and (
        run["levels"] < 2 or run["cycles"] < run["linear"] or not run["linear"]
    ):
        raise ValueError("Missing GPU CPR-AMG iterations")
    if device == "cpu" and (run["levels"] or run["cycles"]):
        raise ValueError("Unexpected GPU cycles in CPU benchmark")
    check(run["max_balance"], 1e-7, "global balance")
    check(run["max_cnv"], 1e-4, "local volume residual")
    for error in run["inventory_error"]:
        check(error, 1e-6, "relative component error")
    for report in run["reports"]:
        for k, v in report.items():
            if not math.isfinite(v):
                raise ValueError(f"Nonfinite {k}")
        for phase, initial in zip("OWG", run["initial"], strict=True):
            balance = report[f"F{phase}IP"] + report[f"F{phase}PT"] - initial
            check(balance / initial, 1e-6, f"component {phase}")


def assess(run, ref, device):
    completed(run, device)
    pairs = list(zip(run["reports"], ref["reports"], strict=True))
    if any(a["TIME"] != b["TIME"] for a, b in pairs):
        raise ValueError("Expected matching report days")

    def delta(key):
        return [a[key] - b[key] for a, b in pairs]

    def peak(key):
        return max(abs(b[key]) for _, b in pairs)

    rates = {}
    for key in ["FOPR", "FWPR", "FGPR"]:
        rates[key] = math.hypot(*delta(key)) / math.sqrt(len(pairs)) / peak(key)
        check(rates[key], 0.001, key)
    totals = {key: delta(key)[-1] for key in ["FOPT", "FWPT", "FGPT"]}
    for key, v in totals.items():
        check(v / peak(key), 0.001, key)
    pressures = {
        key: max(map(abs, delta(key))) for key in ["FPR", *["WBHP_" + w for w in WELLS]]
    }
    for key, v in pressures.items():
        check(v, 0.02, key)

    actual = {(c["well"], tuple(c["ijk"])): c for c in run["completions"]}
    expected = {
        (name, tuple(c["ijk"])): c
        for name in WELLS
        for c in ref["wells"][name]["connections"]
    }
    if (
        len(actual) != 18
        or len(run["completions"]) != 18
        or actual.keys() != expected.keys()
    ):
        raise ValueError("Completion IDs differ from Flow")
    keys = ["pressure_bara", "oil_sm3_d", "water_sm3_d", "gas_sm3_d"]
    differences = {k: [] for k in keys}
    for key, c in actual.items():
        for item, x in zip(keys, [c["pressure_bara"], *c["rates"]], strict=True):
            v = x - expected[key][item]
            if not math.isfinite(v):
                raise ValueError(f"Nonfinite {key}")
            differences[item].append(abs(v))
    for item, limit in zip(keys, [0.02, 0.1, 0.001, 10.0], strict=True):
        check(max(differences[item]), limit, item)
    for name in WELLS:
        for k, phase in enumerate("OWG"):
            flows = [c["rates"][k] for (w, _), c in actual.items() if w == name]
            total = run["reports"][-1][f"W{phase}PR_{name}"]
            check(sum(flows) - total, 1e-6, f"{name} connection sum")
            if (
                name != "D-1H"
                and phase == "G"
                and not (min(flows) < 0 < max(flows) and total == 0)
            ):
                raise ValueError(f"Missing crossflow at {name}")
    for key, limit in CELL_RMSE.items():
        check(run["errors"][key]["rmse"], limit, key)
    return {
        "signed_total_errors_sm3": totals,
        "peak_normalized_rate_rmse": rates,
        "max_pressure_errors_bar": pressures,
        "max_connection_errors": {k: max(v) for k, v in differences.items()},
    }


def local_run(name, binary):
    folder = ROOT / ".data/norne-8"
    folder.mkdir(exist_ok=True)
    csv = folder / f"local_{name}.csv"
    ref = ROOT / ".data/norne-8-flow"
    cmd = [binary, ROOT / ".data/norne" / DECK, "--cells", csv]
    if name == "one_day":
        cmd += ["--max-dt", "1"]
        ref = ref / "one-day"
    result = json.loads(subprocess.check_output(cmd))
    result["errors"] = compare(csv, ref / Path(DECK).with_suffix(".UNRST"))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--binary",
        type=Path,
        help="Also run a local CPU executable against both Flow restarts",
    )
    args = parser.parse_args()

    def load(name):
        r = json.loads((ARCHIVE / name).read_text())
        if r["manifest_sha256"] != MANIFEST:
            raise ValueError("Different input manifest")
        return r

    flow = load("flow.json")
    host = load("paired.json")
    h100 = load("h100.json")
    if host["source_sha256"] != h100["source_sha256"]:
        raise ValueError(
            "Paired CPU and H100 results have different source fingerprints"
        )
    julia = load("jutul.json")
    if julia["status"] != "complete" or julia["days"][-1] != 8 or julia["comparable"]:
        raise ValueError("Expected a separate day-eight JutulDarcy diagnostic")

    def verify_medians(trials, medians):
        if not trials:
            raise ValueError("No timed trials")
        for key, value in medians.items():
            values = [trial[key] for trial in trials]
            if any(
                not math.isfinite(v) or v <= 0 for v in values
            ) or value != statistics.median(values):
                raise ValueError(f"Invalid measurements for {key}")

    for name in ("darcy", "flow"):
        verify_medians([pair[name] for pair in host["trials"]], host["medians"][name])
    for pair in host["trials"]:
        completed(pair["darcy"], "cpu")
    for device in ("cpu", "gpu"):
        block = h100[device]
        verify_medians(block["trials"], block["medians"])
        for run in block["trials"]:
            completed({**block["default"], **run}, device)
        for name in ("default", "one_day"):
            print(device, name, assess(block[name], flow[name], device))
    if args.binary:
        for name in ("default", "one_day"):
            print(
                "local", name, assess(local_run(name, args.binary), flow[name], "cpu")
            )


if __name__ == "__main__":
    main()
