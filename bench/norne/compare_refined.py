"""Check the 360-day H100 results against the independent half-day Flow run."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.norne.check_extended import check_stats
from bench.norne.check_history import check
from bench.norne.check_reopen import DAYS, OUT, RAW, read
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare

MODES = ("gpu", "newton", "adaptive")
FIELDS = ("FOPT", "FWPT", "FGPT", "FTPTSEA")


def measure(run, flow, cells):
    rows = [r for r in run["reports"] if r["report"]]
    if [r["TIME"] for r in rows] != list(DAYS):
        raise ValueError("Missing report dates")
    pairs = list(zip(rows, flow["reports"], strict=True))
    if any(r["TIME"] != f["TIME"] for r, f in pairs):
        raise ValueError("Different report dates")
    pressures = [k for k in flow["reports"][-1] if k.startswith("WBHP_")]
    if len(pressures) != 8:
        raise ValueError("Expected eight well histories")
    return {
        "max_bhp_error_bar": {
            k: max(abs(r.get(k, 0) - f[k]) for r, f in pairs) for k in pressures
        },
        "max_pressure_error_bar": max(abs(r["FPR"] - f["FPR"]) for r, f in pairs),
        "relative_final": {k: rows[-1][k] / flow["reports"][-1][k] - 1 for k in FIELDS},
        "day_360": cells,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--cells", action="store_true", help="Read original CSV files and restart"
    )
    p.add_argument(
        "--write", action="store_true", help="Generate archive from raw exports"
    )
    args = p.parse_args()
    fine, gpu = read("refined_flow"), read("h100")
    if fine["cap_days"] != 0.5 or fine["seqnum"] != 235:
        raise ValueError("Unexpected Flow run")
    path = OUT / "comparison.json"
    original = {} if args.write else read("comparison")
    result = {
        "manifest_sha256": MANIFEST,
        "source_sha256": gpu["source_sha256"],
        "restart_sha256": fine["restart_sha256_by_day"]["360"],
    }
    raw = RAW.with_name("norne-360-flow-refined")
    restart = raw / "day-360" / Path(DECK).with_suffix(".UNRST")
    if args.write or args.cells:
        for file, checksum in (
            (restart, result["restart_sha256"]),
            (raw / restart.with_suffix(".EGRID").name, fine["grid_sha256"]),
        ):
            if hashlib.sha256(file.read_bytes()).hexdigest() != checksum:
                raise ValueError(f"Changed input {file}")
    for mode in MODES:
        cells = (
            compare(
                RAW / mode / "day-360.csv",
                restart,
                seqnum=fine["seqnum"],
                day=360,
                sea=True,
            )
            if args.write or args.cells
            else original[mode]["day_360"]
        )
        data = measure(gpu[mode]["validation"], fine, cells)
        result[mode] = data
        print(
            f"{mode} vs half-day Flow, pressure RMSE {cells['pressure']['rmse']:.6g} bar, SEA RMSE {cells['sea']['rmse']:.6g}, peak BHP error {max(data['max_bhp_error_bar'].values()):.5g} bar",
            data["relative_final"],
        )
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        for name in ("source_sha256", "restart_sha256"):
            if result[name] != original[name]:
                raise ValueError("Mismatched comparison sources")
        for mode in MODES:
            check_stats(result[mode], original[mode], mode)
    for key in ("pressure", "sea", "sw", "sg"):
        a = result["adaptive"]["day_360"][key]["rmse"]
        b = result["newton"]["day_360"][key]["rmse"]
        if not 0 <= a < b:
            raise ValueError(
                f"Adaptive {key} did not improve against the fine reference"
            )
    check(
        result["adaptive"]["relative_final"]["FTPTSEA"],
        0.1,
        "relative breakthrough error",
    )


if __name__ == "__main__":
    main()
