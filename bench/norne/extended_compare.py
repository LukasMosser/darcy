"""Compare the first seven Norne DATES with archived CPU Flow results."""

import math
from pathlib import Path

from bench.norne.fetch import DECK
from bench.norne.history_compare import compare as compare_cells

DAYS = (8, 25, 41, 56, 87, 115, 143)
ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / ".data/norne-143-flow"


def compare(path: Path, day: int) -> dict:
    """Validate active IDs against the original EGRID and compare one report."""
    seqnum = DAYS.index(day) + 1
    restart = REFERENCE / f"day-{DAYS[seqnum - 1]}" / Path(DECK).with_suffix(".UNRST")
    return compare_cells(path, restart, seqnum=seqnum, day=day)


def balance(run):
    """Recompute balance from the full accepted history, including gas injection."""
    rows = run["reports"]
    if len(rows) != run["accepted"] or not rows or rows[-1]["TIME"] != DAYS[-1]:
        raise ValueError("Incomplete accepted history")
    initial = run["initial"]
    if len(initial) != 3 or any(not math.isfinite(x) or x <= 0 for x in initial):
        raise ValueError("Invalid initial inventory")
    maxima = [0.0, 0.0, 0.0]
    previous = 0.0
    for row in rows:
        if not all(map(math.isfinite, row.values())):
            raise ValueError("Nonfinite Darcy report")
        if row["TIME"] <= previous or row["report"] is not (row["TIME"] in DAYS):
            raise ValueError("Incorrect Darcy timeline")
        previous = row["TIME"]
        for i, p in enumerate("OWG"):
            injection = row["FGIT"] if p == "G" else 0.0
            residual = row[f"F{p}IP"] + row[f"F{p}PT"] - injection - initial[i]
            maxima[i] = max(maxima[i], abs(residual) / initial[i])
    for error, stored in zip(maxima, run["inventory_error"], strict=True):
        if not math.isfinite(error) or not math.isclose(
            error, stored, rel_tol=1e-9, abs_tol=1e-14
        ):
            raise ValueError("Inconsistent relative component balance")
    return maxima


def compare_reports(run, flow) -> dict:
    """Compare end-of-interval values even when accepted substeps differ.

    Errors are Darcy minus Flow. Rate RMSEs use the absolute Flow peak for
    each vector, and pressure errors are absolute values in bar. D-2H does
    not exist until after the third report. C-4H injects after day eight.
    """
    maxima = balance(run)
    actual = [row for row in run["reports"] if row["report"]]
    reference = flow["reports"]
    for rows in (actual, reference):
        if [row["TIME"] for row in rows] != list(DAYS):
            raise ValueError("Expected seven matching report dates")
        if any(not math.isfinite(x) for row in rows for x in row.values()):
            raise ValueError("Nonfinite history vector")

    def diff(key, first=0):
        return [
            a[key] - b[key]
            for a, b in zip(actual[first:], reference[first:], strict=True)
        ]

    final = {k: diff(k)[-1] for k in ("FPR", "FOPT", "FGPT", "FWPT", "FGIT")}
    rates = {}
    for key in ("FOPR", "FWPR", "FGPR", "FGIR"):
        peak = max(abs(r[key]) for r in reference)
        if peak <= 0:
            raise ValueError(f"Expected positive Flow peak for {key}")
        rates[key] = math.hypot(*diff(key)) / math.sqrt(len(DAYS)) / peak
    wells = {}
    for name in ("C-4H", "B-2H", "D-1H", "D-2H"):
        key = "WBHP_" + name
        wells[key] = max(map(abs, diff(key, 3 if name == "D-2H" else 0)))
    return {
        "signed_final_errors": final,
        "peak_normalized_rate_rmse": rates,
        "max_fpr_error_bar": max(map(abs, diff("FPR"))),
        "max_wbhp_error_bar": wells,
        "max_inventory_error": maxima,
    }
