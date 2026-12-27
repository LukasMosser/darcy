"""Run or inspect the eleven complete schedules against the checked-in Flow summaries."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

if __package__:
    from .compare import ROOT as RESULTS
    from .compare import compare, history
else:
    from compare import ROOT as RESULTS
    from compare import compare, history


def check(deck, path, stats):
    case = deck.stem
    flow = RESULTS / "flow" / path.name
    ref = json.loads(flow.with_suffix(".json").read_text())
    if ref["deck_sha256"] != hashlib.sha256(deck.read_bytes()).hexdigest():
        raise ValueError(f"{case} differs from the reference deck")
    series = check_history(case, history(path), history(flow), stats)
    print(
        f"{case:<22} {stats['report_steps']:>3} reports  {len(series):>2} series  "
        f"max inventory error {max(map(abs, stats['inventory_error'])):.2e}"
    )


def check_history(case, candidate, reference, stats):
    """Apply the same checks to fresh FIELD exports and the archived runs."""
    if len(candidate["day"]) != stats["report_steps"]:
        raise ValueError(f"Missing reports in {case}")
    series = {r["series"]: r for r in compare(case, "flow", candidate, reference)}
    required = {"BPR_1", "BGSAT_1"} if case.endswith("_NOWELLS") else {"FOPR", "FGPR"}
    # All common field, pressure and block probes must survive the export.
    # Individual phase rates per well appear only in the reference.
    required.update(k for k in reference if k.startswith(("F", "B", "WBHP_")))
    if missing := required - series.keys():
        raise ValueError(f"Missing comparison fields for {case}: {sorted(missing)}")
    if not (
        0 <= stats["max_cnv"] <= 1e-4
        and 0 <= stats["max_balance"] <= 1e-7
        and len(stats["inventory_error"]) == 3
        and all(abs(x) < 1e-5 for x in stats["inventory_error"])
    ):
        raise ValueError(f"Component balance regression on {case}")
    blocks = {
        k.split("_", 1)[1]
        for k in candidate
        if k.startswith(("BPR_", "BGSAT_", "BOSAT_", "BWSAT_"))
    }
    for block in sorted(blocks):
        columns = [f"{p}_{block}" for p in ("BGSAT", "BOSAT", "BWSAT")]
        if missing := set(columns) - candidate.keys():
            raise ValueError(f"{case} missing saturation {sorted(missing)}")
        values = [candidate[k] for k in columns]
        for n, sat in enumerate(zip(*values, strict=True), 1):
            if min(sat) < -1e-8 or abs(sum(sat) - 1) > 1e-8:
                raise ValueError(
                    f"{case} invalid saturation at block {block} report {n}"
                )
    for key, r in series.items():
        bound = None
        if key in {"FOPR", "FGPR", "FWPR", "FGIR", "FWIR"}:
            bound = max(1e-3, r["reference_peak"] * (0.015 if key == "FWIR" else 0.005))
        elif key.startswith(("BPR_", "WBHP_")) or key == "FPR":
            bound = 60.0
            # RMSE alone can hide a transient at shut-in or a lost column
            # on a single date. SPE1 ACTNUM has the largest legacy peak.
            peak = 125 if case == "SPE1CASE2_ACTNUM" else 75
            if case.startswith("SPE3") and key == "WBHP_INJ":
                peak = 6
                if (
                    r["idle_reports"] != 60
                    or r["idle_bhp_rmse"] > 3.5
                    or r["active_bhp_rmse"] > 0.1
                ):
                    raise ValueError(
                        f"{case} idle or flowing injector pressure regression"
                    )
            if r["max_abs_error"] > peak:
                raise ValueError(
                    f"{case} {key} pressure peak on day {r['max_error_day']}"
                )
        elif key.startswith(("BWSAT_", "BGSAT_", "BOSAT_")):
            bound = 0.02
        elif key.startswith("BRS_"):
            bound = 1e-4
        elif key in {"FOPT", "FGPT", "FGIT", "FWPT", "FWIT"}:
            # SPE1 Darcy rates below 1e-4 STB/day accumulate even when
            # the reference water production is identically zero.
            floor = 0.2 if key == "FWPT" and r["zero_peak"] else 1e-3
            if abs(r["final_delta"]) > max(floor, abs(r["final_reference"]) * 0.005):
                raise ValueError(f"{case} {key} cumulative error {r['final_delta']}")
        if bound is not None and r["rmse"] > bound:
            raise ValueError(f"{case} {key} RMSE {r['rmse']} > {bound}")
    return series


def main():
    from fetch import fetch
    from local import BINARY, CASES, measure

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--candidate", type=Path, help="Check saved histories instead of re-running"
    )
    args = parser.parse_args()
    fetch()
    if args.candidate is None:
        subprocess.run(["cargo", "build", "--release", "--locked"], check=True)
        print(f"Checking {BINARY}")
    with tempfile.TemporaryDirectory() as tmp:
        for deck in CASES:
            csv = (args.candidate or Path(tmp)) / (deck.stem + ".csv")
            if args.candidate is None:
                stats = measure(deck, "--output", csv)
            else:
                data = json.loads(csv.with_suffix(".json").read_text())
                if data["deck_sha256"] != hashlib.sha256(deck.read_bytes()).hexdigest():
                    raise ValueError(f"Different candidate deck for {deck.stem}")
                stats = data["with_output"]
                stats = stats.get("darcy", stats)
            check(deck, csv, stats)


if __name__ == "__main__":
    main()
