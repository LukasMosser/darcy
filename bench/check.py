"""Run or inspect the eleven complete schedules against the checked-in Flow summaries."""
import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

from compare import ROOT as RESULTS, compare, history
from fetch import fetch
from local import BINARY, CASES, measure


def check(deck, path, stats):
    case = deck.stem
    flow = RESULTS / "flow" / path.name
    ref = json.loads(flow.with_suffix(".json").read_text())
    if ref["deck_sha256"] != hashlib.sha256(deck.read_bytes()).hexdigest():
        raise ValueError(f"{case} differs from the reference deck")
    candidate = history(path)
    if len(candidate["day"]) != stats["report_steps"]:
        raise ValueError(f"Missing reports in {case}")
    series = {r["series"]: r for r in compare(case, "flow", candidate, history(flow))}
    required = {"BPR_1", "BGSAT_1"} if case.endswith("_NOWELLS") else {"FOPR", "FGPR"}
    if not required <= series.keys():
        raise ValueError(f"Missing comparison fields for {case}")
    if not (stats["max_cnv"] <= 1e-4 and stats["max_balance"] <= 1e-7
            and all(abs(x) < 1e-5 for x in stats["inventory_error"])):
        raise ValueError(f"Component balance regression on {case}")
    for key, r in series.items():
        bound = None
        if key in {"FOPR", "FGPR", "FWPR", "FGIR", "FWIR"}:
            bound = max(1e-3, r["reference_peak"] * (0.015 if key == "FWIR" else 0.005))
        elif key.startswith(("BPR_", "WBHP_")) or key == "FPR":
            bound = 60.0
        elif key.startswith(("BWSAT_", "BGSAT_", "BOSAT_")):
            bound = 0.02
        elif key in {"FOPT", "FGPT", "FGIT"}:
            if abs(r["final_delta"]) > max(1e-3, abs(r["final_reference"]) * 0.005):
                raise ValueError(f"{case} {key} cumulative error {r['final_delta']}")
        if bound is not None and r["rmse"] > bound:
            raise ValueError(f"{case} {key} RMSE {r['rmse']} > {bound}")
    print(f"{case:<22} {stats['report_steps']:>3} reports  {len(series):>2} series  "
          f"max inventory error {max(map(abs, stats['inventory_error'])):.2e}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", type=Path, help="Check saved histories instead of re-running")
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
