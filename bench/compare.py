"""Compare report-step CSV histories on identical timelines using only Python 3.10+."""
import argparse
import csv
from decimal import Decimal, InvalidOperation
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1] / "results"
REFERENCES = {"flow": "OPM Flow", "jutul": "JutulDarcy"}
TOTALS = ("FOPT", "FGPT", "FWPT", "FGIT", "FWIT", "FOIT")


def history(path):
    """Validate whole records, including columns with no counterpart."""
    with path.open(newline="") as stream:
        rows = csv.reader(stream, strict=True)
        keys = next(rows, [])
        if "day" not in keys or len(set(keys)) != len(keys) or "" in keys:
            raise ValueError(f"{path} needs unique, nonempty columns including day")
        data = {k: [] for k in keys}
        for line, row in enumerate(rows, start=2):
            if len(row) != len(keys):
                raise ValueError(f"{path} line {line} has {len(row)} values for {len(keys)} columns")
            for k, s in zip(keys, row):
                try:
                    x = Decimal(s) if k == "day" else float(s)
                except (ValueError, InvalidOperation) as err:
                    raise ValueError(f"{path} line {line}, {k} is not numeric") from err
                if not math.isfinite(x):
                    raise ValueError(f"{path} line {line}, {k} must be finite")
                if k == "day" and data[k] and x <= data[k][-1]:
                    raise ValueError(f"{path} line {line} has a repeated or decreasing day")
                data[k].append(x)
        if not data["day"]:
            raise ValueError(f"{path} has no reports")
        return data


def unit(key):
    if key == "FPR" or key.startswith(("WBHP_", "BPR_")):
        return "psia"
    if key.startswith(("BWSAT_", "BGSAT_", "BOSAT_")):
        return "fraction"
    if key == "FGOR" or key.startswith("BRS_"):
        return "Mscf/STB"
    if re.match(r"[FW][OGW][PI][RT]", key):
        return ("Mscf" if key[1] == "G" else "STB") + ("/d" if key[-1] == "R" else "")
    return "deck units"


def same_day(case, a, b):
    if a == b:
        return True
    if case != "SPE3CASE2":
        return False
    # Flow reports fractional TSTEPs to whole seconds and writes float32
    # TIME. The first SPE3CASE2 dates differ by more than one float32 ULP.
    ulp = 2.0 ** (math.frexp(max(abs(float(a)), abs(float(b))))[1] - 24)
    return abs(float(a - b)) <= max(1 / 86400, ulp)


def rms(values):
    return math.hypot(*values) / math.sqrt(len(values)) if values else None


def compare(case, ref, candidate, reference, notes=""):
    days = candidate["day"]
    if len(days) != len(reference["day"]):
        raise ValueError(f"{case} has {len(days)} reports, {ref} has {len(reference['day'])}")
    for i, (d, r) in enumerate(zip(days, reference["day"]), start=1):
        if not same_day(case, d, r):
            raise ValueError(f"{case} report {i} is on day {d}, {ref} has day {r}")
    common = sorted(k for k in candidate.keys() & reference.keys()
                    if k.startswith(("F", "WBHP_", "BPR_", "BWSAT_", "BGSAT_", "BOSAT_", "BRS_",
                                     "WOPR_", "WGPR_", "WWPR_", "WOIR_", "WGIR_", "WWIR_")))
    if not common:
        raise ValueError(f"{case} has no comparable series with {ref}")
    for k in common:
        a, b = candidate[k], reference[k]
        errors = [x - y for x, y in zip(a, b)]
        peak = max(map(abs, b))
        worst = max(range(len(days)), key=lambda i: abs(errors[i]))
        rmse = rms(errors)
        idle_count = active_rmse = idle_rmse = None
        # Each SPE3 deck has one producer and one injector. Keep all dates in
        # the main metric, but distinguish BHP during zero-rate control.
        rate = {"WBHP_INJ": "FGIR", "WBHP_PROD": "FGPR"}.get(k)
        if case.startswith("SPE3CASE") and rate in reference:
            pairs = list(zip(reference[rate], errors))
            idle = [err for q, err in pairs if q == 0]
            idle_count = len(idle)
            idle_rmse = rms(idle)
            active_rmse = rms([err for q, err in pairs if q != 0])
        ratio = rmse / peak if peak else None
        pct = 100 * (errors[-1] / abs(b[-1])) if k in TOTALS and b[-1] else None
        if not all(math.isfinite(x) for x in (rmse, ratio, pct) if x is not None):
            raise ValueError(f"Overflow computing {case} {ref} {k}")
        yield dict(case=case, reference=ref, series=k, unit=unit(k), reports=len(days),
                   reference_peak=peak, zero_peak=peak == 0, rmse=rmse, rmse_over_peak=ratio,
                   max_abs_error=abs(errors[worst]), max_error_day=days[worst],
                   final_candidate=a[-1], final_reference=b[-1], final_delta=errors[-1],
                   final_total_error_pct=pct, idle_reports=idle_count, active_bhp_rmse=active_rmse,
                   idle_bhp_rmse=idle_rmse, notes=notes)


def collect(candidate, refs):
    groups, missing = {}, []
    paths = sorted(candidate.glob("*.csv")) if candidate.is_dir() else [candidate]
    if not paths:
        raise ValueError(f"No candidate CSV files in {candidate}")
    for path in paths:
        case = path.stem
        data = history(path)
        for ref, folder in refs.items():
            src = folder / path.name
            if not src.is_file():
                missing.append(f"{case} ({REFERENCES[ref]})")
                continue
            metadata = src.with_suffix(".json")
            skipped = json.loads(metadata.read_text()).get("unsupported_keywords", []) if metadata.exists() else []
            notes = [f"{k} ignored" for k in skipped]
            if ref == "jutul" and case == "SPE9":
                notes.append("interpolated TOPS")
            groups[case, ref] = {r["series"]: r for r in compare(
                case, ref, data, history(src), ", ".join(notes))}
        if not any((case, ref) in groups for ref in refs):
            raise ValueError(f"No reference CSV for {case}")
    return groups, missing


def number(x):
    return "—" if x is None else f"{x:.5g}"


def markdown(groups, missing):
    out = ["# Black-oil accuracy by report date", "",
           "Each row compares the candidate with one simulator on the same deck. "
           "Each matched report date has equal weight. "
           "The [full CSV](accuracy.csv) includes absolute errors, the day of the largest error "
           "and final values for every shared series.", ""]
    if missing:
        out += ["Missing references include " + ", ".join(missing) + ".", ""]
    if any(case == "SPE3CASE2" for case, ref in groups):
        out += ["Report days must match exactly except for SPE3CASE2. Its fractional dates "
                "allow one second or one float32 spacing in elapsed days, whichever is larger.", ""]
    notes = {r["notes"] for group in groups.values() for r in group.values()}
    if any("DRSDT" in n for n in notes):
        out += ["**DRSDT changes the physics.** JutulDarcy ignores the limit on gas redissolution "
                "in SPE1CASE1. Treat that comparison as a diagnostic.", ""]
    if any("interpolated TOPS" in n for n in notes):
        out += ["**SPE9 uses different grid interpretations.** JutulDarcy interpolates TOPS at grid "
                "nodes and ignores TUNING. Flow creates horizontal faces at the specified depth "
                "in each column. See the [reference notes](../bench/JUTUL.md).", ""]
    out += ["## Rate and state errors", "",
            "Rate errors are RMSE divided by the maximum absolute reference rate, shown as percentages. "
            "Pressure and saturation columns show the largest individual series RMSE in each group. "
            "A dash means the series is absent. For zero reference peaks the rate columns show "
            "absolute RMSE in STB/d for liquids or Mscf/d for gas.", "",
            "| Deck | Reference | Days sampled | Oil out | Gas out | Water out | Gas in | Water in "
            "| Well pressure (psi) | Field or cell pressure (psi) | Saturation (fraction) |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    totals = ["## Final cumulative errors", "",
              "Signed percentages use the candidate minus the reference, divided by the absolute "
              "reference total. For zero denominators the table shows the signed difference "
              "in STB or Mscf.", "",
              "| Deck | Reference | Oil out | Gas out | Water out | Gas in | Water in |",
              "|---|---|---:|---:|---:|---:|---:|"]
    wells = []
    details = ["## Individual series", "",
               "The normalized column uses the same reference peak as the rate table. "
               "A dash indicates a zero denominator. Δ is the signed final difference.", ""]
    for (case, ref), group in groups.items():
        first = next(iter(group.values()))
        label = REFERENCES[ref] + (" (diagnostic)" if "DRSDT" in first["notes"] else "")
        head = [case, label]

        def rate(name):
            if name not in group:
                return "—"
            r = group[name]
            if r["zero_peak"]:
                return f"{number(r['rmse'])} abs"
            return f"{100*r['rmse_over_peak']:.3g}%"

        def total(name):
            if name not in group:
                return "—"
            r = group[name]
            pct = r["final_total_error_pct"]
            return f"{number(r['final_delta'])} {r['unit']}" if pct is None else f"{pct:+.3g}%"

        def worst(prefix):
            return number(max((v["rmse"] for k, v in group.items() if k.startswith(prefix)), default=None))

        rates = [rate(k) for k in ("FOPR", "FGPR", "FWPR", "FGIR", "FWIR")]
        states = [worst("WBHP_"), worst(("FPR", "BPR_")), worst(("BGSAT_", "BWSAT_", "BOSAT_"))]
        out.append("| " + " | ".join(head + [str(first["reports"])] + rates + states) + " |")
        totals.append("| " + " | ".join(head + [total(k) for k in TOTALS[:5]]) + " |")
        details += [f"<details><summary>{case} · {label}</summary>", "",
                    "| Series | Units | RMSE | RMSE / peak | Max abs. | Day | Final Δ |",
                    "|---|---|---:|---:|---:|---:|---:|"]
        for k, r in group.items():
            if r["idle_reports"] is not None:
                name = "Injector" if k == "WBHP_INJ" else "Producer"
                n = r["idle_reports"]
                wells.append(f"| {case} | {label} | {name} | {r['reports'] - n} "
                             f"| {number(r['active_bhp_rmse'])} | {n} | {number(r['idle_bhp_rmse'])} |")
            normalized = "—" if r["zero_peak"] else f"{100*r['rmse_over_peak']:.4g}%"
            details.append(f"| {k} | {r['unit']} | {number(r['rmse'])} | {normalized} "
                           f"| {number(r['max_abs_error'])} | {r['max_error_day']:g} "
                           f"| {number(r['final_delta'])} |")
        details += ["", "</details>", ""]
    if wells:
        totals += ["", "## SPE3 flowing and idle well pressures", "",
                   "The summary above retains all reports, including the interval when injection is disabled. "
                   "Here the reference gas rate determines whether each well is flowing. "
                   "JutulDarcy retains the last flowing injector pressure while Flow continues to update it.", "",
                   "| Deck | Reference | Well | Flowing reports | RMSE (psi) | Idle reports | RMSE (psi) |",
                   "|---|---|---|---:|---:|---:|---:|"] + wells
    return "\n".join(out + [""] + totals + [""] + details)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--candidate", type=Path, default=ROOT / "darcy", help="CSV directory or one deck CSV")
    for ref in REFERENCES:
        p.add_argument("--" + ref, type=Path, default=ROOT / ref, help=f"{REFERENCES[ref]} directory")
    p.add_argument("--output", type=Path, default=ROOT, help="directory for accuracy.md and accuracy.csv")
    args = p.parse_args()
    try:
        groups, missing = collect(args.candidate, {k: getattr(args, k) for k in REFERENCES})
        report = markdown(groups, missing)
        rows = [row for group in groups.values() for row in group.values()]
        args.output.mkdir(parents=True, exist_ok=True)
        with (args.output / "accuracy.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        (args.output / "accuracy.md").write_text(report, encoding="utf-8")
    except (OSError, ValueError, csv.Error) as err:
        p.error(str(err))
    print(f"Compared {len(rows)} series across {len(groups)} case/reference pairs in {args.output}")
    for name in missing:
        print(f"Missing reference for {name}")


if __name__ == "__main__":
    main()
