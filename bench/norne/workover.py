"""Controlled Norne sensitivity at a common pressure reference after recompletion."""

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"
DATUM = 2675.734


def at_connection(raw):
    """Specify the reference depth once, after the replacement COMPDAT."""
    marker = b"'C-4H'   11   35   16   16      'OPEN'"
    if raw.count(marker) != 1:
        raise ValueError("unexpected C-4H workover")
    pos = raw.index(b"\nWCONHIST", raw.index(marker))
    record = f"\nWELSPECS\n 'C-4H' 'MANI-C' 11 35 {DATUM} 'OIL' 7* /\n/\n".encode()
    if record in raw:
        raise ValueError("duplicate reference change")
    return raw[:pos] + record + raw[pos:]


def prepare():
    import shutil

    dst = Path(".data/norne-workover")
    shutil.copytree(".data/norne", dst, dirs_exist_ok=True)
    path = dst / SCHEDULE
    path.write_bytes(at_connection(path.read_bytes()))


def collect(source, case):
    from bench.norne import crossflow, datum

    folder = (
        ROOT
        / ".data"
        / (
            "norne-workover-flow-refined"
            if case == "workover"
            else "norne-datum-flow-refined"
        )
    )
    path = folder / "NORNE_ATW2013.UNRST"
    flow = json.loads((folder / "timing.json").read_text())
    summary = datum.pressure.flow_rows(folder)
    targets = [
        float(t)
        for t in crossflow.GRIDS["refined"].read_text().split()
        if float(t) <= 421
    ]
    if flow["exit"] or [r["TIME"] for r in summary] != targets:
        raise ValueError("reference endpoints changed")
    flow["binary_sha256"] = {
        ext: datum.fc.sha(path.with_suffix("." + ext))
        for ext in ("UNRST", "UNSMRY", "SMSPEC")
    }
    raw = ROOT / ".data" / f"{case}-tight.json"
    darcy = json.loads(raw.read_text())
    rows = darcy.pop("reports")
    darcy.pop("completions", None)
    if (
        [row["TIME"] for row in rows] != targets
        or sum(r["report"] for r in rows) != 32
        or darcy["gpu_assemblies"]
        or darcy["active"] != 44431
        or darcy["accepted"] != len(targets)
        or not darcy["max_balance"] <= 1e-9
        or not darcy["max_cnv"] <= 1e-4
        or not all(abs(v) <= 1e-7 for v in darcy["inventory_error"])
    ):
        raise ValueError("Darcy replay or conservation regression")
    darcy.update(
        raw_sha256=datum.fc.sha(raw), source_sha256=datum.pressure.source_digest(source)
    )
    history = {r["TIME"]: r for r in rows}
    readings = []
    for f in summary:
        day = f["TIME"]
        if day <= 414:
            continue
        r = history[day]
        if any(
            abs(s[key + "_C-4H"]) > 1e-6 for key in datum.fc.WELL[1:] for s in [f, r]
        ):
            raise ValueError("flowing at surface")
        (top,) = [
            p
            for p in r["completions"]
            if p["well"] == "C-4H" and p["ijk"] == [11, 35, 16]
        ]
        readings.append([day, f["WBHP_C-4H"], r["WBHP_C-4H"], top["pressure_bara"]])
    samples = [
        datum.align(datum.flow_sample(s), history[s["DOUBHEAD"][0]])
        for s in datum.restart_reports(path)
    ]
    return {"darcy": darcy, "flow": flow, "readings": readings, "samples": samples}


def verify(data):
    from bench.norne import datum

    result = {}
    before, after = data["original"], data["workover"]
    if (
        before["darcy"]["source_sha256"] != after["darcy"]["source_sha256"]
        or before["flow"]["command"] != after["flow"]["command"]
        or before["flow"]["input_sha256"][SCHEDULE]
        == after["flow"]["input_sha256"][SCHEDULE]
    ):
        raise ValueError("inconsistent pair")
    for name, run in data.items():
        readings = run["readings"]
        if [r[0] for r in readings] != [414 + i / 4 for i in range(1, 29)]:
            raise ValueError("incomplete week")
        if [r["day"] for r in run["samples"]] != list(datum.DAYS):
            raise ValueError("missing connection sample")
        errors = []
        for day, f, d, top in readings:
            if not all(math.isfinite(p) and p > 0 for p in [f, d, top]):
                raise ValueError("invalid pressure")
            if name == "workover" and abs(top - d) > 0.0001:
                raise ValueError("nonzero head at first connection")
            errors.append(d - f)
        for s in run["samples"]:
            conns = s["connections"]
            (reading,) = [r for r in readings if r[0] == s["day"]]
            if len(conns) != 5 or {tuple(c["ijk"]) for c in conns} != datum.CONNECTIONS:
                raise ValueError("wrong workover geometry")
            if (
                not abs(s["datum_m"] - (DATUM if name == "workover" else 2542.873))
                < 0.001
            ):
                raise ValueError("wrong reference depth")
            for i, model in enumerate(("flow", "darcy"), 1):
                if not abs(reading[i] - s[model + "_bhp_bar"]) < 1e-4:
                    raise ValueError("restart and summary disagree")
                rates = [c[model + "_gas_sm3_d"] for c in conns]
                if not (min(rates) < 0 < max(rates) and abs(math.fsum(rates)) < 0.12):
                    raise ValueError("crossflow imbalance")
                top = min(conns, key=lambda c: c["depth_m"])
                if (
                    name == "workover"
                    and not abs(top[model + "_bar"] - reading[i]) < 1e-4
                ):
                    raise ValueError("reference depth misalignment")
            if not all(abs(c["flow_bar"] - c["darcy_bar"]) < 0.01 for c in conns):
                raise ValueError("connection pressure regression")
        result[name] = {
            "peak_bar": max(map(abs, errors)),
            "rmse_bar": math.sqrt(math.fsum(e * e for e in errors) / len(errors)),
        }
    if result["workover"]["peak_bar"] >= 0.01:
        raise ValueError("common-datum pressure regression")
    result["peak_change_at_top_bar"] = max(
        abs(a[3] - b[3])
        for a, b in zip(before["readings"], after["readings"], strict=True)
    )
    if result["peak_change_at_top_bar"] >= 0.01:
        raise ValueError("unintended impact on completion pressure")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--collect", type=Path, metavar="SOURCE")
    args = parser.parse_args()
    if args.prepare:
        prepare()
        return
    path = ROOT / "results/norne/datum/workover.json"
    if args.collect:
        data = {case: collect(args.collect, case) for case in ["original", "workover"]}
        archive = {"runs": data, "comparison": verify(data)}
        path.write_text(json.dumps(archive, indent=2, allow_nan=False) + "\n")
    archive = json.loads(path.read_text())
    if verify(archive["runs"]) != archive["comparison"]:
        raise ValueError("stale workover comparison")
    print(archive["comparison"])


if __name__ == "__main__":
    main()
