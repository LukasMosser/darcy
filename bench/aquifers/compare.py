"""Build matched FIELD decks and check Darcy and Flow histories offline."""

import argparse
import csv
import hashlib
import json
import math
import re
import struct
import subprocess
import tempfile
from pathlib import Path

OUT = Path("results/aquifers")
OPTIONS = ["--cnv", "1e-12", "--balance", "1e-12"]
FLOW_OPTIONS = [
    "--threads-per-process=1",
    "--solver-max-time-step-in-days=1",
    "--tolerance-cnv=1e-10",
    "--tolerance-cnv-relaxed=1e-10",
    "--tolerance-mb=1e-10",
    "--tolerance-mb-relaxed=1e-10",
]
VECTORS = ("BPR", "AAQP", "AAQR", "AAQT")
UNITS = {
    "BPR": [1, "PSIA"],
    "AAQP": [1, "PSIA"],
    "AAQR": [1, "STB/DAY"],
    "AAQT": [1, "STB"],
    "TIME": [0, "DAYS"],
    "FWIP": [0, "STB"],
}


def decks():
    base = Path("tests/aquifer.DATA").read_text()
    # Flow expects keyword names on separate lines. Use daily reports so
    # both engines take the same steps for the pressure dependent source.
    base = re.sub(r"(?m)^([A-Z]+) (.+)$", r"\1\n \2", base)
    base = base.replace("RUNSPEC\n", "RUNSPEC\nSTART\n 1 JAN 2000 /\nUNIFOUT\n")
    base = base.replace("FIELD\n", "FIELD\nTABDIMS\n /\n")
    # Flow requires decreasing oil volume factors, even at zero oil saturation.
    base = base.replace("PVDO\n 100 1 1 4000 1 1 /", "PVDO\n 100 1.1 1 4000 1 1 /")
    base = base.replace("SUMMARY\n", "SUMMARY\nBPR\n 1 1 1 /\n/\nFWIP\n")
    base = base.replace(" 1 2 3 /", " 6*1 /")
    flux = base.replace("AQUFETP\n 1 5000 2200 1E6 1E-4 0.8 /", "AQUFLUX\n 1 0.02 /")
    if flux == base or "6*1 /" not in base:
        raise ValueError("Unexpected tests/aquifer.DATA")
    return {"FETP": base.encode(), "FLUX": flux.encode()}


def run(binary, name, deck):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, name + ".DATA")
        path.write_bytes(deck)
        result = subprocess.run(
            [binary, path, *OPTIONS],
            text=True,
            capture_output=True,
            check=True,
            timeout=10,
        )
    stats = json.loads(result.stderr.splitlines()[-1])
    rows = []
    for r in csv.DictReader(result.stdout.splitlines()):
        row = {k: float(r[k + "_1"]) for k in VECTORS}
        row["TIME"] = float(r["day"])
        rows.append(row)
    return {
        "deck_sha256": hashlib.sha256(deck).hexdigest(),
        "counters": {k: v for k, v in stats.items() if not k.endswith("_s")},
        "reports": rows,
    }


def compare(darcy, flow):
    if (
        not flow["package"].startswith("2024.10")
        or flow["options"] != FLOW_OPTIONS
        or darcy["options"] != OPTIONS
    ):
        raise ValueError("Unexpected software or tolerances")
    errors = {}
    for name, content in decks().items():
        d, f = darcy["cases"][name], flow["cases"][name]
        digest = hashlib.sha256(content).hexdigest()
        if d["deck_sha256"] != digest or f["deck_sha256"] != digest:
            raise ValueError(f"{name} deck mismatch")
        if f["vectors"] != UNITS:
            raise ValueError(f"{name} unexpected Flow units or indices")
        stats = d["counters"]
        if (
            stats["accepted_steps"] != 6
            or stats["rejected_steps"]
            or f["steps"] != 6
            or stats["active_cells"] != 1
            or stats["report_steps"] != 6
            or not 0 <= stats["max_cnv"] <= 1e-12
            or not 0 <= stats["max_balance"] <= 1e-12
            or not abs(stats["inventory_error"][1]) < 1e-10
        ):
            raise ValueError(f"{name} work or material balance mismatch")
        a, b = d["reports"], f["reports"]
        for history in (a, b):
            if [r["TIME"] for r in history] != list(range(1, 7)) or not all(
                math.isfinite(x) for row in history for x in row.values()
            ):
                raise ValueError(f"{name} invalid reports")
        # The baseline contains exactly 10,000 STB of water with unit Bw.
        if any(abs(y["FWIP"] - 10000.0 - y["AAQT"]) > 0.001 for y in b):
            raise ValueError(f"{name} inconsistent water inventory in Flow")
        for k in VECTORS:
            for x, y in zip(a, b, strict=True):
                # UNSMRY stores PARAMS as REAL. Compare the exported numbers
                # at that precision, retaining unrounded differences below.
                if struct.unpack(">f", struct.pack(">f", x[k]))[0] != y[k]:
                    raise ValueError(f"{name} {k} differs at day {x['TIME']}")
            errors[name, k] = max(abs(x[k] - y[k]) for x, y in zip(a, b, strict=True))
    return errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = OUT / "darcy.json"
    if args.binary:
        darcy = {
            "binary_sha256": hashlib.sha256(args.binary.read_bytes()).hexdigest(),
            "options": OPTIONS,
            "cases": {
                name: run(args.binary, name, deck) for name, deck in decks().items()
            },
        }
    elif args.write:
        parser.error("--write requires --binary")
    else:
        darcy = json.loads(path.read_text())
    flow = json.loads((OUT / "flow.json").read_text())
    for (name, vector), peak in compare(darcy, flow).items():
        print(f"{name} {vector} max abs {peak:.8g} {UNITS[vector][1]}")
    if args.write:
        path.write_text(json.dumps(darcy, indent=2) + "\n")
