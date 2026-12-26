"""Compare the native Rust day-zero state against the pinned Flow case.

Without --flow this checks field totals and compact reference digests from
the archived comparison. With --flow, compare every coefficient and cell,
including the scaled Pcow maximum, and regenerate the aggregate results.
"""

import argparse
import csv
import hashlib
import json
import math
import struct
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if __package__ in (None, ""):
    sys.path.insert(0, str(ROOT))

from bench.flow.run import arrays
from bench.norne.fetch import DECK, MANIFEST, inputs

RESULTS = ROOT / "results/norne"
SOURCE = ROOT / ".data/norne"
REFERENCE = ROOT / ".data/norne-flow"
NX, NY, NZ = 46, 112, 22
PLANE = NX * NY
FIELDS = {
    "DEPTH": "depth",
    "PORV": "pv",
    "EQLNUM": "eqlnum",
    "PRESSURE": "pressure",
    "SWAT": "sw",
    "SGAS": "sg",
    "RS": "rs",
    "RV": "rv",
    "PPCW": "pcow_max",
    "FIPOIL": "fipoil",
    "FIPGAS": "fipgas",
    "FIPWAT": "water",
}
# These series agree bitwise at restart precision in this comparison.
EXACT = ("EQLNUM", "DEPTH", "PRESSURE", "SWAT", "SGAS", "RS", "RV", "PPCW")
PACK = struct.Struct(">f").pack


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(values):
    h = hashlib.sha256()
    for b in values:
        h.update(b)
    return h.hexdigest()


def compare(actual, reference, keys):
    """All output numbers are unrounded doubles compared to Flow's stored REALs."""
    worst = relative = 0.0
    where = None
    errors = []
    mismatches = 0
    for a, b, key in zip(actual, reference, keys, strict=True):
        require(math.isfinite(a) and math.isfinite(b), f"nonfinite value at {key}")
        delta = abs(a - b)
        require(
            delta <= 1.2e-7 * abs(b),
            f"more than float32 rounding error at {key}: {a} vs {b}",
        )
        if delta > worst:
            worst, where = delta, key
        relative = max(relative, delta / abs(b) if b else 0.0)
        errors.append(delta)
        mismatches += PACK(a) != PACK(b)
    require(errors, "empty validation series")
    return {
        "n": len(errors),
        "rmse": math.hypot(*errors) / math.sqrt(len(errors)),
        "max_abs": worst,
        "max_relative": relative,
        "max_at_global": where,
        "float32_differences": mismatches,
    }


def check_totals(summary, saved):
    grid = saved["grid"]
    require(summary["dims"] == [NX, NY, NZ], "grid dimensions")
    for name in [
        "active_cells",
        "minpv_removed_cells",
        "positive_transmissibility_counts",
    ]:
        require(summary[name] == grid[name], name)
    require(
        abs(summary["minpv_removed_rm3"] - grid["minpv_removed_rm3"]) <= 0.5,
        "removed PV",
    )
    for name, ref in saved["initial_field"].items():
        value = (
            summary["reference_pore_volume_rm3"]
            if name == "reference_pore_volume_rm3"
            else summary["initial_field"][name]
        )
        require(
            abs(value - ref) <= (0.05 if name.endswith("_bara") else 0.5),
            f"{name}: {value} vs {ref}",
        )


def load_cells(file):
    columns = defaultdict(list)
    ids = []
    with file.open() as stream:
        for row in csv.DictReader(stream):
            g = int(row.pop("global"))
            require(
                0 <= g < PLANE * NZ and (not ids or g > ids[-1]), "invalid active order"
            )
            ids.append(g)
            values = {k: float(v) for k, v in row.items()}
            require(all(map(math.isfinite, values.values())), f"invalid cell {g}")
            values["fipoil"] = values["oil"] + values["vaporized_oil"]
            values["fipgas"] = values["free_gas"] + values["dissolved_gas"]
            require(
                min(values["sg"], values["sw"]) >= 0
                and values["sg"] + values["sw"] <= 1 + 1e-12,
                f"saturation at {g}",
            )
            for key, field in FIELDS.items():
                columns[key].append(values[field])
    return ids, columns


def insert(graph, a, b, trans):
    key = (min(a, b), max(a, b))
    require(
        a != b and math.isfinite(trans) and trans > 0 and key not in graph,
        f"bad connection {a} {b}",
    )
    graph[key] = trans


def load_edges(file, ids):
    active = set(ids)
    graph = {}
    with file.open() as stream:
        for row in csv.DictReader(stream):
            a, b, axis = (int(row[k]) for k in ("a", "b", "axis"))
            require(
                a in active and b in active and 0 <= axis <= 2, "edge endpoint or axis"
            )
            step = (1, NX, 0)[axis]
            require(
                b % PLANE - a % PLANE == step and (axis != 2 or b > a),
                "incorrect face direction",
            )
            insert(graph, a, b, float(row["trans"]))
    return graph


def flow_edges(egrid, init, ids):
    """TRANZ addresses the next active layer. NNC endpoints are one-based."""
    graph = {}
    mask = egrid["ACTNUM"]
    for name, stride in (("TRANX", 1), ("TRANY", NX), ("TRANZ", PLANE)):
        for a, t in zip(ids, init[name], strict=True):
            if t == 0:
                continue
            b = a + stride
            if name == "TRANZ":
                while b < len(mask) and not mask[b]:
                    b += stride
            require(b < len(mask) and mask[b], "inactive Flow neighbor")
            insert(graph, a, b, t)
    for a, b, t in zip(egrid["NNC1"], egrid["NNC2"], init["TRANNNC"], strict=True):
        insert(graph, a - 1, b - 1, t)
    return graph


def group(edge):
    a, b = edge
    if (b - a) % PLANE == 0:
        return "TRANZ"
    if b - a == 1:
        return "TRANX"
    if b - a == NX:
        return "TRANY"
    return "TRANNNC"


def check_reference(ids, columns, edges):
    meta = json.loads((RESULTS / "flow.json").read_text())
    require(meta["manifest_sha256"] == MANIFEST, "inconsistent deck manifest")

    def load(suffix):
        path = (REFERENCE / DECK).with_suffix("." + suffix)
        require(
            hashlib.sha256(path.read_bytes()).hexdigest()
            == meta["binary_sha256"][suffix],
            f"changed {suffix}",
        )
        return dict(arrays(path))

    egrid, init, rst = map(load, ("EGRID", "INIT", "UNRST"))
    require(rst["SEQNUM"] == (0,) and rst["DOUBHEAD"][0] == 0, "not a day-zero restart")
    require(
        ids == [i for i, v in enumerate(egrid["ACTNUM"]) if v], "active cell IDs differ"
    )
    ref = {**init, **rst, "PORV": [init["PORV"][g] for g in ids]}
    metrics = {k: compare(columns[k], ref[k], ids) for k in FIELDS}
    ref_edges = flow_edges(egrid, init, ids)
    require(edges.keys() == ref_edges.keys(), "connection graphs differ")
    by_type = defaultdict(list)
    for pair in sorted(ref_edges):
        by_type[group(pair)].append(pair)
    for name, pairs in by_type.items():
        metrics[name] = compare(
            (edges[k] for k in pairs), (ref_edges[k] for k in pairs), pairs
        )
    regions = []
    for region in sorted(set(ref["EQLNUM"])):
        rows = [i for i, r in enumerate(ref["EQLNUM"]) if r == region]
        row = {"eqlnum": region, "cells": len(rows)}
        for field in ("PORV", "FIPOIL", "FIPGAS", "FIPWAT"):
            actual = math.fsum(columns[field][i] for i in rows)
            target = math.fsum(ref[field][i] for i in rows)
            row[field] = {
                "darcy": actual,
                "flow": target,
                "difference": actual - target,
            }
        regions.append(row)
    return metrics, hashes(ref, ref_edges), regions


def hashes(columns, edges):
    out = {k: digest(map(PACK, columns[k])) for k in EXACT}
    out["pairs"] = digest(struct.pack(">II", a, b) for a, b in sorted(edges))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--flow",
        action="store_true",
        help="read full local Flow binaries and update results",
    )
    p.add_argument("--binary", type=Path, default=ROOT / "target/release/darcy-init")
    args = p.parse_args()
    for name, sha in inputs().items():
        require(
            hashlib.sha256((SOURCE / name).read_bytes()).hexdigest() == sha,
            f"changed input {name}",
        )
    with tempfile.TemporaryDirectory() as tmp:
        cells, graph = Path(tmp) / "cells.csv", Path(tmp) / "edges.csv"
        summary = json.loads(
            subprocess.check_output(
                [args.binary, SOURCE / DECK, "--cells", cells, "--connections", graph]
            )
        )
        ids, columns = load_cells(cells)
        edges = load_edges(graph, ids)
    saved = json.loads((ROOT / "results/model1/norne.json").read_text())
    check_totals(summary, saved)
    mask = bytearray(PLANE * NZ)
    for i in ids:
        mask[i] = 1
    require(
        hashlib.sha256(mask).hexdigest() == saved["grid"]["actnum_uint8_sha256"],
        "active mask",
    )
    require(len(edges) == summary["connections"], "edge count mismatch")
    report = RESULTS / "comparison.json"
    if args.flow:
        metrics, expected, regions = check_reference(ids, columns, edges)
    else:
        saved_report = json.loads(report.read_text())
        require(saved_report["manifest_sha256"] == MANIFEST, "case changed")
        expected = saved_report["flow_sha256"]
    actual = hashes(columns, edges)
    for key in actual:
        require(actual[key] == expected.get(key), f"{key} digest differs from Flow")
    if args.flow:
        result = {
            "case": DECK,
            "manifest_sha256": MANIFEST,
            "darcy": summary,
            "flow_sha256": expected,
            "errors": metrics,
            "regions": regions,
        }
        report.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(f"Checked {len(metrics)} numerical series against binary Flow output.")
    print(
        f"Matched {len(ids):,} cells, {len(edges):,} pairs, {len(EXACT)} field digests and field totals."
    )


if __name__ == "__main__":
    main()
