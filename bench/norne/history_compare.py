"""Compare active cells at a Norne history date in global cell order."""

import csv
import math
from pathlib import Path

from bench.flow.run import arrays

FIELDS = {"pressure": "PRESSURE", "sw": "SWAT", "sg": "SGAS", "rs": "RS", "rv": "RV"}


def _reference(path, seqnum, day, fields=FIELDS):
    # Individual report or refined run subdirectories share the parent EGRID.
    grid = path.with_suffix(".EGRID")
    if not grid.is_file():
        grid = grid.parent.parent / grid.name
    masks = [values for key, values in arrays(grid) if key == "ACTNUM"]
    if len(masks) != 1 or not set(masks[0]) <= {0, 1}:
        raise ValueError("Expected one binary ACTNUM mask")
    active = [i for i, bit in enumerate(masks[0]) if bit]
    if not active:
        raise ValueError("Empty ACTNUM mask")

    data = {}
    required = {"SEQNUM", "DOUBHEAD", *fields.values()}
    for key, values in arrays(path):
        if key in required:
            if key in data:
                raise ValueError(
                    f"Repeated {key}. Isolate the day-{day} restart before comparing."
                )
            data[key] = values
    if missing := required - data.keys():
        raise ValueError(f"Missing restart fields {sorted(missing)}")
    if (
        data["SEQNUM"] != (seqnum,)
        or not data["DOUBHEAD"]
        or data["DOUBHEAD"][0] != day
    ):
        raise ValueError(f"Expected restart number {seqnum} at day {day}")
    for key in fields.values():
        if len(data[key]) != len(active) or not all(map(math.isfinite, data[key])):
            raise ValueError(f"Invalid active cell array {key}")
    return active, data


def compare(
    csv_path: Path,
    flow_unrst: Path,
    *,
    seqnum: int = 1,
    day: int = 8,
    sea: bool = False,
) -> dict:
    """Return cellwise errors in bar, saturation fractions and metric solution ratios.

    Global IDs are zero based, including in the error locations. CSV order is arbitrary.
    In addition to all-cell statistics, report Rs where Flow oil saturation exceeds 1e-5,
    and Rv where Flow gas saturation exceeds 1e-5. Empty selections have null errors.
    """
    fields = {**FIELDS, "sea": "SEAF"} if sea else FIELDS
    active, reference = _reference(flow_unrst, seqnum, day, fields)
    unresolved = {g: i for i, g in enumerate(active)}
    errors = {key: [0.0] * len(active) for key in fields}
    with csv_path.open(newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not {"global", *fields} <= set(header):
            raise ValueError("Expected unique global,pressure,sw,sg,rs,rv columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed record at line {reader.line_num}")
            g = int(row["global"])
            if g not in unresolved:
                raise ValueError(f"Duplicate or inactive global cell {g}")
            i = unresolved.pop(g)
            for key, keyword in fields.items():
                value = abs(float(row[key]) - reference[keyword][i])
                if not math.isfinite(value):
                    raise ValueError(f"Nonfinite {key} error in global cell {g}")
                errors[key][i] = value
    if unresolved:
        raise ValueError(
            f"Missing {len(unresolved)} active cells, first global {next(iter(unresolved))}"
        )

    def statistics(delta, ids):
        if not ids:
            return dict.fromkeys(("mae", "rmse", "max_abs", "worst_global"))
        worst = max(range(len(ids)), key=delta.__getitem__)
        return {
            "mae": math.fsum(delta) / len(ids),
            "rmse": math.hypot(*delta) / math.sqrt(len(ids)),
            "max_abs": delta[worst],
            "worst_global": ids[worst],
        }

    results = {key: statistics(delta, active) for key, delta in errors.items()}
    sg = reference["SGAS"]
    so = (1.0 - w - g for w, g in zip(reference["SWAT"], sg, strict=True))
    for key, phase, saturation in (("rs", "oil", so), ("rv", "gas", sg)):
        selected = [i for i, value in enumerate(saturation) if value > 1e-5]
        stats = statistics(
            [errors[key][i] for i in selected], [active[i] for i in selected]
        )
        results[f"{key}_{phase}"] = {"count": len(selected), **stats}
    return results
