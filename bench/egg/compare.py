"""Compare all Egg reports and active cells to the bundled OPM Flow archive."""

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.egg.prepare import (
    ARCHIVE,
    ARCHIVE_ID,
    BBL,
    DATA,
    DECK,
    ORIGINAL,
    PSI,
    digest,
    fetch,
)
from bench.egg.run import DECK_ID, ROOT, command
from bench.flow.run import arrays, history
from bench.scale.check import nrmse, require
from bench.scale.run import trial

N = 18553
DAYS = list(range(30, 3601, 30))
TOTALS = ("FOPT", "FWPT", "FWIT")
RATES = ("FOPR", "FWPR", "FWIR")
WELLS = [f"WBHP_INJECT{i}" for i in range(1, 9)] + [
    f"WBHP_PROD{i}" for i in range(1, 5)
]
LIMITS = {
    **dict.fromkeys((*TOTALS, *RATES), 0.01),
    "WBHP_bar": 1.0,
    "pressure_rmse_bar": 0.1,
    "sw_rmse": 0.01,
}


def active_cells():
    mask = list(map(int, (DATA / "ACTIVE.INC").read_text().split()[1:-1]))
    require(len(mask) == 25200 and set(mask) == {0, 1}, "invalid ACTNUM")
    ids = [i + 1 for i, flag in enumerate(mask) if flag]
    require(len(ids) == N, "active cell count")
    rock = dict(arrays(ORIGINAL.with_suffix(".INIT")))
    perm = list(
        map(float, (DATA / "mDARCY.INC").read_text().split("/", 1)[0].split()[1:])
    )
    require(
        [i + 1 for i, x in enumerate(rock["PORV"]) if x > 0] == ids,
        "active map mismatch",
    )
    for key, ratio in (("PERMX", 1), ("PERMY", 1), ("PERMZ", 0.1)):
        require(
            all(
                math.isclose(perm[g - 1] * ratio, x, rel_tol=1e-6)
                for x, g in zip(rock[key], ids, strict=True)
            ),
            f"{key} mismatch",
        )
    return ids


class Restart:
    """File-like source for the shared Eclipse array reader without extracting the restart."""

    def __init__(self, archive):
        self.archive = archive

    def open(self, mode):
        return self.archive.extractfile("egg/EGG_MODEL_ECL.UNRST")


def flow_states():
    with tarfile.open(ARCHIVE) as archive:
        for key, values in arrays(Restart(archive)):
            if key == "SEQNUM":
                sequence = values[0]
            elif key == "DOUBHEAD":
                day = values[0]
            elif key == "PRESSURE":
                pressure = values
            elif key == "SWAT":
                require(
                    len(pressure) == len(values) == N and day == sequence * 30,
                    "incomplete Flow restart",
                )
                if sequence > 0:
                    yield day, pressure, values


def field_rows(path, days=DAYS):
    with path.open(newline="") as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    require([r["day"] for r in rows] == days, "incorrect horizon")
    for row in rows:
        require(all(math.isfinite(x) for x in row.values()), "nonfinite field report")
        require(
            all(row[key] == 0 for key in ("FGPR", "FGPT", "FGIR", "FGIT")),
            "unexpected gas",
        )
        require(
            all(row[key] >= 0 for key in (*TOTALS, *RATES)), "negative volume or rate"
        )
        require(all(row[key] > 0 for key in (*WELLS, "FPR")), "invalid pressure")
    return [r for r in rows if r["day"] in DAYS]


def field_errors(rows, ref):
    require([r["day"] for r in ref] == DAYS, "Flow summary horizon")
    errors = {key: rows[-1][key] / BBL / ref[-1][key] - 1 for key in TOTALS}
    for key in RATES:
        errors[key] = nrmse([r[key] / BBL for r in rows], [r[key] for r in ref])
    maximum, name, day = max(
        (abs(a[k] / PSI - b[k]), k, a["day"])
        for a, b in zip(rows, ref, strict=True)
        for k in WELLS
    )
    errors.update(WBHP_bar=maximum, WBHP_well=name, WBHP_day=day)
    return errors


def cell_error(values, reference, ids):
    diffs = [a - b for a, b in zip(values, reference, strict=True)]
    worst = max(range(len(diffs)), key=lambda i: abs(diffs[i]))
    return {
        "rmse": math.sqrt(math.fsum(d * d for d in diffs) / len(ids)),
        "max_abs": abs(diffs[worst]),
        "global_cell": ids[worst],
    }


def stream_cells(stream, ids, rows):
    # The first columns must reproduce the independent small export.
    reader = csv.reader(stream)
    header = next(reader)
    n = len(rows[0])
    require(header[:n] == list(rows[0]), "changed field header")
    require(
        header[n:]
        == [
            f"{key}_{i}"
            for i in ids
            for key in ("BPR", "BWSAT", "BGSAT", "BRS", "BOSAT", "BRV")
        ],
        "unexpected global block order",
    )
    reports = []
    common = (line for line in reader if float(line[0]) in DAYS)
    for line, row, (day, p, sw) in zip(common, rows, flow_states(), strict=True):
        require(day == row["day"] and len(line) == n + 6 * N, "incorrect report")
        require(
            list(map(float, line[:n])) == list(row.values()), "differing validation run"
        )
        blocks = line[n:]
        require(
            all(float(v) == 0 for k in (2, 3, 5) for v in blocks[k::6]),
            "unexpected gas in grid",
        )
        model_p = [float(v) / PSI for v in blocks[0::6]]
        model_sw = list(map(float, blocks[1::6]))
        require(
            all(math.isfinite(x) and x > 0 for x in model_p), "invalid block pressure"
        )
        require(all(0 <= s <= 1 for s in model_sw), "invalid water saturation")
        # Equal reference PORV and zero rock compressibility in Egg.
        avg = math.fsum(x * (1 - s) for x, s in zip(p, sw, strict=True)) / math.fsum(
            1 - s for s in sw
        )
        reports.append(
            {
                "day": day,
                "FPR_abs_bar": abs(row["FPR"] / PSI - avg),
                "pressure_bar": cell_error(model_p, p, ids),
                "sw": cell_error(model_sw, sw, ids),
            }
        )
    return reports


def aggregate(reports):
    result = {"FPR_abs_bar": max(r["FPR_abs_bar"] for r in reports)}
    for key, name, unit in [("pressure_bar", "pressure", "_bar"), ("sw", "sw", "")]:
        rmses = [r[key]["rmse"] for r in reports]
        peak = max(reports, key=lambda r: r[key]["max_abs"])
        result[name + "_rmse" + unit] = math.sqrt(
            math.fsum(x * x for x in rmses) / len(rmses)
        )
        result[name + "_max_abs" + unit] = peak[key]["max_abs"]
        result[name + "_location"] = [peak["day"], peak[key]["global_cell"]]
    return result


def replay(args, output):
    """Force the archived numerical steps solely for a sensitivity check."""
    log = ORIGINAL.with_suffix(".PRT").read_text()
    sizes = [
        int(v)
        for v in re.findall(r"^Time step \d+, stepsize (\d+) days,", log, re.MULTILINE)
    ]
    require(sizes == [1, 3, 9, 17] + 119 * [30], "unexpected Flow substeps")
    # No intervening control changes. Each report clips the 30-day proposal.
    # A 30-day minimum forbids retries, so a missed step stops the replay.
    text = DECK.read_text().split("\nTSTEP\n")[0]
    text = text.replace("0.1 30 /", "30 30 30 /").replace(
        "12 1 250 1* 25 /", "48 1 250 1* 25 /"
    )
    file = DATA / "EGG_REPLAY.DATA"
    file.write_text(text + "\nTSTEP\n " + " ".join(map(str, sizes)) + " /\nEND\n")
    args[1] = str(file)
    stats = trial(args, output)["darcy"]
    require(
        stats["accepted_steps"] == stats["report_steps"] == len(sizes)
        and stats["rejected_steps"] == 0,
        "inexact Flow replay",
    )
    return {"deck_sha256": digest(file), "command": args, "darcy": stats}


def main(source, engine, replay_steps):
    fetch()
    output = ROOT / (engine + ".csv")
    stats = json.loads(output.with_suffix(".json").read_text())
    args = command(source, engine)
    require(
        digest(DECK) == DECK_ID and digest(output) == stats["csv_sha256"],
        "changed deck or export",
    )
    require(digest(Path(args[0])) == stats["binary_sha256"], "changed executable")
    os.environ["DARCY_AMG_THREADS"] = "1"
    name = engine + ("-replay" if replay_steps else "")
    output = ROOT / (name + ".csv")
    replay_info = replay(args, output) if replay_steps else None
    rows = field_rows(output, [1, 4, 13, *DAYS] if replay_steps else DAYS)
    errors = field_errors(rows, list(history(ORIGINAL)))
    ids = active_cells()
    with subprocess.Popen(
        args + ["--blocks", ",".join(map(str, ids))], stdout=subprocess.PIPE, text=True
    ) as proc:
        try:
            reports = stream_cells(proc.stdout, ids, rows)
        finally:
            proc.stdout.close()
        require(proc.wait() == 0, "full-grid Darcy run failed")
    errors.update(aggregate(reports))
    result = {
        "reference": "OPM Flow 2019.10",
        "archive_sha256": ARCHIVE_ID,
        "reference_members": {
            ext: digest(ORIGINAL.with_suffix("." + ext))
            for ext in ("DATA", "SMSPEC", "UNSMRY", "INIT", "PRT")
        },
        "engine": engine,
        "field_csv_sha256": digest(output),
        "cell_reports": len(ids) * len(reports),
        "errors": errors,
        "outside_limits": sorted(
            k for k, limit in LIMITS.items() if abs(errors[k]) > limit
        ),
        "reports": reports,
    }
    if replay_info:
        result["replay"] = replay_info
    print(errors, result["outside_limits"])
    (ROOT / (name + "-comparison.json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=Path("."))
    parser.add_argument("--engine", choices=("cpu", "gpu"), default="cpu")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    main(args.source, args.engine, args.replay)
