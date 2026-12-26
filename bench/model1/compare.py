"""Check all six Model 1 histories and regenerate the two benchmark tables offline."""

import csv
import json
import math
import sys
from itertools import pairwise
from pathlib import Path
from statistics import median

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from bench.blackoil.compare import (
    CANDIDATE,
    REFERENCES,
    SATURATIONS,
    check_days,
    check_flow,
    check_stats,
    compare,
)
from bench.compare import history

ROOT = Path(__file__).resolve().parents[2] / "results/model1"
CASE = "SPE10-MOD01-01"
DAYS = range(10, 8001, 10)
DECK = "cde2a28f8042d1ddeef868994d5d7c9f5da5cb2b64e5d3dab3b6abdb25c3178f"
PERM = "edcf2cf6019a2f97d602cbf48b6662cc63ec1342118df14ab3fa4fc26c955e59"


def validate(name, data, meta):
    check_days(CASE, name, data["day"], DAYS)
    if meta["deck_sha256"] != DECK or meta.get("returncode", 0):
        raise ValueError(f"{name}: wrong deck or unsuccessful process")
    # Original Julia metadata recorded only the top-level digest.
    if meta.get("include_sha256", PERM if name.startswith("jutul-") else None) != PERM:
        raise ValueError(f"{name}: include hash mismatch")
    required = {
        "FOPR",
        "FGPR",
        "FGIR",
        "FOPT",
        "FGPT",
        "FGIT",
        "FPR",
        "WBHP_GI01",
        "WBHP_OP01",
    }
    if missing := required - data.keys():
        raise ValueError(f"{name}: missing columns {sorted(missing)}")
    for key in ("FOPT", "FGPT", "FGIT"):
        if data[key][0] < 0 or any(x > y for x, y in pairwise(data[key])):
            raise ValueError(f"{name}: invalid cumulative {key}")
    for i, day in enumerate(DAYS):
        if (
            data["FPR"][i] <= 0
            or abs(data["WBHP_OP01"][i] - 95) > 0.001
            or not 0 < data["WBHP_GI01"][i] <= 10000.001
            or abs(data["FGIR"][i] - 0.2461) > 1e-6
            or abs(data["FGIT"][i] - 0.2461 * day) > 0.001
        ):
            raise ValueError(f"{name}: pressure or controls on day {day}")
        if name.startswith("flow-"):
            continue
        for cell in (1, 2000):
            sats = [data[f"{key}{cell}"][i] for key in SATURATIONS]
            if (
                data[f"BPR_{cell}"][i] <= 0
                or min(sats) < -1e-8
                or max(sats) > 1 + 1e-8
                or abs(sum(sats) - 1) > 1e-8
            ):
                raise ValueError(f"{name}: invalid state in block {cell} on day {day}")
    if name.startswith("darcy-"):
        for run in [meta["with_output"], *meta["runs"], meta["first"], *meta["warm"]]:
            check_stats(CASE, name, {"with_output": run}, len(DAYS), cells=2000)
            if run.get("exit", 0):
                raise ValueError(f"{name}: unsuccessful trial")
            if name == CANDIDATE:
                mg = run["gpu_cpr"]
                linear = run["linear_iterations"]
                if (
                    mg["method"] != "reduction"
                    or mg["levels"] != 7
                    or mg["band"] != 20
                    or not 0 < linear <= mg["cycles"] <= 2 * linear
                ):
                    raise ValueError("missing seven-level CUDA pressure solve")
    elif meta["report_steps"] != len(DAYS) or meta.get("active_cells", 2000) != 2000:
        raise ValueError(f"{name}: grid or report count mismatch")
    if name == "jutul-gpu" and (
        meta["mode"] != "ka_cuda"
        or meta["proof"]["reservoir_execution"] != "SolveFullyOnDevice"
        or "CuArray" not in meta["proof"]["linear_residual_type"]
    ):
        raise ValueError("missing Jutul GPU evidence")
    if name == "flow-gpu" and (
        not meta["cupti"]
        or any(not run.get("gpu_log") for run in [meta["with_output"], *meta["runs"]])
    ):
        raise ValueError("missing Flow GPU evidence")


def timing(name, m):
    """Preserve process and in-process scopes separately."""
    process, warm = [], []
    if name.startswith("jutul-"):
        warm = m["warm_s"]
        steps, newton, linear = (
            m["accepted_steps"],
            m["newton_iterations"],
            m["linear_iterations"],
        )
    else:
        output = m["with_output"]
        if name.startswith("flow-"):
            process = [r["wall_s"] for r in m["runs"]]
            steps, newton, linear = output["steps"], output["newton"], output["linear"]
        else:
            process = [r["process_s"] for r in m["runs"]]
            warm = [r["wall_s"] for r in m["warm"]]
            steps, newton, linear = (
                output["accepted_steps"],
                output["newton_iterations"],
                output["linear_iterations"],
            )
    for samples in (process, warm):
        if any(not math.isfinite(x) or x <= 0 for x in samples):
            raise ValueError(f"{name}: invalid timing")
    if not (warm if name.startswith("jutul-") else process) or (
        name.startswith("darcy-") and not warm
    ):
        raise ValueError(f"{name}: missing timing trials")
    return {
        "simulator": name,
        "process_trials": len(process),
        "median_process_s": median(process) if process else None,
        "warm_trials": len(warm),
        "median_warm_s": median(warm) if warm else None,
        "steps": steps,
        "newton": newton,
        "linear": linear,
    }


def write(path, rows):
    with path.open("w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(root=ROOT):
    errors = []
    timings = []
    for name in (CANDIDATE, *REFERENCES):
        path = root / name / (CASE + ".csv")
        data = history(path)
        meta = json.loads(path.with_suffix(".json").read_text())
        validate(name, data, meta)
        timings.append(timing(name, meta))
        if name == CANDIDATE:
            candidate = data
            continue
        rows = list(compare(CASE, name, candidate, data))
        if name.startswith("flow-"):
            for row in rows:
                check_flow(row)
        errors.extend(rows)
    write(root / "accuracy.csv", errors)
    write(root / "timings.csv", timings)
    print(
        f"Checked {len(timings)} histories, {len(DAYS)} reports each, {len(errors)} series comparisons."
    )


if __name__ == "__main__":
    main()
