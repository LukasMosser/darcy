"""Compare the 247 original Norne report dates, keeping substeps independent.

Use --darcy NAME=DIR (all run-*.json) or NAME=FILE for each experiment.
Use --write to save selected reports and errors. With no input paths, verify
the archived comparison offline. Raw EGRID, UNRST and CSV stay in .data.
"""

import argparse
import hashlib
import json
import math
import re
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.flow.run import arrays
from bench.norne import compare_winter as winter
from bench.norne.fetch import DECK, MANIFEST
from bench.norne.history_compare import compare as compare_cells

FLOW = ROOT / ".data/norne-full-flow"
JUTUL = ROOT / ".data/norne-full-jutul"
FLOW_GPU = ROOT / ".data/norne-full-flow-gpu"
JUTUL_GPU = ROOT / ".data/norne-full-jutul-gpu"
OUTPUT = ROOT / "results/norne/full"
FINE = ROOT / "results/norne/winter/refined_flow-4.json"
# SHA-256 of json.dumps(integer elapsed days) from the 247 DATES records,
# measured from 6 November 1997. The first DATES has a 1 ms time offset.
DATE_HASH = "dcc80ef352f479cae7dfc8a77d1c6c42e7e105f4665b1d1c9e071d325812bac4"
INPUT = {
    DECK: "14727979bd68765e91df273938b365e178803de3a969b94dc73529bb6958c240",
    "INCLUDE/BC0407_HIST01122006.SCH": "2fb73b106cee1356da66240f99c03319fd267b3f4b28210867585a51c1e11d9b",
}
TRACERS = ("SEA", "2FB", "4FB", "DFB", "HTO", "S36", "TFB")
FIELD = ("TIME", "FPR", *winter.RATES, *winter.TOTALS)
TRACE = tuple(p + t for t in TRACERS for p in ("FTIR", "FTIT", "FTPR", "FTPT", "FTPC"))
WELL = ("WBHP", "WOPR", "WWPR", "WGPR", "WWIR", "WGIR")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dates(rows):
    if not all(math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError("Nonfinite summary value")
    days = [int(r["TIME"]) for r in rows]
    if [r["TIME"] for r in rows] != days or (
        hashlib.sha256(json.dumps(days).encode()).hexdigest() != DATE_HASH
    ):
        raise ValueError(
            "Expected all 247 original Norne report dates through day 3312"
        )


def endpoints(records, keys):
    """Validate numbered SEQHDR blocks and take only their last PARAMS."""
    rows, nsteps, last = [], 0, None
    seq = 0
    previous = 0
    for name, data in records:
        if name == "SEQHDR":
            if seq:
                if last is None:
                    raise ValueError("Empty Flow report")
                rows.append(last)
            seq += 1
            if data != (seq,):
                raise ValueError("Unexpected Flow SEQHDR")
            last = None
        elif name == "PARAMS":
            last = {k: v for k, v in zip(keys, data, strict=True) if k}
            if not seq or not last["TIME"] > previous:
                raise ValueError("Unexpected Flow substep")
            previous = last["TIME"]
            nsteps += 1
    if last is None:
        raise ValueError("Missing final Flow report")
    return [*rows, last], nsteps


def control_events(log):
    """Keep the affected report and final locked control from Flow's diagnostics."""
    events = []
    current = None
    for line in log.splitlines():
        if match := re.search(r"Starting time step .* at day [\d.]+/(\d+),", line):
            current = int(match[1])
        if match := re.search(
            r"The control mode for well ([\w-]+) is oscillating", line
        ):
            events.append({"report_day": current, "well": match[1]})
        if events and (match := re.search(r"The control is kept at (\w+)", line)):
            events[-1]["locked_at"] = match[1]
        match = re.search(r"Well ([\w-]+) will be stopped as it can not operate", line)
        if (
            match
            and events
            and (current, match[1])
            == (
                events[-1]["report_day"],
                events[-1]["well"],
            )
        ):
            events[-1]["stopped"] = True
    return events


def load_flow(folder, *, gpu=False):
    base = folder / DECK
    meta = json.loads((folder / "timing.json").read_text())
    spec = dict(arrays(base.with_suffix(".SMSPEC")))
    keys = []
    for key, well, unit in zip(
        spec["KEYWORDS"], spec["WGNAMES"], spec["UNITS"], strict=True
    ):
        if key not in (*FIELD, *TRACE, *WELL):
            keys.append(None)
            continue
        expected = "SM3/DAY"
        if key in ("FPR", "WBHP"):
            expected = "BARSA"
        elif key == "TIME":
            expected = "DAYS"
        elif key in winter.TOTALS or key.startswith(("FTIT", "FTPT")):
            expected = "SM3"
        elif key.startswith("FTPC"):
            expected = ""
        label = key + "_" + well if key in WELL else key
        if label in keys or expected != unit:
            raise ValueError(f"Duplicate vector or wrong unit for {label}")
        keys.append(label)
    rows, steps = endpoints(arrays(base.with_suffix(".UNSMRY")), keys)
    timing = meta["with_output"] if gpu else meta
    if gpu:
        log = "\n".join(timing["gpu_log"])
        if meta["manifest_sha256"] != MANIFEST or not all(
            item in log for item in ("GPU: NVIDIA H100", "DILU update", "DILU apply")
        ):
            raise ValueError("Missing GPU Flow execution evidence")
    if (
        timing.get("exit", 0)
        or timing["steps"] != steps
        or meta["input_sha256"] != INPUT
    ):
        raise ValueError("Different Flow input, failure or inconsistent step count")
    check_dates(rows)
    wells = sorted(k[5:] for k in rows[-1] if k.startswith("WBHP_"))
    for prefix in WELL:
        names = {k[5:] for k in rows[-1] if k.startswith(prefix + "_")}
        if len(names) != (9 if prefix.endswith("IR") else 36) or not names <= set(
            wells
        ):
            raise ValueError(f"Incomplete Flow {prefix} vectors")
    files = ("SMSPEC", "UNSMRY") if gpu else ("SMSPEC", "UNSMRY", "EGRID", "UNRST")
    meta["binary_sha256"] = {ext: sha(base.with_suffix("." + ext)) for ext in files}
    if not gpu:
        header = next(
            v for k, v in arrays(base.with_suffix(".UNRST")) if k == "INTEHEAD"
        )
        meta["active"] = header[11]
        if meta["active"] != 44431:
            raise ValueError("Unexpected Flow active cell count")
        log = base.with_suffix(".log")
        if log.is_file():
            meta["log_sha256"] = sha(log)
            meta["oscillating_controls"] = control_events(log.read_text())
    return meta, rows


def tracer_history(rows, name, *, gross=False):
    """Darcy starts reporting a secondary species when its first pulse arrives."""
    label = "sea" if name == "SEA" else name
    keys = [f"{p}{name}" for p in ("FTIR", "FTIT", "FTPR", "FTPT", "FTPC")]
    inventory, error = f"{label}_in_place", f"{label}_balance_error"
    started = name == "SEA"
    max_error = 0.0
    previous_injected = previous_produced = 0.0
    last_loss = 0.0
    for row in rows:
        columns = [*keys, inventory, error]
        if gross:
            columns.extend((f"{label}_crossflow_loss", f"{label}_opening_balance"))
        if not started and not any(k in row for k in columns):
            row.update(dict.fromkeys(keys, 0.0))
            continue
        started = True
        if not all(k in row for k in columns):
            raise ValueError(f"Incomplete tracer {name} at day {row['TIME']}")
        _, injected, _, produced, _ = (row[k] for k in keys)
        if injected < previous_injected or produced < previous_produced:
            raise ValueError(f"Decreasing {name} total at day {row['TIME']}")
        previous_injected, previous_produced = injected, produced
        if gross:
            loss = row[f"{label}_crossflow_loss"]
            if not last_loss <= loss or row[f"{label}_opening_balance"] != 0:
                raise ValueError(f"Invalid {name} crossflow or opening balance")
            last_loss = loss
        balance = abs(row[inventory] + produced + last_loss - injected) / max(injected, 1)
        if not math.isclose(balance, row[error], abs_tol=1e-14) or balance > 1e-9:
            raise ValueError(f"Inconsistent {name} balance")
        max_error = max(max_error, balance)
    if not started or rows[-1]["FTIT" + name] <= 0:
        raise ValueError(f"No injected history for {name}")
    return max_error


def load_darcy(path, flow):
    meta = json.loads(path.read_text())
    if meta.get("failed"):
        raise ValueError(f"Failed Darcy run {path}")
    rows = meta.pop("reports")
    meta.pop("completions", None)
    check_dates(rows)
    if (
        meta["manifest_sha256"] != MANIFEST
        or meta["active"] != 44431
        or not re.fullmatch("[a-f0-9]{64}", meta["source_sha256"])
        or not all(r.get("report") is True for r in rows)
        or meta["accepted"] < len(rows)
        or "--endpoints" in meta["command"]
    ):
        raise ValueError(f"Unexpected input or work counts in {path}")
    meta["raw_sha256"] = sha(path)
    meta["max_report_tracer_balance_error"] = {
        t: tracer_history(rows, t) for t in TRACERS
    }
    for p, initial, worst in zip(
        "OWG", meta["initial"], meta["inventory_error"], strict=True
    ):
        peak = max(
            abs(r[f"F{p}IP"] + r[f"F{p}PT"] - r.get(f"F{p}IT", 0) - initial) / initial
            for r in rows
        )
        # Unexported substeps may have a larger imbalance.
        if peak > worst + 1e-14:
            raise ValueError(f"Inconsistent {p} inventory error")
    csv = path.with_name("final.csv")
    if "--cells" in meta["command"]:
        if not csv.is_file():
            raise ValueError(f"Missing requested cell export {csv}")
        meta["csv_sha256"] = sha(csv)
        meta["day_3312_cells"] = compare_cells(
            csv, (flow / DECK).with_suffix(".UNRST"), seqnum=247, day=3312, sea=True
        )
    return meta, rows


def project(rows, *, tracer=True):
    """Retain field vectors and WBHP, the stop mask, and water allocation on day 2948."""
    # CPU endpoint replays can arrive directly from darcy-history without
    # passing through the independent-run loader. Keep the input unchanged.
    if tracer and "sea_in_place" in rows[0] and not set(TRACE) <= rows[0].keys():
        rows = [row.copy() for row in rows]
        for t in TRACERS[1:]:
            tracer_history(rows, t)
    fields = (*FIELD, *TRACE) if tracer else FIELD
    result = []
    for row in rows:
        keep = {k: row[k] for k in fields}
        for k, v in row.items():
            if k.startswith("WBHP_"):
                keep[k] = v
                # Flow and Darcy export well rates. A stopped well can still
                # have internal flows despite exactly zero surface rates.
                w = k[5:]
                if (
                    tracer
                    and v > 0
                    and (
                        all(row[p + "_" + w] == 0 for p in ("WOPR", "WWPR", "WGPR"))
                        and all(row.get(p + "_" + w, 0) == 0 for p in ("WWIR", "WGIR"))
                    )
                ):
                    keep["STOP_" + w] = 1
            elif row["TIME"] == 2948 and k.startswith("WWIR_"):
                keep[k] = v
        result.append(keep)
    return result


def pressure_stats(points):
    if not points:
        return {"count": 0}
    w, d, a, b = max(points, key=lambda x: abs(x[2] - x[3]))
    return {
        "count": len(points),
        "rmse_bar": math.hypot(*(x - y for _, _, x, y in points))
        / math.sqrt(len(points)),
        "max_abs_bar": abs(a - b),
        "worst": {"well": w, "day": d, "actual_bar": a, "reference_bar": b},
    }


def pressures(actual, ref, flow, *, require_all, paired_rates):
    """Apply the same Flow connected/zero-rate masks even for the Julia pair."""
    wells = sorted(k[5:] for k in flow[-1] if k.startswith("WBHP_"))
    connected, stopped, off, missing, by_well = [], [], [], 0, {}
    same_stop, different_status = [], []
    for w in wells:
        k = "WBHP_" + w
        points = []
        for a, b, f in zip(actual, ref, flow, strict=True):
            if f[k] > 0:
                if k not in a or k not in b:
                    if require_all:
                        raise ValueError(f"Missing connected {k} at day {f['TIME']}")
                    missing += 1
                    continue
                item = (w, f["TIME"], a[k], b[k])
                points.append(item)
                if f.get("STOP_" + w):
                    stopped.append(item)
                if paired_rates:
                    left, right = bool(a.get("STOP_" + w)), bool(b.get("STOP_" + w))
                    if left and right:
                        same_stop.append(item)
                    elif left != right:
                        different_status.append(item)
            elif a.get(k, 0) or b.get(k, 0):
                off.append((w, f["TIME"], a.get(k, 0), b.get(k, 0)))
        connected.extend(points)
        if points:
            stats = pressure_stats(points)
            by_well[w] = {
                "count": len(points),
                "max_abs_bar": stats["max_abs_bar"],
                **{k: v for k, v in stats["worst"].items() if k != "well"},
            }
        else:
            by_well[w] = None
    result = {
        "connected": pressure_stats(connected),
        "connected_zero_rate": pressure_stats(stopped),
        "missing_connected": missing,
        "flow_zero_either_nonzero": pressure_stats(off),
        "worst_connected_by_well": by_well,
    }
    if paired_rates:
        result["both_zero_rate"] = pressure_stats(same_stop)
        result["only_one_zero_rate"] = pressure_stats(different_status)
    return result


def measure(actual, ref, flow, *, tracer=True, require_all=True):
    pairs = list(zip(actual, ref, flow, strict=True))
    if any(a["TIME"] != b["TIME"] or b["TIME"] != f["TIME"] for a, b, f in pairs):
        raise ValueError("Mismatched report dates")

    def normalized(key):
        peak = max(abs(b[key]) for b in ref)
        if not peak:
            return None
        return (
            math.hypot(*(a[key] - b[key] for a, b, _ in pairs))
            / math.sqrt(len(pairs))
            / peak
        )

    totals = list(winter.TOTALS)
    rates = list(winter.RATES)
    if tracer:
        totals += [k for k in TRACE if k.startswith(("FTIT", "FTPT"))]
        rates += list(TRACE)
    final = {k: actual[-1][k] - ref[-1][k] for k in totals}
    largest = max(pairs, key=lambda pair: abs(pair[0]["FPR"] - pair[1]["FPR"]))
    return {
        "signed_final_sm3": final,
        "relative_final": {
            k: x / ref[-1][k] if ref[-1][k] else None for k, x in final.items()
        },
        "peak_normalized_rmse": {k: normalized(k) for k in rates},
        "max_fpr_error_bar": abs(largest[0]["FPR"] - largest[1]["FPR"]),
        "worst_fpr_day": largest[0]["TIME"],
        "bhp": pressures(
            actual, ref, flow, require_all=require_all, paired_rates=tracer
        ),
    }


def winter_prefix(rows, fine, *, tracer):
    metrics = winter.measure(rows[:40], fine["reports"], tracer=tracer)
    if tracer:
        curve = metrics.pop("produced_sea")
        metrics["max_relative_ftptsea_from_one_ml"] = max(
            abs(p["relative"]) for p in curve if p["reference_sm3"] >= 1e-6
        )
        metrics["day_502_ftptsea_sm3"] = rows[39]["FTPTSEA"]
    return metrics


def compact(meta, rows):
    # One line per date in the text archive. Null preserves missing WBHP.
    keys = list(dict.fromkeys(k for r in rows for k in r))
    lines = [
        json.dumps([r.get(k) for k in keys], allow_nan=False, separators=(",", ":"))
        for r in rows
    ]
    return (
        '{"metadata":'
        + json.dumps(meta, allow_nan=False, indent=2)
        + ',\n"columns":'
        + json.dumps(keys)
        + ',\n"reports":[\n'
        + ",\n".join(lines)
        + "\n]}\n"
    )


def decode(text):
    obj = json.loads(text)
    keys = obj["columns"]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate column")
    rows = [
        {k: v for k, v in zip(keys, row, strict=True) if v is not None}
        for row in obj["reports"]
    ]
    check_dates(rows)
    return obj["metadata"], rows


def label(path):
    name, sep, directory = path.partition("=")
    if not sep or not directory or not re.fullmatch("[A-Za-z0-9_-]+", name):
        raise ValueError("Expected --darcy NAME=PATH")
    directory = Path(directory)
    files = sorted(directory.glob("run-*.json")) if directory.is_dir() else [directory]
    if not files:
        raise ValueError(f"No results under {directory}")
    for i, file in enumerate(files):
        yield f"darcy-{name}" + (f"-{i}" if i else ""), file


def julia_diagnostics(log):
    """Only retain keyword names, never the simulator's input lines."""
    text = re.sub(r"\x1b\[[0-9;]*m", "", log)
    ignored = set(re.findall(r"/([A-Z0-9]+) - Unsupported keyword", text))
    ignored.update(
        re.findall(r"Keyword ([A-Z0-9]+) was present, but is not supported", text)
    )
    partial = set(re.findall(r"/([A-Z0-9]+) - .*?only partially supported", text))
    return {"unsupported": sorted(ignored), "partial": sorted(partial)}


def vectors_hash(rows):
    data = json.dumps(rows, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def trials(items):
    """Keep all timing records but store bit-identical selected vectors once."""
    (name, primary, rows), *repeats = items
    output = {}
    if repeats:
        primary["selected_sha256"] = vectors_hash(rows)
        primary["repeats"] = []
    for label, meta, values in repeats:
        meta["selected_sha256"] = vectors_hash(values)
        if meta["selected_sha256"] != primary["selected_sha256"]:
            meta["distinct_archive"] = label
            output[label] = compact(meta, values)
        primary["repeats"].append(meta)
    return {name: compact(primary, rows), **output}


def collect(args):
    meta, rows = load_flow(args.flow)
    runs = {"flow": compact(meta, project(rows))}
    if (args.flow_gpu / "timing.json").is_file():
        meta, rows = load_flow(args.flow_gpu, gpu=True)
        runs["flow_gpu"] = compact(meta, project(rows))
    for name, folder in (("jutul", args.jutul), ("jutul_gpu", args.jutul_gpu)):
        jutul = folder / "run.json"
        if not jutul.is_file():
            continue
        data = json.loads(jutul.read_text())
        if data["input_sha256"] != INPUT:
            raise ValueError("Jutul and Flow inputs differ")
        data["raw_sha256"] = sha(jutul)
        log = folder / "run.log"
        if log.is_file():
            data["log_sha256"] = sha(log)
            data["keyword_diagnostics"] = julia_diagnostics(log.read_text())
        rows = data.pop("reports")
        runs[name] = compact(data, project(rows, tracer=False))
    for item in args.darcy:
        entries = []
        for name, file in label(item):
            if name in runs:
                raise ValueError(f"Duplicate identifier {name}")
            meta, rows = load_darcy(file, args.flow)
            entries.append((name, meta, project(rows)))
        runs.update(trials(entries))
    return runs


def performance(name, meta):
    """Common units, retaining distinct process and warm-call boundaries."""
    julia = name.startswith("jutul")
    trial = meta.get("with_output", meta.get("timing", meta))
    result = {
        "active": trial.get("active"),
        "accepted": trial.get("accepted", trial.get("steps")),
        "newton": trial["newton"],
        "linear": trial["linear"],
        "simulation_s": trial["simulation_s"],
    }
    if julia:
        result["warm_total_s"] = trial["total_s"]
        result["peak_rss_mib"] = meta["peak_rss_bytes"] / 2**20
        if meta["input_sha256"] != INPUT or not trial["active"]:
            raise ValueError("Unexpected Jutul input")
        if name == "jutul_gpu":
            proof = meta["proof"]
            if (
                proof["reservoir_execution"] != "SolveFullyOnDevice"
                or "CuArray" not in proof["residual_type"]
                or "H100" not in proof["device"]
            ):
                raise ValueError("Missing Jutul CUDA evidence")
    else:
        result["process_s"] = trial.get("process_s", trial.get("wall_s"))
        result["peak_rss_mib"] = trial["peak_rss_kib"] / 1024
    if name.startswith("darcy-"):
        gpu_keys = (
            "gpu_assemblies",
            "gpu_updates",
            "gpu_well_solves",
            "gpu_tracer_steps",
        )
        gpu_missing = "--gpu" in meta["command"] and not all(
            meta[k] > 0 for k in gpu_keys
        )
        if (
            meta["manifest_sha256"] != MANIFEST
            or result["active"] != 44431
            or gpu_missing
        ):
            raise ValueError("Unexpected Darcy input or incomplete GPU execution")
    if result["accepted"] < 247 or any(
        not (0 < v < math.inf) for key, v in result.items() if key != "active"
    ):
        raise ValueError(f"Invalid timing or work counters for {name}")
    if "rejected" in trial or "attempted" in trial:
        attempts = trial.get("attempted", result["accepted"] + trial.get("rejected", 0))
        if attempts < result["accepted"]:
            raise ValueError(f"Invalid attempted step count for {name}")
        result["rejected"] = attempts - result["accepted"]
    # Missing or failed NVML measurements are not zeroes. Keep any sampler
    # error in the original experiment metadata and withhold the comparison.
    vram = trial.get("vram", meta.get("vram"))
    if vram and not vram.get("error"):
        if not (
            0 <= vram["baseline_bytes"] <= vram["peak_bytes"] and vram["samples"] > 1
        ):
            raise ValueError("Invalid device memory samples")
        result["device_peak_mib"] = vram["peak_bytes"] / 2**20
        result["device_baseline_mib"] = vram["baseline_bytes"] / 2**20
    return result


def repeated(name, meta, rows, runs):
    """Aggregate comparable runs only. Run zero includes a cell export."""
    measurements = []
    for trial in [meta, *meta["repeats"]]:
        for key in ("source_sha256", "device", "cpu", "rustc", "nvcc"):
            if trial[key] != meta[key]:
                raise ValueError(f"Different {key} in repeated run")
        if trial["command"] != meta["command"] and (
            trial["command"] + ["--cells", "final.csv"] != meta["command"]
        ):
            raise ValueError("Incompatible trial commands")
        values = rows
        if other := trial.get("distinct_archive"):
            other_meta, values = decode(runs[other])
            if other_meta != trial:
                raise ValueError("Incorrect repeat archive link")
        if vectors_hash(values) != trial["selected_sha256"]:
            raise ValueError("Changed selected reports")
        measurements.append(performance(name, trial))
    keys = sorted(set.intersection(*(set(x) for x in measurements)))
    return {k: statistics.median(m[k] for m in measurements) for k in keys}


def analyze(runs):
    fine = json.loads(FINE.read_text())
    meta, flow = decode(runs["flow"])
    if (
        fine["manifest_sha256"] != MANIFEST
        or fine["cap_days"] != 0.25
        or fine["grid_sha256"] != meta["binary_sha256"]["EGRID"]
        or meta["input_sha256"] != INPUT
    ):
        raise ValueError("Different Flow reference, grid or input")
    result = {
        "manifest_sha256": MANIFEST,
        "quarter_day_flow_sha256": sha(FINE),
        "runs": {},
    }
    references = {
        name: decode(text)[1]
        for name, text in runs.items()
        if name in ("flow_gpu", "jutul", "jutul_gpu")
    }
    for name, payload in runs.items():
        meta, rows = decode(payload)
        tracer = not name.startswith("jutul")
        group = next(r for r in rows if r["TIME"] == 2948)
        data = {
            "archive_sha256": hashlib.sha256(payload.encode()).hexdigest(),
            "performance": performance(name, meta),
            "day_2948_sm3_day": {
                k: v
                for k, v in group.items()
                if k == "FWIR" or k.startswith("WWIR_") and v
            },
            "day_3312": {k: rows[-1][k] for k in (*FIELD, *TRACE) if k in rows[-1]},
            "vs_quarter_day_flow_40_dates": winter_prefix(rows, fine, tracer=tracer),
        }
        if name != "flow":
            data["vs_flow"] = measure(
                rows, flow, flow, tracer=tracer, require_all=tracer
            )
        if name.startswith("darcy-"):
            if "repeats" in meta:
                data["median_performance"] = repeated(name, meta, rows, runs)
                data["trial_count"] = 1 + len(meta["repeats"])
            if "day_3312_cells" in meta:
                data["vs_flow"]["day_3312_cells"] = meta["day_3312_cells"]
            for ref, series in references.items():
                has_trace = ref == "flow_gpu"
                data["vs_" + ref] = measure(
                    rows, series, flow, tracer=has_trace, require_all=has_trace
                )
        result["runs"][name] = data
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--darcy", action="append", default=[], metavar="NAME=PATH")
    p.add_argument("--flow", type=Path, default=FLOW)
    p.add_argument("--jutul", type=Path, default=JUTUL)
    p.add_argument("--flow-gpu", type=Path, default=FLOW_GPU)
    p.add_argument("--jutul-gpu", type=Path, default=JUTUL_GPU)
    p.add_argument("--output", type=Path, default=OUTPUT)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument(
        "--check", action="store_true", help="Verify raw exports against the archive"
    )
    args = p.parse_args()
    archive = args.output / "comparison.json"
    if args.darcy:
        runs = collect(args)
    elif args.write:
        p.error("--write needs at least one --darcy NAME=PATH")
    else:
        keys = json.loads(archive.read_text())["runs"]
        if not all(re.fullmatch("[A-Za-z0-9_-]+", key) for key in keys):
            raise ValueError("Invalid result identifier")
        runs = {key: (args.output / f"{key}.json").read_text() for key in keys}
    result = analyze(runs)
    if args.write:
        args.output.mkdir(exist_ok=True, parents=True)
        for key, text in runs.items():
            (args.output / f"{key}.json").write_text(text)
        archive.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif (args.check or not args.darcy) and result != json.loads(archive.read_text()):
        raise ValueError("Archived comparison differs from recomputed results")
    for key, data in result["runs"].items():
        print(key, "day 2948 FWIR", data["day_2948_sm3_day"]["FWIR"])
        if key != "flow":
            delta = data["vs_flow"]
            print("  vs Flow", {k: delta["relative_final"][k] for k in winter.TOTALS})
            print("  connected WBHP", delta["bhp"]["connected"])
            print("  stopped WBHP", delta["bhp"]["connected_zero_rate"])
            print(
                "  vs quarter-day Flow",
                data["vs_quarter_day_flow_40_dates"]["relative_final"],
            )


if __name__ == "__main__":
    main()
