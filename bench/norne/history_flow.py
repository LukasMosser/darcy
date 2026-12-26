"""First Norne history interval, Flow 2024.10 on a single Modal CPU.

Run with modal run bench/norne/history_flow.py. Local output, including the
isolated SEQNUM 1 day-eight restart, stays under .data/norne-8-flow.
"""

import hashlib
import json
import math
import os
import re
import runpy
import statistics
import subprocess as sp
import sys
import tempfile
import time
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-flow-history")
image = modal.Image.from_dockerfile("bench/flow/Dockerfile")
DECK = "NORNE_ATW2013.DATA"
FLOW = ["flow", DECK, "--threads-per-process=1"]
SILENT = ["--output-mode=none", "--enable-ecl-output=false"]
CAP = ["--solver-max-time-step-in-days=1"]
OUT = Path(".data/norne-8-flow")
RESULTS = Path("results/norne/history")


def measure(folder, command):
    with tempfile.TemporaryFile() as log:
        start = time.monotonic_ns()
        proc = sp.Popen(command, cwd=folder, stdout=log, stderr=sp.STDOUT)
        _, status, usage = os.wait4(proc.pid, 0)
        elapsed = (time.monotonic_ns() - start) / 1e9
        proc.returncode = os.waitstatus_to_exitcode(status)
        log.seek(0)
        output = log.read().decode(errors="replace")
    if proc.returncode:
        raise RuntimeError(
            f"{command[0]} exited {proc.returncode}: {output[:630]} ... {output[-900:]}"
        )
    result = {
        "process_s": elapsed,
        "user_s": usage.ru_utime,
        "kernel_s": usage.ru_stime,
        "peak_rss_kib": usage.ru_maxrss,
        "exit": proc.returncode,
    }
    return result, output


def trial(folder, opts):
    result, output = measure(folder, [*FLOW, *opts])
    for key, label in (
        ("simulation_s", "Simulation time"),
        ("setup_s", "Setup time"),
        ("assembly_s", "Assembly time"),
        ("linear_s", "Linear solve time"),
        ("steps", "Number of timesteps"),
        ("newton", "Overall Newton Iterations"),
        ("linear", "Overall Linear Iterations"),
    ):
        m = re.search(rf"{label}:\s+([0-9.]+)", output)
        if not m:
            raise ValueError(f"Missing {label}: {output[-1100:]}")
        result[key] = float(m[1]) if key.endswith("_s") else int(m[1])
    print(opts, result, flush=True)
    return result, output


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=230,
    max_containers=1,
    retries=0,
    scaledown_window=2,
)
def benchmark(files):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, chunk in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(chunk))
        cpu = {}
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines():
            k, _, v = line.partition(":")
            if k.strip() in ("cpu family", "model", "vendor_id"):
                cpu[k.strip()] = v.strip()
        meta = {
            "cpu": cpu,
            "flow": sp.check_output(["flow", "--version"], text=True).strip(),
            "package": sp.check_output(
                ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"],
                text=True,
            ).strip(),
        }
        base = root / DECK

        def output(name, options):
            run, log = trial(root, options)
            out = {
                ext: base.with_suffix(ext).read_bytes()
                for ext in (".UNRST", ".SMSPEC", ".UNSMRY", ".PRT")
            }
            if name == "default":
                out[".EGRID"] = base.with_suffix(".EGRID").read_bytes()
            out[".log"] = log.encode()
            return name, run, {ext: zlib.compress(data, 1) for ext, data in out.items()}

        runs = [output("default", []), output("one-day", CAP)]
        meta["warmup"] = trial(root, SILENT)[0]
        meta["trials"] = [trial(root, SILENT)[0] for _ in range(3)]
        return [*runs, ("timing", meta, {})]


def inputs():
    fetch = runpy.run_path("bench/norne/fetch.py")
    init = runpy.run_path("bench/norne/flow.py")
    data = Path(".data/norne")
    blobs = {}
    for name, expected in fetch["fetch"](data).items():
        payload = (data / name).read_bytes()
        if hashlib.sha256(payload).hexdigest() != expected:
            raise ValueError(name)
        blobs[name] = payload
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        changes = [DECK, init["SCHEDULE"]]
        for name in changes:
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(blobs[name])
        init["auxiliary"](root)
        for name in changes:
            blobs[name] = (root / name).read_bytes()
    return {name: zlib.compress(data, 1) for name, data in blobs.items()}


def save(name, meta, out):
    root = OUT / "one-day" if name == "one-day" else OUT
    root.mkdir(parents=True, exist_ok=True)
    for ext, chunk in out.items():
        data = zlib.decompress(chunk)
        if ext == ".UNRST":
            start = runpy.run_path("bench/norne/flow.py")["first_restart"](data)
            meta["initial_restart_sha256"] = hashlib.sha256(start).hexdigest()
            data = data[len(start) :]
        (root / DECK).with_suffix(ext).write_bytes(data)
    (root / f"{name}.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("Saved", name, root, flush=True)


# Restart offsets are defined in the OPM release's intehead.hpp, well.hpp
# and connection.hpp under opm/output/eclipse/VectorItems.
VECTOR_ITEMS = "https://github.com/OPM/opm-common/tree/release%2F2024.10%2Ffinal/opm/output/eclipse/VectorItems"
WELLS = ("B-2H", "C-4H", "D-1H")
WELL_VECTORS = {
    "WOPR": 0,
    "WWPR": 1,
    "WGPR": 2,
    "WBHP": 6,
    "WOPT": 18,
    "WWPT": 19,
    "WGPT": 20,
}
FIELD_VECTORS = (
    "TIME",
    "FPR",
    "FOPR",
    "FGPR",
    "FWPR",
    "FVPR",
    "FOPT",
    "FWPT",
    "FGPT",
    "FVPT",
    "FWCT",
    "FGOR",
    "FGIT",
    "FWIT",
    "FOIP",
    "FGIP",
    "FWIP",
)
CELL_FIELDS = ("PRESSURE", "SWAT", "SGAS", "RS", "RV")


def wells(rst, last):
    """Read signed per-completion surface rates from XCON, including zero-net wells."""
    h = rst["INTEHEAD"]
    result = {}

    # Indexed by zero-based well and connection ordinal. Each well's
    # connection window includes padding up to NCWMAX (INTEHEAD item 17).
    def window(key, ordinal, length):
        return rst[key][ordinal * length : (ordinal + 1) * length]

    for w in range(h[16]):
        name = window("ZWEL", w, h[27])[0]
        connections = window("IWEL", w, h[24])[4]
        x = window("XWEL", w, h[26])
        row = {key: x[idx] for key, idx in WELL_VECTORS.items()}
        for key, val in row.items():
            if not math.isclose(val, last[f"{key}_{name}"], rel_tol=1e-6, abs_tol=1e-7):
                raise ValueError(f"Restart/summary mismatch in {name} {key}")
        row["datum_m"] = window("SWEL", w, h[25])[9]
        row["connections"] = []
        for c in range(connections):
            index = w * h[17] + c
            i = window("ICON", index, h[32])
            s = window("SCON", index, h[33])
            q = window("XCON", index, h[34])
            row["connections"].append(
                {
                    "ijk": list(i[1:4]),
                    "open": i[5] > 0,
                    "depth_m": s[1],
                    "pressure_bara": q[34],
                    "oil_sm3_d": q[0],
                    "water_sm3_d": q[1],
                    "gas_sm3_d": q[2],
                }
            )
        result[name] = row
    if set(result) != set(WELLS):
        raise ValueError("Unexpected first-interval well set")
    return result


def reports(base, arrays, days):
    """Include each accepted substep. The final PARAMS row is the schedule report."""
    spec = dict(arrays(base.with_suffix(".SMSPEC")))
    names = []
    units = {}
    for key, well, unit in zip(
        spec["KEYWORDS"], spec["WGNAMES"], spec["UNITS"], strict=True
    ):
        label = None
        if key in FIELD_VECTORS:
            label = key
        elif key in WELL_VECTORS and well in WELLS:
            label = f"{key}_{well}"
        if label:
            units[key] = unit or "fraction"
        names.append(label)
    if set(units) != set(FIELD_VECTORS) | set(WELL_VECTORS):
        raise ValueError("Missing field or well summary vector")
    rows = []
    for kind, values in arrays(base.with_suffix(".UNSMRY")):
        if kind == "PARAMS":
            row = {key: v for key, v in zip(names, values, strict=True) if key}
            if not all(map(math.isfinite, row.values())):
                raise ValueError("Nonfinite summary value")
            rows.append(row)
    if [r["TIME"] for r in rows] != days:
        raise ValueError("Unexpected accepted step dates")
    return rows, units


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def report():
    """Assemble public diagnostics from private Flow files and reject mismatched runs."""
    sys.path.insert(0, str(Path.cwd()))
    from bench.flow.run import arrays
    from bench.norne import fetch

    root_ref = json.loads(Path("results/norne/flow.json").read_text())
    timing = json.loads((OUT / "timing.json").read_text())
    expected = root_ref["binary_sha256"]
    if digest((OUT / DECK).with_suffix(".EGRID")) != expected["EGRID"]:
        raise ValueError("Different grid from the day-zero case")
    if (
        timing["package"] not in root_ref["flow"]
        or fetch.MANIFEST != root_ref["manifest_sha256"]
    ):
        raise ValueError("Different build or input revision from day zero")
    if len(timing["trials"]) != 3:
        raise ValueError("Expected three timing trials")
    timing["command"] = FLOW + SILENT
    timing["medians"] = {
        key: statistics.median(t[key] for t in timing["trials"])
        for key in (
            "process_s",
            "setup_s",
            "simulation_s",
            "assembly_s",
            "linear_s",
            "peak_rss_kib",
        )
    }
    timing["scope"] = (
        "One CPU, 4 GiB. New processes after one untimed warm-up. Includes startup, initialization, the first interval and exit. ECL and log file output disabled. Internal Flow times are rounded to 0.01 s."
    )
    result = {
        "deck": root_ref["deck"],
        "manifest_sha256": fetch.MANIFEST,
        "schedule": "Keep controls from 6 Nov 1997 through the first DATES block (14 Nov 1997), then END.",
        "output_changes": root_ref["restart_run"]["solution_record_replacements"],
        "selection": "Only SEQNUM 1 at elapsed day 8 is retained. Reports contain all PARAMS rows, with the final one giving the first schedule report. Timed runs are separate.",
        "wells_source": "Day-eight XWEL and XCON. Positive rates indicate production. Negative connection rates indicate inflow to cells. IJK is one based.",
        "layout": VECTOR_ITEMS,
        "controls": {"C-4H": "ORAT 0", "B-2H": "ORAT 0", "D-1H": "RESV history"},
        "timing": timing,
    }
    states = []
    for name, root, days, opts in (
        ("default", OUT, [1, 4, 8], []),
        ("one_day", OUT / "one-day", list(range(1, 9)), CAP),
    ):
        base = root / DECK
        stats = json.loads((root / (name.replace("_", "-") + ".json")).read_text())
        if stats["initial_restart_sha256"] != expected["UNRST"] or stats[
            "steps"
        ] != len(days):
            raise ValueError("Day-zero restart or substep count mismatch")
        rows, units = reports(base, arrays, days)
        if name == "default":
            result["units"] = units
            for t in [timing["warmup"], *timing["trials"]]:
                if any(t[k] != stats[k] for k in ("exit", "steps", "newton", "linear")):
                    raise ValueError("Timed work counts differ from the history run")
        elif units != result["units"]:
            raise ValueError("Summary unit mismatch")
        rst = dict(arrays(base.with_suffix(".UNRST")))
        if (
            rst["SEQNUM"] != (1,)
            or rst["DOUBHEAD"][0] != 8
            or rst["INTEHEAD"][11] != 44431
        ):
            raise ValueError("Unexpected first-date restart")
        for field in CELL_FIELDS:
            if len(rst[field]) != 44431 or not all(map(math.isfinite, rst[field])):
                raise ValueError(f"Invalid restart field {field}")
        states.append({k: rst[k] for k in CELL_FIELDS})
        result[name] = {
            "command": FLOW + opts,
            "with_output": stats,
            "seqnum": rst["SEQNUM"][0],
            "reports": rows,
            "wells": wells(rst, rows[-1]),
            "binary_sha256": {
                ext: digest(base.with_suffix("." + ext))
                for ext in ("UNRST", "UNSMRY", "SMSPEC")
            },
        }
    result["day8_one_day_minus_default"] = {
        k: result["one_day"]["reports"][-1][k] - v
        for k, v in result["default"]["reports"][-1].items()
    }
    result["day8_cell_rmse_between_runs"] = {
        key: math.hypot(
            *(x - y for x, y in zip(states[0][key], states[1][key], strict=True))
        )
        / math.sqrt(44431)
        for key in CELL_FIELDS
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    file = RESULTS / "flow.json"
    file.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(file, timing["medians"])


@app.local_entrypoint()
def main():
    for message in benchmark.remote(inputs()):
        save(*message)
    report()
