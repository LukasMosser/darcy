"""Regenerate the seven-report Norne history reference on one Modal CPU.

Run `modal run bench/norne/extended_flow.py` from the repository root.
The Flow binaries and log stay in .data/norne-143-flow. Public summaries
include rates, well diagnostics, timings and binary checksums.
"""

import hashlib
import json
import math
import re
import runpy
import statistics
import struct
import subprocess
import sys
import tempfile
import zlib
from contextlib import chdir
from pathlib import Path

import modal

app = modal.App("darcy-norne-143-flow")
image = modal.Image.from_dockerfile("bench/flow/Dockerfile")
DECK = "NORNE_ATW2013.DATA"
DAYS = (8, 25, 41, 56, 87, 115, 143)
WELLS = ("B-2H", "C-4H", "D-1H", "D-2H")
OUT = Path(".data/norne-143-flow")
RESULTS = Path("results/norne/extended")


def inputs():
    """Reuse the day-eight deck's output requests, extending only the schedule."""
    source = runpy.run_path("bench/norne/history_flow.py")
    files = source["inputs"]()
    schedule = runpy.run_path("bench/norne/flow.py")["SCHEDULE"]
    data = (Path(".data/norne") / schedule).read_bytes()
    expected = runpy.run_path("bench/norne/fetch.py")["inputs"]()[schedule]
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Unexpected Norne schedule")
    dates = list(re.finditer(rb"(?m)^DATES[ \t]*\n([^\n]+)\n/", data))
    end = dates[len(DAYS) - 1]
    if end[1].strip() != b"29 'MAR' 1998 /":
        raise ValueError("Expected seventh report on 29 March 1998")
    data = data[: end.end()] + b"\nEND\n"
    # Keep the solution section's restart output requests active throughout.
    data, count = re.subn(rb"(?m)^RPTSCHED\s+[^/]+/", b"", data)
    if count != 2:
        raise ValueError("Unexpected RPTSCHED records")
    files[schedule] = zlib.compress(data, 1)
    return files


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=600,
    max_containers=1,
    scaledown_window=2,
)
def benchmark(files):
    with tempfile.TemporaryDirectory() as tmp, chdir(tmp):
        root = Path(tmp)
        for name, chunk in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(chunk))
        source = runpy.run_path(str(root / "bench/norne/history_flow.py"))
        cpu = {}
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines():
            k, _, v = line.partition(":")
            if k.strip() in ("cpu family", "model", "vendor_id"):
                cpu[k.strip()] = v.strip()
        meta = {
            "cpu": cpu,
            "flow": subprocess.check_output(["flow", "--version"], text=True).strip(),
            "package": subprocess.check_output(
                ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"],
                text=True,
            ).strip(),
            "command": source["FLOW"] + source["SILENT"],
        }
        trial = source["trial"]
        run, log = trial(root, [])
        base = root / DECK
        out = {
            ext: zlib.compress(base.with_suffix(ext).read_bytes(), 1)
            for ext in (".UNRST", ".EGRID", ".SMSPEC", ".UNSMRY", ".PRT")
        }
        out[".log"] = zlib.compress(log.encode(), 1)
        yield "with_output", run, out
        meta["warmup"] = trial(root, source["SILENT"])[0]
        meta["trials"] = [trial(root, source["SILENT"])[0] for _ in range(3)]
        yield "timing", meta, {}


def save(name, meta, out, *, folder=OUT, days=DAYS):
    folder.mkdir(parents=True, exist_ok=True)
    for ext, chunk in out.items():
        data = zlib.decompress(chunk)
        if ext == ".UNRST":
            marker = struct.pack(">I8sI4sII", 16, b"SEQNUM  ", 1, b"INTE", 16, 4)
            records = data.split(marker)
            if records[0] or len(records) != len(days) + 2:
                raise ValueError("Expected day-zero restart and all reports")
            for seq, (record, day) in enumerate(
                zip(records[1:], (0, *days), strict=True)
            ):
                if struct.unpack_from(">II", record) != (seq, 4):
                    raise ValueError("Restart sequence mismatch")
                path = folder / f"day-{day}"
                path.mkdir(exist_ok=True)
                data = marker + record
                (path / DECK).with_suffix(ext).write_bytes(data)
            # The final individual SEQNUM is convenient for direct comparison.
        (folder / DECK).with_suffix(ext).write_bytes(data)
    (folder / f"{name}.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("Saved", name, flush=True)


def histories(base, arrays, required, *, days=DAYS):
    spec = dict(arrays(base.with_suffix(".SMSPEC")))
    names = []
    units = {}
    for k, w, u in zip(spec["KEYWORDS"], spec["WGNAMES"], spec["UNITS"], strict=True):
        name = k if k.startswith("F") or k == "TIME" else f"{k}_{w}"
        if name in required:
            if name in names:
                raise ValueError(f"Duplicate summary {name}")
            units[k] = u or "fraction"
            names.append(name)
        else:
            names.append(None)
    missing = required - set(names)
    if missing:
        raise ValueError(f"Missing summary keys {sorted(missing)}")
    substeps = []
    reports = []
    for kind, values in arrays(base.with_suffix(".UNSMRY")):
        if kind == "SEQHDR" and substeps:
            reports.append(substeps[-1])
        if kind == "PARAMS":
            row = {k: v for k, v in zip(names, values, strict=True) if k}
            if not all(map(math.isfinite, row.values())):
                raise ValueError("Nonfinite Flow summary")
            if row["TIME"] <= (substeps[-1]["TIME"] if substeps else 0.0):
                raise ValueError("Incorrect Flow timeline")
            substeps.append(row)
    reports.append(substeps[-1])
    if [row["TIME"] for row in reports] != list(days):
        raise ValueError("Expected matching report dates")
    return substeps, reports, units


def final_wells(rst, last, well_vectors):
    """Check XWEL against signed summary rates and extract all XCON rows."""
    h = rst["INTEHEAD"]
    result = {}

    def window(key, index, n):
        return rst[key][index * n : (index + 1) * n]

    for w in range(h[16]):
        name = window("ZWEL", w, h[27])[0]
        count = window("IWEL", w, h[24])[4]
        x = window("XWEL", w, h[26])
        row = {k: x[i] for k, i in well_vectors.items()}
        if name == "C-4H":
            # XWEL uses a negative production rate for the gas injector.
            row["WGIR"] = -row["WGPR"]
            row["WGPR"] = 0.0
            row["WGIT"] = x[24]
        for key, value in row.items():
            if not math.isclose(
                value, last[f"{key}_{name}"], rel_tol=1e-6, abs_tol=1e-7
            ):
                raise ValueError(f"XWEL disagrees with summary for {name}, {key}")
        row["datum_m"] = window("SWEL", w, h[25])[9]
        row["connections"] = []
        for j in range(count):
            c = w * h[17] + j
            i = window("ICON", c, h[32])
            s = window("SCON", c, h[33])
            q = window("XCON", c, h[34])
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
        # XCON sums need not equal the final converged XWEL values exactly.
        # Retain each difference so comparisons can distinguish the sources.
        row["connection_sum_minus_well"] = {}
        for key, i in (("oil_sm3_d", 0), ("water_sm3_d", 1), ("gas_sm3_d", 2)):
            rate = math.fsum(c[key] for c in row["connections"])
            row["connection_sum_minus_well"][key] = rate - x[i]
            if not math.isclose(rate, x[i], rel_tol=1e-4, abs_tol=1e-6):
                raise ValueError(f"XCON sum mismatch for {name}, {key}")
        result[name] = row
    if (
        result.keys() != set(WELLS)
        or sum(len(x["connections"]) for x in result.values()) != 27
    ):
        raise ValueError("Expected four wells and 27 connections")
    return result


def report():
    sys.path.insert(0, str(Path.cwd()))
    from bench.flow.run import arrays
    from bench.norne import fetch

    first = json.loads(Path("results/norne/history/flow.json").read_text())
    initial = json.loads(Path("results/norne/flow.json").read_text())
    timing = json.loads((OUT / "timing.json").read_text())
    stats = json.loads((OUT / "with_output.json").read_text())
    if (
        fetch.MANIFEST != first["manifest_sha256"]
        or timing["package"] != first["timing"]["package"]
        or len(timing["trials"]) != 3
    ):
        raise ValueError("Different inputs, Flow build or trial count")
    for t in [timing["warmup"], *timing["trials"]]:
        if any(t[k] != stats[k] for k in ("steps", "newton", "linear", "exit")):
            raise ValueError("Timed runs differ from accuracy run")
    timing["medians"] = {
        k: statistics.median(t[k] for t in timing["trials"])
        for k in (
            "process_s",
            "setup_s",
            "simulation_s",
            "assembly_s",
            "linear_s",
            "peak_rss_kib",
        )
    }
    timing["scope"] = (
        "One CPU core, 4 GiB. Three fresh processes after an excluded warm-up. Startup, initialization, seven intervals and exit are timed. File output is disabled. Internal Flow timers round to 0.01 s."
    )
    base = OUT / DECK
    source = runpy.run_path("bench/norne/history_flow.py")
    required = set(source["FIELD_VECTORS"]) | {"FGIR", "WGIR_C-4H", "WGIT_C-4H"}
    required.update(f"{key}_{well}" for key in source["WELL_VECTORS"] for well in WELLS)
    substeps, reports, units = histories(base, arrays, required)
    if len(substeps) != stats["steps"]:
        raise ValueError("Flow step count does not match UNSMRY")
    digest = source["digest"]
    hashes = {
        key: digest(base.with_suffix("." + key))
        for key in ("UNRST", "UNSMRY", "SMSPEC", "EGRID")
    }
    restarts = {}
    for seq, day in enumerate((0, *DAYS)):
        path = OUT / f"day-{day}" / base.with_suffix(".UNRST").name
        rst = dict(arrays(path))
        if (
            rst["SEQNUM"] != (seq,)
            or rst["DOUBHEAD"][0] != day
            or rst["INTEHEAD"][11] != 44431
        ):
            raise ValueError(f"Bad restart at day {day}")
        for key in source["CELL_FIELDS"]:
            if len(rst[key]) != 44431 or not all(map(math.isfinite, rst[key])):
                raise ValueError(f"Bad {key} at day {day}")
        restarts[str(day)] = digest(path)
    if (
        hashes["EGRID"] != initial["binary_sha256"]["EGRID"]
        or restarts["0"] != initial["binary_sha256"]["UNRST"]
        or restarts["8"] != first["default"]["binary_sha256"]["UNRST"]
        or hashes["UNRST"] != restarts["143"]
    ):
        raise ValueError("Grid or restart reference mismatch")
    output = {
        "deck": initial["deck"],
        "manifest_sha256": fetch.MANIFEST,
        "schedule": "First seven dates from 6 Nov 1997 to 29 Mar 1998. The copied schedule ends after DATES 7.",
        "output_changes": {
            "solution": first["output_changes"],
            "schedule": "Remove the two RPTSCHED output requests to retain BASIC=2 restart output.",
        },
        "selection": "Last PARAMS per report in reports. All PARAMS in substeps. Binary UNRST hash is the isolated SEQNUM 7 restart.",
        "layout": source["VECTOR_ITEMS"],
        "units": units,
        "timing": timing,
        "with_output": stats,
        "substeps": substeps,
        "reports": reports,
        "wells_source": "Day-143 XWEL and XCON. Connection surface rates are signed, positive for production and negative for injection. IJK coordinates are one-based.",
        "wells": final_wells(rst, reports[-1], source["WELL_VECTORS"]),
        "binary_sha256": hashes,
        "restart_sha256_by_day": restarts,
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / "flow.json"
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print(path, timing["medians"])


@app.local_entrypoint()
def main():
    files = inputs()
    for name in ("bench/norne/history_flow.py", "bench/flow/Dockerfile"):
        files[name] = zlib.compress(Path(name).read_bytes(), 1)
    for message in benchmark.remote_gen(files):
        save(*message)
    report()
