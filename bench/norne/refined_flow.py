"""Norne tracer sensitivity. Split only the schedule after day 252.

Run with --subdivisions 2 (default) for a half-day cap. The same original
DATES and controls are retained, with shorter TSTEP reports inserted.
Use --winter for day 502. The worker returns summaries and a log.
With --cells it also returns the grid and the isolated final restart.
"""

import hashlib
import itertools
import json
import mmap
import re
import runpy
import struct
import subprocess
import sys
import tempfile
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-reopen-refined-flow")
DECK = "NORNE_ATW2013.DATA"
SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"
OPTIONS = [
    "--tolerance-cnv=0.0001",
    "--tolerance-cnv-relaxed=0.0001",
    "--tolerance-mb-relaxed=1e-7",
]
OUT = Path("results/norne/reopen")
WELLS = ("B-2H", "D-1H", "D-2H", "B-4H", "D-4H", "C-4H", "C-1H", "E-3H")


def inputs(flow, subdivisions, cells=False, winter=False):
    files = flow["inputs"](reopen=True, winter=winter)
    if not cells:
        # Disable only the additional restart requests for summary-only runs.
        deck = zlib.decompress(files[DECK])
        deck, removed = re.subn(rb"(?m)^RPTRST\s+[^/]+/|^RPTSOL\s+[^/]+/", b"", deck)
        if removed != 2:
            raise ValueError("Expected RPTRST and RPTSOL")
        files[DECK] = zlib.compress(deck, 1)
    baseline = zlib.decompress(files[SCHEDULE])
    days = flow["WINTER_DAYS" if winter else "REOPEN_DAYS"]
    edits = []
    for m, start, stop in zip(
        re.finditer(rb"(?m)^DATES[ \t]*\n", baseline),
        (0, *days[:-1]),
        days,
        strict=True,
    ):
        if start >= 252:
            count = (stop - start) * subdivisions - 1
            if count > 0:
                # DATES supplies the last fraction of the original interval.
                record = f"TSTEP\n {count}*{1 / subdivisions:g} /\n\n".encode()
                edits.append((m.start(), record))
    data = baseline
    for pos, record in reversed(edits):
        data = data[:pos] + record + data[pos:]
    if re.sub(rb"(?m)^TSTEP\n \d+\*[\d.]+ /\n\n", b"", data) != baseline:
        raise ValueError("Changed controls in the refined schedule")
    files[SCHEDULE] = zlib.compress(data, 1)
    return files


def final_restart(path):
    """Isolate the last report without loading the full UNRST into RAM."""
    marker = struct.pack(">I8sI4sII", 16, b"SEQNUM  ", 1, b"INTE", 16, 4)
    with (
        path.open("rb") as stream,
        mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data,
    ):
        start = data.rfind(marker)
        if start < 0:
            raise ValueError("Missing final restart")
        return data[start:]


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=1900,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def run(files, cells=False):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, chunk in files.items():
            path = root / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(zlib.decompress(chunk))
        src = runpy.run_path(str(root / "bench/norne/history_flow.py"))
        stats, log = src["trial"](root, OPTIONS)
        stats["command"] = [*src["FLOW"], *OPTIONS]
        stats["package"] = subprocess.check_output(
            ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"], text=True
        ).strip()
        blobs = {
            ext: zlib.compress((root / DECK).with_suffix(ext).read_bytes(), 1)
            for ext in (".SMSPEC", ".UNSMRY")
        }
        blobs[".log"] = zlib.compress(log.encode(), 1)
        if cells:
            base = root / DECK
            blobs[".EGRID"] = zlib.compress(base.with_suffix(".EGRID").read_bytes(), 1)
            blobs[".UNRST"] = zlib.compress(
                final_restart(base.with_suffix(".UNRST")), 1
            )
            stats["cells"] = True
        return stats, blobs


@app.local_entrypoint()
def main(
    subdivisions: int = 2,
    cached: bool = False,
    cells: bool = False,
    winter: bool = False,
):
    if subdivisions not in (1, 2, 4):
        raise ValueError("Choose 1, 2 or 4 substeps per day")
    if cells and not winter and subdivisions != 2:
        raise ValueError("--cells requires the half-day cap for day 360")
    flow = runpy.run_path("bench/norne/events_flow.py")
    days = flow["WINTER_DAYS" if winter else "REOPEN_DAYS"]
    day = days[-1]
    out = OUT.with_name("winter") if winter else OUT
    suffix = "" if subdivisions == 2 else f"-{subdivisions}"
    folder = Path(f".data/norne-{day}-flow-refined{suffix}")
    base = folder / DECK
    restart = (folder / f"day-{day}" / DECK).with_suffix(".UNRST")
    if not cached:
        files = inputs(flow, subdivisions, cells, winter)
        for name in ("bench/norne/history_flow.py", "bench/flow/Dockerfile"):
            files[name] = zlib.compress(Path(name).read_bytes(), 1)
        stats, blobs = run.remote(files, cells)
        stats["input_sha256"] = {
            k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
            for k in (DECK, SCHEDULE)
        }
        folder.mkdir(exist_ok=True, parents=True)
        for ext, blob in blobs.items():
            path = restart if ext == ".UNRST" else base.with_suffix(ext)
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(zlib.decompress(blob))
        (folder / "timing.json").write_text(json.dumps(stats, indent=2) + "\n")
    sys.path.insert(0, str(Path.cwd()))
    from bench.flow.run import arrays
    from bench.norne.fetch import MANIFEST

    stats = json.loads((folder / "timing.json").read_text())
    if cells and not stats.get("cells"):
        raise ValueError("Cached run did not request restart output")
    cells = stats.get("cells", False)
    required = set(runpy.run_path("bench/norne/history_flow.py")["FIELD_VECTORS"])
    required.update(f"WBHP_{well}" for well in WELLS)
    if winter:
        required.add("WBHP_C-2H")
        required.update(flow["WINTER_VECTORS"])
    required.update(
        ("FGIR", "FWIR", "FTIRSEA", "FTITSEA", "FTPRSEA", "FTPTSEA", "FTPCSEA")
    )
    expected = (
        *flow["DAYS"],
        *(252 + n / subdivisions for n in range(1, (day - 252) * subdivisions + 1)),
    )
    histories = runpy.run_path("bench/norne/extended_flow.py")["histories"]
    steps, rows, units = histories(base, arrays, required, days=expected)
    original = [row for row in rows if row["TIME"] in days]
    if len(steps) != stats["steps"] or [r["TIME"] for r in original] != list(days):
        raise ValueError("Missing Flow steps or original report dates")
    times = [s["TIME"] for s in steps]
    cap = 1 / subdivisions
    if any(b - a > cap + 1e-6 for a, b in itertools.pairwise(times) if a >= 252):
        raise ValueError("Flow exceeded the refined cap")
    # Flow counts the gross return of water through C-1H connections during
    # the shut-in in FTITSEA. Its surface water injection remains zero.
    shutdown = sum(
        (b["TIME"] - a["TIME"]) * b["FTIRSEA"]
        for a, b in itertools.pairwise(steps)
        if 341 < b["TIME"] <= 345
    )
    previous_end = original[len(flow["REOPEN_DAYS"]) - 1]
    if (
        abs(previous_end["FWIT"] - 465520.59) > 0.1
        or abs(previous_end["FTITSEA"] - previous_end["FWIT"] - shutdown) > 0.1
    ):
        raise ValueError("Unexpected injected water or tracer total")
    result = {
        "scope": "Single Flow convergence run. Inserted TSTEP reports after day 252 while preserving every original DATES and well control. "
        + (
            f"Retained only the day-{day} restart."
            if cells
            else "Removed RPTRST and RPTSOL. Summary only."
        ),
        "manifest_sha256": MANIFEST,
        "with_output": stats,
        "cap_days": cap,
        "added_reports": len(expected) - len(days),
        "shutdown_integrated_ftirsea_sm3": shutdown,
        "endpoints": times,
        "units": units,
        "reports": original,
        "binary_sha256": {
            ext: hashlib.sha256(base.with_suffix(ext).read_bytes()).hexdigest()
            for ext in (".SMSPEC", ".UNSMRY")
        },
    }
    if winter:
        result["water_accounting"] = flow["winter_totals"](steps)
        result["produced_sea_sm3"] = [r["FTPTSEA"] for r in steps]
    if cells:
        from bench.norne.history_compare import FIELDS, _reference

        seqnum = len(expected)
        grid_hash = hashlib.sha256(base.with_suffix(".EGRID").read_bytes()).hexdigest()
        previous = json.loads((OUT / "flow.json").read_text())
        if (
            grid_hash != previous["grid_sha256"]
            or stats["input_sha256"][DECK]
            != previous["with_output"]["input_sha256"][DECK]
        ):
            raise ValueError("Different Norne grid or deck")
        active, _ = _reference(restart, seqnum, day, {**FIELDS, "sea": "SEAF"})
        if len(active) != 44431:
            raise ValueError("Unexpected active cell count")
        result.update(
            seqnum=seqnum,
            grid_sha256=grid_hash,
            restart_sha256_by_day={
                str(day): hashlib.sha256(restart.read_bytes()).hexdigest()
            },
        )
    out.mkdir(parents=True, exist_ok=True)
    archive = out / f"refined_flow{suffix}.json"
    archive.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    print(archive, stats, original[-1])
