"""Generate the Norne day-zero reference on a single CPU.

Run with `modal run bench/norne/flow.py` at the repository root. The verified
input cache is shared with bench/norne/fetch.py. Flow binaries stay under
.data/norne-flow. Only metadata is published in results/norne/flow.json.
"""

import hashlib
import json
import math
import re
import runpy
import struct
import subprocess
import tempfile
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-reference")
image = modal.Image.from_dockerfile("bench/flow/Dockerfile")
DECK = "NORNE_ATW2013.DATA"
SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"
OPTIONS = ["--threads-per-process=1"]
DRY = [*OPTIONS, "--enable-dry-run=true"]
REPORTS = {
    "FIP=3  SWAT /": "RESTART=2 FIP=3 SWAT /",
    "BASIC=2 KRO KRW KRG /": "BASIC=2 KRO KRW KRG FIP FIPRES DEN BO BG BW /",
}
OUT = Path(".data/norne-flow")


def auxiliary(root):
    """Request the initial restart and end the copied schedule after its first date."""
    deck, schedule = root / DECK, root / SCHEDULE
    source = deck.read_text()
    for old, new in REPORTS.items():
        if source.count(old) != 1:
            raise ValueError(f"Missing unique output record {old}")
        source = source.replace(old, new)
    before, date, after = schedule.read_text().partition("\nDATES\n")
    first, slash, _ = after.partition("\n/")
    if not date or not slash or first.strip() != "14 'NOV' 1997 00:00:00.001 /":
        raise ValueError("Unexpected first history interval")
    deck.write_text(source)
    schedule.write_text(before + date + first + slash + "\nEND\n")


def first_restart(data):
    """Return the initial report only. Eclipse SEQNUM records include Fortran length tags."""
    marker = struct.pack(">I8sI4sII", 16, b"SEQNUM  ", 1, b"INTE", 16, 4)
    if not data.startswith(marker) or data.count(marker) != 2:
        raise ValueError("Expected two restart reports")
    pos = data.index(marker, len(marker))
    for expected, offset in enumerate((0, pos)):
        if struct.unpack_from(">II", data, offset + len(marker)) != (expected, 4):
            raise ValueError("Expected consecutive SEQNUM 0 and 1")
    return data[:pos]


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(3072, 3072),
    timeout=90,
    retries=0,
    max_containers=1,
    scaledown_window=2,
)
def generate(files):
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        for name, data in files.items():
            path = root / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(zlib.decompress(data))

        def run(options):
            return subprocess.check_output(
                ["flow", DECK, *options],
                cwd=root,
                text=True,
                errors="replace",
                stderr=subprocess.STDOUT,
                timeout=35,
            )

        base = root / DECK
        log = run(DRY)
        if "Simulation turned off" not in log or "Starting time step" in log:
            raise ValueError("Expected initialization only on the original deck")
        data = {ext: base.with_suffix(ext).read_bytes() for ext in (".EGRID", ".INIT", ".PRT")}

        # A dry run skips the restart writer. Enable it in a separate short run.
        auxiliary(root)
        run(OPTIONS)
        data[".UNRST"] = first_restart(base.with_suffix(".UNRST").read_bytes())
        return {ext: zlib.compress(chunk, 1) for ext, chunk in data.items()}


def provenance(root, manifest):
    """Check API-independent binary markers and cross-check initial inventories."""
    arrays = runpy.run_path("bench/flow/run.py")["arrays"]
    saved = json.loads(Path("results/model1/norne.json").read_text())
    deck = root / DECK
    report = deck.with_suffix(".PRT").read_text(errors="replace")
    version = re.search(r"Flow Version\s*=\s*([^\n]+)", report)[1].strip()
    if saved["package"] not in version or manifest != saved["manifest_sha256"]:
        raise ValueError("Flow build or case differs from the original initialization")
    grid = dict(arrays(deck.with_suffix(".EGRID")))
    init = dict(arrays(deck.with_suffix(".INIT")))
    mask = bytes(grid["ACTNUM"])
    if hashlib.sha256(mask).hexdigest() != saved["grid"]["actnum_uint8_sha256"]:
        raise ValueError("Active mask mismatch")
    active = sum(mask)
    for key, count in saved["grid"]["positive_transmissibility_counts"].items():
        if sum(x > 0 for x in init[key]) != count:
            raise ValueError(f"Unexpected positive count in {key}")
    rst = dict(arrays(deck.with_suffix(".UNRST")))
    if rst["SEQNUM"] != (0,) or rst["DOUBHEAD"][0] != 0 or rst["INTEHEAD"][11] != active:
        raise ValueError("Expected day-zero restart on the active grid")
    fields = ("PRESSURE", "SWAT", "SGAS", "RS", "RV", "FIPOIL", "FIPGAS", "FIPWAT")
    for key in fields:
        if len(rst[key]) != active or not all(map(math.isfinite, rst[key])):
            raise ValueError(f"Invalid {key} data")
    totals = {}
    for key, phase in (("FIPOIL", "oil"), ("FIPGAS", "gas"), ("FIPWAT", "water")):
        totals[key] = math.fsum(rst[key])
        # Cell records use binary32. The PRT rounds field volumes to whole m³.
        reference = saved["initial_field"][phase + "_sm3"]
        if not math.isclose(totals[key], reference, rel_tol=1e-7, abs_tol=1):
            raise ValueError(f"Initial {key} inconsistent with dry-run field report")
    return {
        "deck": saved["deck"],
        "manifest_sha256": manifest,
        "flow": version,
        "dry_run": {"options": DRY, "unmodified_input": True, "outputs": ["EGRID", "INIT", "PRT"]},
        "restart_run": {
            "options": OPTIONS,
            "reason": "The Flow dry run omits UNRST. A second run enables initial restart output.",
            "solution_record_replacements": REPORTS,
            "schedule": SCHEDULE,
            "schedule_change": "End after the first DATES block (14 Nov 1997). Keep prior controls.",
            "selection": "Retain only SEQNUM 0 before SEQNUM 1 in UNRST. Discard day 8.",
            "seqnum": rst["SEQNUM"][0],
            "elapsed_days": rst["DOUBHEAD"][0],
            "active_cells": active,
            "initial_cell_sums_sm3": totals,
        },
        "binary_sha256": {
            ext: hashlib.sha256(deck.with_suffix("." + ext).read_bytes()).hexdigest()
            for ext in ("EGRID", "INIT", "UNRST")
        },
    }


@app.local_entrypoint()
def main():
    fetch = runpy.run_path("bench/norne/fetch.py")
    root = Path(".data/norne")
    hashes = fetch["fetch"](root)
    files = {}
    for name, expected in hashes.items():
        data = (root / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Input changed during submission: {name}")
        files[name] = zlib.compress(data, 1)
    result = generate.remote(files)
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        base = Path(tmp) / DECK
        for ext in (".EGRID", ".INIT", ".PRT", ".UNRST"):
            base.with_suffix(ext).write_bytes(zlib.decompress(result[ext]))
        metadata = provenance(Path(tmp), fetch["MANIFEST"])
        for path in base.parent.iterdir():
            path.replace(OUT / path.name)
    summary = Path("results/norne/flow.json")
    summary.parent.mkdir(parents=True, exist_ok=True)
    summary.write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n")
    print(summary)
