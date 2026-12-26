"""Initialize the pinned Norne ATW 2013 deck using Flow on a single CPU.

Run with modal run bench/model1/norne.py from the repository root. The worker
downloads the case into a temporary directory and returns only a JSON summary.
"""

import hashlib
import json
import math
import re
import subprocess
import tempfile
from pathlib import Path

import modal

REV = "9707edc3cc965f107bd00234b61dd8f4b180f586"
DECK = "NORNE_ATW2013.DATA"
URL = f"https://raw.githubusercontent.com/OPM/opm-tests/{REV}/norne/"
# SHA-256 of json.dumps({relative_path: sha256_hex}, sort_keys=True) in UTF-8.
MANIFEST = "8c755885fe0b7eb50a370abed996f7c747843757ee179911defa6729782493d5"
OPTIONS = ["--threads-per-process=1", "--enable-dry-run=true"]
app = modal.App("darcy-norne-init")
image = modal.Image.from_dockerfile("bench/flow/Dockerfile")


def fetch(root):
    from concurrent.futures import ThreadPoolExecutor
    from urllib.request import urlopen

    def get(name):
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        for attempt in range(3):
            try:
                with urlopen(URL + name, timeout=15) as response:
                    data = response.read()
                path.write_bytes(data)
                return hashlib.sha256(data).hexdigest()
            except OSError:
                if attempt == 2:
                    raise

    hashes = {DECK: get(DECK)}
    source = (root / DECK).read_text()
    files = re.findall(r"(?m)^\s*INCLUDE\s*'\./(INCLUDE/[\w./-]+)'", source)
    if len(files) != 57 or any(".." in Path(f).parts for f in files):
        raise ValueError("Unexpected Norne include list")
    with ThreadPoolExecutor(6) as pool:
        hashes.update(zip(files, pool.map(get, files), strict=True))
    if hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest() != MANIFEST:
        raise ValueError("Pinned input digest mismatch")
    return hashes


def inventory(report):
    """Parse the metric field block of the initial PRT report."""
    if report.count("FIELD TOTALS") != 1:
        raise ValueError("Expected a single field report")
    block = report.split("FIELD TOTALS", 1)[1].split("=====", 1)[0]
    if block.count("SM3") != 3:
        raise ValueError("Expected standard cubic metres")
    pressure = float(re.search(r"PAV\s*=\s*([0-9.]+) BARSA", block)[1])
    pv = int(re.search(r"PORV\s*=\s*(\d+)\s+RM3", block)[1])
    current, original = [
        [int(v) for v in re.findall(r"-?\d+", line)]
        for line in block.splitlines()
        if " IN PLACE" in line
    ]
    ol, ov, oil, water, gf, gd, gas = original
    if current != original or min(original) < 0 or abs(ol + ov - oil) > 1 or abs(gf + gd - gas) > 1:
        raise ValueError("Inconsistent initial component totals")
    return {
        "reference_pore_volume_rm3": pv,
        "hydrocarbon_pore_volume_weighted_pressure_bara": pressure,
        "oil_sm3": oil,
        "liquid_oil_sm3": ol,
        "vaporized_oil_sm3": ov,
        "water_sm3": water,
        "gas_sm3": gas,
        "free_gas_sm3": gf,
        "dissolved_gas_sm3": gd,
    }


def grid_summary(log, egrid, init, field):
    active, pv = map(
        int, re.search(r"active cells: (\d+) / total pore volume: (\d+) RM3", log).groups()
    )
    removed, removed_pv = map(
        int, re.search(r"Removed (\d+) cells with a pore volume of (\d+) RM3", log).groups()
    )
    mask = egrid["ACTNUM"]
    if sum(mask) != active or len(mask) != len(init["PORV"]) or len(init["DEPTH"]) != active:
        raise ValueError("Inconsistent active cells")
    if abs(pv - removed_pv - field["reference_pore_volume_rm3"]) > 1:
        raise ValueError("Reference pore volume mismatch")
    positive = {}
    for name in ("TRANX", "TRANY", "TRANZ", "TRANNNC"):
        values = init[name]
        size = len(egrid["NNC1"]) if name == "TRANNNC" else active
        if len(values) != size or not all(math.isfinite(x) and x >= 0 for x in values):
            raise ValueError(f"Invalid {name}")
        positive[name] = sum(x > 0 for x in values)
    for i, j in zip(egrid["NNC1"], egrid["NNC2"], strict=True):
        if i == j or min(i, j) < 1 or not (mask[i - 1] and mask[j - 1]):
            raise ValueError("Invalid non-neighbor connection")
    return {
        "logical_cells": len(mask),
        "active_cells": active,
        "actnum_uint8_sha256": hashlib.sha256(bytes(mask)).hexdigest(),
        "pore_volume_before_minpv_rm3": pv,
        "minpv_removed_cells": removed,
        "minpv_removed_rm3": removed_pv,
        "generated_pinchout_connections": int(
            re.search(r"(\d+) pinch-out connections generated", log)[1]
        ),
        "egrid_non_neighbor_connections": len(egrid["NNC1"]),
        "positive_transmissibility_counts": positive,
    }


def contacts(root, regions):
    """Record contact depths supplied by the five EQUIL records, in input order."""
    data = (root / "INCLUDE/PETRO/E3.prop").read_text()
    block = data.split("EQUIL", 1)[1].split("RSVD", 1)[0]
    records = [
        line.split("/")[0].split() for line in block.splitlines() if re.match(r"^\s*\d", line)
    ]
    if len(records) != 5 or set(regions) != {1, 2, 3, 4, 5}:
        raise ValueError("Unexpected EQUIL records or EQLNUM values")
    return [
        {
            "region": i,
            "cells": regions.count(i),
            "water_oil_m": float(r[2]),
            "gas_oil_m": float(r[4]),
        }
        for i, r in enumerate(records, 1)
    ]


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(3072, 3072),
    max_containers=1,
    timeout=90,
    retries=0,
    scaledown_window=2,
)
def initialize(reader):
    import sys

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "run.py").write_bytes(reader)
        sys.path.insert(0, tmp)
        from run import arrays

        hashes = fetch(root)
        log = subprocess.check_output(
            ["flow", DECK, *OPTIONS],
            cwd=root,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            timeout=30,
        )
        if "Simulation turned off" not in log or "Starting time step" in log:
            raise ValueError("Expected Flow initialization only")
        base = root / DECK
        field = inventory(base.with_suffix(".PRT").read_text(errors="replace"))
        egrid = dict(arrays(base.with_suffix(".EGRID")))
        init = dict(arrays(base.with_suffix(".INIT")))
        return {
            "deck": URL + DECK,
            "deck_sha256": hashes[DECK],
            "files": len(hashes),
            "manifest_sha256": MANIFEST,
            "solver": subprocess.check_output(["flow", "--version"], text=True).strip(),
            "package": subprocess.check_output(
                ["dpkg-query", "-W", "libopm-simulators-bin"], text=True
            ).split()[-1],
            "options": OPTIONS,
            "simulation_steps": 0,
            "grid": grid_summary(log, egrid, init, field),
            "initial_field": field,
            "equil_input_contacts": contacts(root, init["EQLNUM"]),
            "unhandled_summary_keys": sorted(
                set(re.findall(r"Unhandled summary keyword (\S+)", log))
            ),
            "unsupported_network_keys": sorted(
                set(re.findall(r"network node keyword (\S+) is not supported", log))
            ),
        }


@app.local_entrypoint()
def main():
    data = initialize.remote(Path("bench/flow/run.py").read_bytes())
    output = Path("results/model1/norne.json")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(output)
