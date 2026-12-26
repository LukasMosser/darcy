"""Validation only. Insert the accepted Darcy CPU endpoints as Flow TSTEP reports."""

import hashlib
import json
import runpy
import subprocess
import tempfile
from decimal import Decimal
from pathlib import Path

import modal

app = modal.App("darcy-scale-matched-flow")


def prepare(case, refine):
    deck = Path(".data/scale", case + ".DATA").read_bytes()
    base = Path("results/scale/cpu", case)
    meta = json.loads(base.with_suffix(".json").read_text())
    if hashlib.sha256(deck).hexdigest() != meta["deck_sha256"]:
        raise ValueError("wrong sector deck")
    ends = [Decimal(x) for x in base.with_suffix(".steps").read_text().split()]
    if len(ends) != meta["with_output"]["darcy"]["accepted_steps"] or not set(
        range(1, 9)
    ).issubset(ends):
        raise ValueError("missing accepted endpoints")
    original = b"TSTEP\n 8*1 /"
    if deck.count(original) != 1:
        raise ValueError("unexpected TSTEP")
    sizes = [b - a for a, b in zip([0, *ends[:-1]], ends, strict=True)]
    if min(sizes) <= 0 or ends[-1] != 8:
        raise ValueError("wrong schedule")
    div = 2 if refine else 1
    sizes = [s / div for s in sizes for _ in range(div)]
    patch = ("TSTEP\n " + " ".join(str(s) for s in sizes) + " /").encode()
    return deck.replace(original, patch), meta["deck_sha256"], [float(s) for s in sizes]


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(2048, 2048),
    timeout=360,
    max_containers=1,
    single_use_containers=True,
)
def reference(files, runner):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "run.py").write_bytes(runner)
        flow = runpy.run_path(str(root / "run.py"))
        for name, (deck, parent, steps) in files.items():
            path = root / (name + ".DATA")
            path.write_bytes(deck)
            flags = [
                "--tolerance-cnv=0.0001",
                "--tolerance-cnv-relaxed=0.0001",
                "--tolerance-mb-relaxed=1e-7",
            ]
            stats = flow["run"](["flow", path, "--output-dir=" + directory, *flags])
            dest = path.with_suffix(".csv")
            flow["export"](path, dest)
            spec = dict(flow["arrays"](path.with_suffix(".SMSPEC")))
            col = spec["KEYWORDS"].index("TIME")
            days = [
                row[col]
                for key, row in flow["arrays"](path.with_suffix(".UNSMRY"))
                if key == "PARAMS"
            ]
            meta = {
                "parent_deck_sha256": parent,
                "deck_sha256": hashlib.sha256(deck).hexdigest(),
                "csv_sha256": hashlib.sha256(dest.read_bytes()).hexdigest(),
                "version": subprocess.check_output(
                    ["flow", "--version"], text=True
                ).strip(),
                "command": ["flow", path.name, *flags],
                "durations": steps,
                "summary_days": days,
                "with_output": stats,
            }
            yield name, dest.read_bytes(), meta


@app.local_entrypoint()
def main(refine: bool = False):
    files = {case: prepare(case, refine) for case in ("TARBERT", "NESS")}
    root = Path("results/scale", "refined" if refine else "matched")
    root.mkdir(exist_ok=True)
    for name, csv_data, meta in reference.remote_gen(
        files, Path("bench/flow/run.py").read_bytes()
    ):
        (root / (name + ".csv")).write_bytes(csv_data)
        (root / (name + ".json")).write_text(json.dumps(meta, indent=2) + "\n")
        print(name, meta["summary_days"], meta["with_output"], flush=True)
