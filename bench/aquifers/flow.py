"""One bounded CPU job for the FIELD aquifer cross-check."""

import hashlib
import json
import re
import runpy
import subprocess
import tempfile
from pathlib import Path

import modal

app = modal.App("darcy-aquifer-reference")


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(2048, 2048),
    timeout=90,
    max_containers=1,
    single_use_containers=True,
    retries=0,
)
def reference(decks, options):
    version = subprocess.check_output(
        ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"], text=True
    ).strip()
    if not version.startswith("2024.10"):
        raise ValueError(version)
    results = {}
    for name, deck in decks.items():
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, name + ".DATA")
            path.write_bytes(deck)
            proc = subprocess.run(
                ["flow", path.name, *options],
                cwd=tmp,
                check=False,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                errors="replace",
                timeout=20,
            )
            files = {
                ext: path.with_suffix(ext).read_bytes()
                for ext in (".SMSPEC", ".UNSMRY")
                if path.with_suffix(ext).exists()
            }
            results[name] = proc.returncode, proc.stdout, files
    return version, results


@app.local_entrypoint()
def main():
    study = runpy.run_path("bench/aquifers/compare.py")
    decks = study["decks"]()
    arrays = runpy.run_path("bench/flow/run.py")["arrays"]
    version, results = reference.remote(decks, study["FLOW_OPTIONS"])
    out = {"package": version, "options": study["FLOW_OPTIONS"], "cases": {}}
    for name, (status, log, files) in results.items():
        print(name, status)
        if status or len(files) != 2:
            print(log[-4000:])
            continue
        with tempfile.TemporaryDirectory() as tmp:
            for ext, data in files.items():
                Path(tmp, name + ext).write_bytes(data)
            spec = dict(arrays(Path(tmp, name + ".SMSPEC")))
            vectors = list(
                zip(spec["KEYWORDS"], spec["NUMS"], spec["UNITS"], strict=True)
            )
            fields = {"TIME", "BPR", "AAQP", "AAQR", "AAQT", "FWIP"}
            selected = {
                key: i for i, (key, _, _) in enumerate(vectors) if key in fields
            }
            rows = [
                {key: data[i] for key, i in selected.items()}
                for kind, data in arrays(Path(tmp, name + ".UNSMRY"))
                if kind == "PARAMS"
            ]
        print(rows)
        out["cases"][name] = {
            "deck_sha256": hashlib.sha256(decks[name]).hexdigest(),
            "vectors": {key: vectors[i][1:] for key, i in selected.items()},
            "steps": int(re.search(r"Number of timesteps:\s+(\d+)", log)[1]),
            "reports": rows,
        }
    if len(out["cases"]) != len(decks):
        raise ValueError("Missing aquifer references")
    path = Path("results/aquifers/flow.json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2) + "\n")
