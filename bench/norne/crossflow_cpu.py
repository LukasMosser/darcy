"""Bounded one-thread Norne runs. Raw reports stay local for crossflow.py."""

import hashlib
import json
import os
import runpy
import subprocess
import tempfile
import time
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-crossflow")
image = (
    runpy.run_path("bench/norne/time_init.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
DECK = "NORNE_ATW2013.DATA"
MODES = {
    "fast": ["--newton-only", "--max-dt", "3", "--flow-tracers"],
    "event": ["--event-steps", "--max-dt", "3", "--flow-tracers"],
    "refined": ["--endpoints", "event-steps.txt", "--flow-tracers"],
    "replay": ["--endpoints", "steps.txt", "--flow-tracers"],
    "shutdown": ["--endpoints", "shut-steps.txt", "--flow-tracers"],
}


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=3200,
    max_containers=4,
    single_use_containers=True,
    retries=0,
)
def solve(mode, files):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, compressed in files.items():
            p = root / name
            p.parent.mkdir(exist_ok=True, parents=True)
            p.write_bytes(zlib.decompress(compressed))
        subprocess.run(
            ["cargo", "build", "--release", "--locked", "--bin", "darcy-history"],
            cwd=root,
            check=True,
        )
        args = ["target/release/darcy-history", DECK, "--all", *MODES[mode]]
        with tempfile.TemporaryFile() as out:
            start = time.monotonic()
            with subprocess.Popen(
                args, cwd=root, stdout=out, env={**os.environ, "DARCY_AMG_THREADS": "1"}
            ) as proc:
                _, status, usage = os.wait4(proc.pid, 0)
                elapsed = time.monotonic() - start
                proc.returncode = os.waitstatus_to_exitcode(status)
            if proc.returncode:
                raise RuntimeError(f"{mode} solver exit {proc.returncode}")
            out.seek(0)
            raw = out.read()
        result = json.loads(raw)
        if (
            result["accepted"] != len(result["reports"])
            or result["reports"][-1]["TIME"] != 3312
        ):
            raise ValueError("incomplete history")
        result.update(
            peak_rss_kib=usage.ru_maxrss,
            process_s=elapsed,
            command=args,
            stdout_sha256=hashlib.sha256(raw).hexdigest(),
            cpu=Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()[:6],
            rustc=subprocess.check_output(["rustc", "--version"], text=True).strip(),
        )
        return mode, zlib.compress(json.dumps(result, allow_nan=False).encode(), 1)


@app.local_entrypoint()
def main(root: str = ".", modes: str = "fast,event,replay,shutdown"):
    requested = modes.split(",")
    if not set(requested) <= MODES.keys() or len(set(requested)) != len(requested):
        raise ValueError("expected distinct study modes")
    files, sha, manifest = runpy.run_path("bench/norne/full_gpu.py")["payload"](
        Path(root), False
    )
    # Use just the solver, the verified Norne inputs and the pressure grids.
    files = {k: v for k, v in files.items() if not k.startswith("tests/")}
    for p in ("steps.txt", "shut-steps.txt"):
        files[p] = zlib.compress((Path("results/norne/pressure") / p).read_bytes())
    if "refined" in requested:
        files["event-steps.txt"] = zlib.compress(
            Path("results/norne/crossflow/event-steps.txt").read_bytes()
        )
    out = Path(".data/crossflow") / sha[:12]
    out.mkdir(exist_ok=True, parents=True)
    print(out, flush=True)
    for name, blob in solve.map(
        requested, kwargs={"files": files}, order_outputs=False
    ):
        data = json.loads(zlib.decompress(blob))
        data.update(source_sha256=sha, manifest_sha256=manifest)
        (out / f"{name}.json").write_text(json.dumps(data, allow_nan=False) + "\n")
        print(
            name, data["accepted"], data["simulation_s"], data["process_s"], flush=True
        )
