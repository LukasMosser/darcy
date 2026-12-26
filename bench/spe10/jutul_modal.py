"""Run with 'modal run bench/spe10/jutul_modal.py' from the repository root."""
from pathlib import Path
import json
import modal

app = modal.App("darcy-jutul-spe10")


def prepare():
    import subprocess

    subprocess.run([
        "julia", "--project=/project", "--startup-file=no", "-e",
        "import Pkg; Pkg.instantiate(; allow_autoprecomp=false); Pkg.precompile()",
    ], check=True, timeout=820)


image = (
    modal.Image.from_registry("julia:1.11.6-bookworm", add_python="3.11")
    .env({"JULIA_NUM_PRECOMPILE_TASKS": "8", "JULIA_CPU_TARGET": "generic",
          "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    .add_local_dir("bench/julia", "/project", copy=True)
    .run_function(prepare, cpu=8, memory=32768, timeout=850)
)


@app.function(image=image, cpu=(16, 16), memory=(65536, 98304), timeout=4200,
              max_containers=1, scaledown_window=2, single_use_containers=True)
def benchmark(fetch_source: str, driver: str, seconds: int):
    import os
    import runpy
    import subprocess
    import time

    Path("fetch.py").write_text(fetch_source)
    Path("jutul.jl").write_text(driver)
    t0 = time.monotonic()
    deck = runpy.run_path("fetch.py")["fetch"]()
    yield dict(event="fetched", seconds=time.monotonic() - t0)
    command = [
        "timeout", str(seconds), "julia", "--startup-file=no", "--project=/project",
        "--threads=16", "--heap-size-hint=55G", "jutul.jl", str(deck),
    ]
    os.environ["JULIA_NUM_THREADS"] = "16"
    with subprocess.Popen(command, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT) as process:
        for line in process.stdout:
            if line.startswith("DARCY "):
                yield json.loads(line[6:])
            else:
                print(line.rstrip(), flush=True)
        yield dict(event="exit", code=process.wait(), elapsed_s=time.monotonic() - t0)


@app.local_entrypoint()
def main(seconds: int = 3750, build_only: bool = False):
    import csv

    if build_only:
        return
    if not 1 <= seconds <= 3750:
        raise ValueError("Expected 1–3750 seconds")
    output = Path("results/spe10")
    output.mkdir(parents=True, exist_ok=True)
    src = Path("bench/spe10")
    history = output / "jutul.csv"
    events = output / "jutul.jsonl"
    complete = False
    exit_code = None
    with events.open("w") as log, history.open("w", newline="") as stream:
        writer = None
        for msg in benchmark.remote_gen((src / "fetch.py").read_text(), (src / "jutul.jl").read_text(), seconds):
            print(json.dumps(msg), flush=True)
            print(json.dumps(msg), file=log, flush=True)
            if msg["event"] == "report":
                if writer is None:
                    writer = csv.DictWriter(stream, fieldnames=msg["values"], lineterminator="\n")
                    writer.writeheader()
                writer.writerow(msg["values"])
                stream.flush()
            elif msg["event"] == "complete":
                complete = abs(msg["day"] - 2000) < 1e-7
            elif msg["event"] == "exit":
                exit_code = msg["code"]
    if not complete or exit_code != 0:
        raise RuntimeError(f"Jutul run incomplete (exit {exit_code}). Partial results saved in {output}")
