"""Run a bounded single-core Julia diagnostic on the common Norne inputs."""

import runpy
import subprocess
import tempfile
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-252-jutul")
image = (
    runpy.run_path("bench/spe10/jutul_modal.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
ROOT = Path(".data/norne-252-jutul-modal")
RESULT = Path("results/norne/events/jutul_modal.json")


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(12288, 12288),
    timeout=850,
    max_containers=1,
    retries=0,
    scaledown_window=2,
    single_use_containers=True,
)
def benchmark(files, driver, deck, repeats):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, chunk in files.items():
            path = folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(chunk))
        cpu = {}
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines():
            key, _, value = line.partition(":")
            if key.strip() in ("vendor_id", "cpu family", "model"):
                cpu[key.strip()] = value.strip()
        worker = {"cpu_cores": 1, "memory_mib": 12288, "cpu": cpu}
        print(worker, flush=True)
        (folder / "events_jutul.jl").write_text(driver)
        cmd = [
            "julia",
            "--startup-file=no",
            "--project=/project",
            "--threads=1",
            "events_jutul.jl",
            deck,
            "output.json",
            str(repeats),
        ]
        lines = []
        with subprocess.Popen(
            cmd,
            cwd=folder,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        ) as proc:
            for line in proc.stdout:
                lines.append(line)
                if line.startswith("{"):
                    print(line.rstrip(), flush=True)
            if proc.wait():
                raise RuntimeError("Julia failed: " + "".join(lines)[-2400:])
        return worker, "".join(lines), (folder / "output.json").read_text()


@app.local_entrypoint()
def main(repeats: int = 3):
    if not 1 <= repeats <= 3:
        raise ValueError("Choose 1 through 3 timed repetitions")
    flow = runpy.run_path("bench/norne/events_flow.py")
    helper = runpy.run_path("bench/norne/events_jutul.py")
    files = flow["inputs"]()
    for name, chunk in files.items():
        path = ROOT / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(zlib.decompress(chunk))
    worker, log, data = benchmark.remote(
        files, Path("bench/norne/events_jutul.jl").read_text(), flow["DECK"], repeats
    )
    (ROOT / "diagnostic.log").write_text(log)
    (ROOT / "output.json").write_text(data)
    helper["report"](flow["DAYS"], repeats, ROOT, RESULT, worker)
