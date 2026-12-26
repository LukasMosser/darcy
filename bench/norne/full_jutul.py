"""Bounded JutulDarcy CPU run with the complete Flow benchmark schedule."""

import hashlib
import json
import runpy
import subprocess
import tempfile
import zlib
from contextlib import nullcontext
from pathlib import Path

import modal

app = modal.App("darcy-norne-full-jutul")
image = (
    runpy.run_path("bench/spe10/jutul_modal.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(12288, 12288),
    timeout=1660,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def run(files, driver):
    return execute(files, driver, False)


gpu_image = (
    runpy.run_path("bench/blackoil/jutul_modal.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)


@app.function(
    image=gpu_image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=1850,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def accelerator(files, driver):
    return execute(files, driver, True)


def execute(files, driver, gpu):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, data in files.items():
            target = root / name
            target.parent.mkdir(exist_ok=True, parents=True)
            target.write_bytes(zlib.decompress(data))
        (root / "full.jl").write_text(driver)
        command = [
            "julia",
            "--startup-file=no",
            "--project=/project",
            "--threads=1",
            "full.jl",
        ]
        sample = nullcontext(None)
        if gpu:
            command[2] = "--project=/gpu"
            command.append("--gpu")
            sample = runpy.run_path(str(root / "device_memory.py"))["sample"]()
        with (
            sample as memory,
            subprocess.Popen(
                command,
                cwd=root,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            ) as proc,
        ):
            log = []
            for line in proc.stdout:
                log.append(line)
                if line.startswith("{"):
                    print(line.strip(), flush=True)
            status = proc.wait()
        if status:
            print("".join(log)[-3000:])
            return None, "".join(log)
        result = json.loads((root / "output.json").read_text())
        if gpu:
            result["vram"] = memory
        return json.dumps(result), "".join(log)


@app.local_entrypoint()
def main(gpu: bool = False):
    src = runpy.run_path("bench/norne/full_flow.py")
    files = {k: v for k, v in src["payload"]().items() if not k.startswith("bench/")}
    prefix = runpy.run_path("bench/norne/events_flow.py")["inputs"](winter=True)
    files.update({"prefix/" + k: v for k, v in prefix.items()})
    if gpu:
        files["device_memory.py"] = zlib.compress(
            Path("bench/norne/device_memory.py").read_bytes()
        )
    raw, log = (accelerator if gpu else run).remote(
        files, Path("bench/norne/full_jutul.jl").read_text()
    )
    dest = Path(".data/norne-full-jutul-gpu" if gpu else ".data/norne-full-jutul")
    dest.mkdir(exist_ok=True)
    (dest / "run.log").write_text(log)
    if not raw:
        raise RuntimeError("Julia did not complete, inspect run.log")
    data = json.loads(raw)
    data["input_sha256"] = {
        k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
        for k in (src["DECK"], src["SCHEDULE"])
    }
    (dest / "run.json").write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
