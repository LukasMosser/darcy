"""Run the five stock black-oil decks on JutulDarcy with CUDA reservoir kernels."""
import json
import runpy
from pathlib import Path

import modal

app = modal.App("darcy-blackoil-jutul")
base_image = runpy.run_path("bench/spe10/jutul_modal.py")["image"] if modal.is_local() else modal.Image.debian_slim()


def prepare_cuda():
    import subprocess
    from pathlib import Path

    # Keep a separate project because the older benchmarks use JutulDarcy 0.3.
    Path("/gpu").mkdir(exist_ok=True)
    Path("/gpu/Project.toml").write_text("""
[deps]
CUDA = "052768ef-5323-5732-b1bb-66c8b64840ba"
GeoEnergyIO = "3b1dd628-313a-45bb-9d8d-8f3c48dcb5d4"
JSON = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
Jutul = "2b460a1a-8a2b-45b2-b125-b5c536396eb9"
JutulDarcy = "82210473-ab04-4dce-b31b-11573c4f8e0a"
[compat]
CUDA = "=6.6.0"
Jutul = "=0.5.13"
JutulDarcy = "=0.4.2"
[extras]
CUDA_Runtime_jll = "76a88914-d11a-5bdc-97e0-2f5a05c973a2"
CUDA_Compiler_jll = "d1e2174e-dfdc-576e-b43e-73b79eb1aca8"
""")
    Path("/gpu/LocalPreferences.toml").write_text("""
[CUDA_Runtime_jll]
version = "12.8"
[CUDA_Compiler_jll]
version = "12.8"
""")
    subprocess.run([
        "julia", "--project=/gpu", "--startup-file=no", "-e",
        "import Pkg; Pkg.Registry.update(); Pkg.instantiate(;allow_autoprecomp=false); Pkg.precompile()",
    ], check=True, timeout=880)


image = base_image.run_function(prepare_cuda, cpu=8, memory=32768, timeout=920)


def execute(case, device, files):
    import json
    import subprocess
    import time
    from pathlib import Path

    for name, data in files.items():
        Path(name).write_bytes(data)
    gpu = device == "gpu"
    hardware = {}
    if gpu:
        hardware["nvidia_smi"] = subprocess.check_output([
            "nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"
        ], text=True).strip()
    cpu = Path("/proc/cpuinfo").read_text().split("\n\n")[0]
    hardware["cpu"] = {k.strip(): v.strip() for line in cpu.splitlines()
                       for k, v in [line.split(":", 1)] if k.strip() in
                       {"model name", "vendor_id", "cpu family", "model"}}
    print(case, device, hardware, flush=True)
    command = ["timeout", "--kill-after=8", "420" if gpu else "280", "julia", "--startup-file=no",
               "--threads=1", "--project=/gpu", "jutul.jl", case + ".DATA", device]
    start = time.monotonic()
    log = []
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as p:
        for line in p.stdout:
            if len(log) < 50 or line.startswith(("Warm", "First")):
                log.append(line[:600])
                print(case, device, line.rstrip()[:300], flush=True)
    wall = time.monotonic() - start
    if p.returncode:
        return {"case": case, "device": device, "returncode": p.returncode, "wall_s": wall,
                "hardware": hardware, "error": "".join(log)}
    meta = json.loads(Path("result.json").read_text())
    meta.update(hardware=hardware, wall_s=wall, returncode=0)
    return {"case": case, "device": device, "returncode": 0, "metadata": meta,
            "csv": Path("result.csv").read_text()}


@app.function(image=image, gpu="H100!", cpu=(4, 4), memory=(16384, 16384),
              timeout=450, max_containers=2, scaledown_window=2, single_use_containers=True)
def run_gpu(case, files):
    return execute(case, "gpu", files)


@app.function(image=image, cpu=(4, 4), memory=(16384, 16384),
              timeout=310, max_containers=2, scaledown_window=2, single_use_containers=True)
def run_cpu(case, files):
    return execute(case, "cpu", files)


CASES = ("SPE1CASE2", "SPE3CASE2", "SPE9", "SPE1CASE1", "SPE3CASE1")


@app.local_entrypoint()
def main(device: str = "both", cases: str = "", build_only: bool = False):
    if build_only:
        return
    if device not in ("cpu", "gpu", "both"):
        raise ValueError("Use --device cpu, gpu or both")
    selected = cases.split(",") if cases else CASES
    if not set(selected) <= set(CASES) or len(set(selected)) != len(selected):
        raise ValueError(f"Choose non-repeated --cases from {CASES}")
    pending = []
    for case in selected:
        source = Path(".data", case[:4].lower())
        files = {case + ".DATA": (source / (case + ".DATA")).read_bytes(),
                 "jutul.jl": Path("bench/blackoil/jutul.jl").read_bytes()}
        if case == "SPE9":
            for name in ("PERMVALUES.DATA", "TOPSVALUES.DATA"):
                files[name] = (source / name).read_bytes()
        for mode, run in [("gpu", run_gpu), ("cpu", run_cpu)]:
            if device in ("both", mode):
                pending.append(run.spawn(case, files))
    failures = []
    while pending:
        for call in list(pending):
            try:
                message = call.get(timeout=2)
            except TimeoutError:
                continue
            pending.remove(call)
            name, mode = message["case"], message["device"]
            out = Path("results/blackoil", "jutul-" + mode)
            out.mkdir(parents=True, exist_ok=True)
            if message["returncode"]:
                print("Failed", name, mode, message["returncode"], message["error"][:1600], flush=True)
                failures.append((name, mode))
                continue
            meta = message["metadata"]
            print(name, mode, json.dumps(meta), flush=True)
            (out / (name + ".csv")).write_text(message["csv"])
            (out / (name + ".json")).write_text(json.dumps(meta, indent=2) + "\n")
    if failures:
        raise RuntimeError(f"Incomplete Jutul runs {failures}")
