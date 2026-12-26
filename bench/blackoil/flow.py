"""Paired CPU and NVIDIA GPU OPM Flow using the official CUDA build."""

from pathlib import Path

import modal

app = modal.App("darcy-blackoil-flow")
OPM = "openporousmedia/opmreleases:2026.10_nvidia"
image = modal.Image.from_registry(
    OPM, add_python="3.12", setup_dockerfile_commands=["USER root", "ENTRYPOINT []", "CMD []"]
)
CASES = ("SPE1CASE1", "SPE1CASE2", "SPE3CASE1", "SPE3CASE2", "SPE9")


def measure(command, trace=None, gpu_markers=("DILU update", "DILU apply")):
    """Measure a single Linux child process, reading Flow's internal statistics."""
    import os
    import re
    import subprocess
    import tempfile
    import time

    env = os.environ.copy()
    if trace:
        env["CUDA_INJECTION64_PATH"] = str(trace)
    with tempfile.TemporaryFile() as output:
        start = time.perf_counter()
        p = subprocess.Popen(command, stdout=output, stderr=subprocess.STDOUT, env=env)
        _, status, usage = os.wait4(p.pid, 0)
        wall = time.perf_counter() - start
        p.returncode = os.waitstatus_to_exitcode(status)
        output.seek(0)
        log = output.read().decode(errors="replace")
    if p.returncode:
        raise RuntimeError(f"Flow failed ({p.returncode})\n{log[-2400:]}")
    if re.search(r"fall(?:ing)? back to (?:the )?(?:cpu|host)|cpu fallback", log, re.IGNORECASE):
        raise RuntimeError("Flow reported fallback to the CPU")
    stats = {
        "wall_s": round(wall, 6),
        "user_s": usage.ru_utime,
        "kernel_s": usage.ru_stime,
        "peak_rss_kib": usage.ru_maxrss,
    }
    for key, label in [
        ("threads", "Threads per MPI process"),
        ("steps", "Number of timesteps"),
        ("newton", "Overall Newton Iterations"),
        ("linear", "Overall Linear Iterations"),
        ("simulation_s", "Simulation time"),
        ("io_s", "Output write time"),
        ("assembly_s", "Assembly time"),
        ("linear_s", "Linear solve time"),
    ]:
        match = re.search(rf"{label}:\s+([0-9.]+)", log)
        if not match:
            raise ValueError(f"Missing {label} in {log[-1500:]}")
        stats[key] = float(match[1]) if key.endswith("_s") else int(match[1])
    if stats["threads"] != 1:
        raise ValueError("Expected one CPU thread per MPI process")
    if "--linear-solver-accelerator=gpu" in command:
        stats["gpu_log"] = [
            x.strip() for x in log.splitlines() if "GPU: " in x or "Kernel tuning completed" in x
        ]
        for marker in ("GPU: NVIDIA H100", *gpu_markers):
            if not any(marker in line for line in stats["gpu_log"]):
                raise ValueError(f"Missing accelerator confirmation for {marker}")
    elif "DILU apply" in log and "Kernel tuning completed" in log:
        raise ValueError("Unexpected GPU DILU tuning in CPU mode")

    return stats


def profile(path, kernels=("cuSolveLower", "cuSolveUpper")):
    records = []
    for line in path.read_text().splitlines():
        count, duration, name = line.split("\t")
        records.append({"kernel": name, "launches": int(count), "time_ns": int(duration)})
    if not any(r["time_ns"] > 0 for r in records):
        raise RuntimeError("No device kernel activity")
    for kernel in kernels:
        if not any(kernel in r["kernel"] and r["time_ns"] > 0 for r in records):
            raise RuntimeError(f"No device activity from {kernel} kernels")
    records.sort(key=lambda x: -x["time_ns"])
    print("Observed GPU kernels", [(r["kernel"][:100], r["launches"]) for r in records[:7]])
    return records


@app.function(
    image=image,
    gpu="H100",
    cpu=(4, 4),
    memory=(8192, 8192),
    max_containers=1,
    timeout=900,
    scaledown_window=2,
)
def compare(files: dict[str, bytes], cases: list[str], repeats: int):
    import hashlib
    import json
    import os
    import statistics
    import subprocess
    import sys
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        for name, content in files.items():
            path = Path(name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        sys.path.insert(0, tmp)
        from run import export

        os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        cuda = Path("/usr/local/cuda")
        cupti = cuda / "extras" / "CUPTI"
        tracer = Path(tmp, "trace.so")
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-shared",
                "-fPIC",
                "-O2",
                "flow_trace.cpp",
                f"-I{cuda}/include",
                f"-I{cupti}/include",
                f"-L{cupti}/lib64",
                f"-L{cuda}/lib64",
                f"-Wl,-rpath,{cupti}/lib64:{cuda}/lib64",
                "-lcupti",
                "-o",
                tracer,
            ],
            check=True,
        )
        smi = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"],
            text=True,
        ).strip()
        version = subprocess.check_output(["flow", "--version"], text=True).strip()
        cpu = Path("/proc/cpuinfo").read_text().split("\n\n")[0]
        cpu = {
            k.strip(): v.strip()
            for line in cpu.splitlines()
            if ":" in line
            for k, v in [line.split(":", 1)]
            if k.strip() in {"vendor_id", "cpu family", "model"}
        }
        print(version, cpu, smi)
        settings = {
            mode: [
                "--linear-solver=dilu",
                f"--linear-solver-accelerator={mode}",
                "--matrix-add-well-contributions=true",
                "--threads-per-process=1",
            ]
            for mode in ("gpu", "cpu")
        }
        for case in cases:
            deck = next(Path(".data").glob(f"*/{case}.DATA"))
            results = {}
            saved = {}
            for kind, flags in settings.items():
                metric = {
                    "case": case,
                    "cpu": cpu,
                    "gpu": smi,
                    "version": version,
                    "image": OPM,
                    "options": flags,
                    "deck_sha256": hashlib.sha256(deck.read_bytes()).hexdigest(),
                    "runs": [],
                }
                with tempfile.TemporaryDirectory() as output:
                    cmd = ["flow", str(deck), "--output-dir=" + output, *flags]
                    metric["with_output"] = measure(cmd, tracer if kind == "gpu" else None)
                    if kind == "gpu":
                        metric["cupti"] = profile(Path("kernels.tsv"))
                        Path("kernels.tsv").unlink()
                    dest = Path(output, case + ".csv")
                    export(Path(output, case), dest)
                    saved[f"flow-{kind}/{case}.csv"] = dest.read_bytes()
                results[kind] = metric
            for i in range(repeats):
                for kind in list(settings)[:: (-1 if i % 2 else 1)]:
                    with tempfile.TemporaryDirectory() as output:
                        cmd = [
                            "flow",
                            str(deck),
                            "--output-dir=" + output,
                            *settings[kind],
                            "--output-mode=none",
                            "--enable-ecl-output=false",
                        ]
                        trial = measure(cmd)
                        if any(Path(output).glob("*.UN*")):
                            raise ValueError("Unwanted binary output")
                    results[kind]["runs"].append(trial)
                    print(case, kind, trial)
            for kind, metric in results.items():
                for key in ["wall_s", "simulation_s", "linear_s", "peak_rss_kib"]:
                    metric["median_" + key] = statistics.median(r[key] for r in metric["runs"])
                saved[f"flow-{kind}/{case}.json"] = (json.dumps(metric, indent=2) + "\n").encode()
            yield saved


@app.local_entrypoint()
def main(cases: str = ",".join(CASES), repeats: int = 3):
    names = cases.split(",")
    if not set(names) <= set(CASES) or not 1 <= repeats <= 5:
        raise ValueError("Unknown case or unsupported number of trials")
    paths = [Path(".data", case[:4].lower(), case + ".DATA") for case in names]
    if "SPE9" in names:
        paths += [Path(".data/spe9", inc) for inc in ("TOPSVALUES.DATA", "PERMVALUES.DATA")]
    files = {str(p): p.read_bytes() for p in paths}
    files["run.py"] = Path("bench/flow/run.py").read_bytes()
    files["flow_trace.cpp"] = Path("bench/blackoil/flow_trace.cpp").read_bytes()
    for artifacts in compare.remote_gen(files, names, repeats):
        for name, data in artifacts.items():
            path = Path("results/blackoil", name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        print(f"Saved {list(artifacts)}")
