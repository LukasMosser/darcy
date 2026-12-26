"""Run Norne H100 Julia through day 252, 341 (--sea), 360 (--reopen) or 502 (--winter)."""

import hashlib
import json
import re
import runpy
import statistics
import subprocess
import tempfile
import time
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-252-jutul-gpu")
image = (
    runpy.run_path("bench/blackoil/jutul_modal.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
ROOT = Path(".data/norne-252-jutul-gpu")
RESULT = Path("results/norne/events/jutul_gpu.json")


@app.function(
    image=image,
    gpu="H100!",
    cpu=(4, 4),
    memory=(16384, 16384),
    timeout=1040,
    max_containers=1,
    retries=0,
    scaledown_window=2,
    single_use_containers=True,
)
def benchmark(files, driver, deck, scheme, seconds, last_day):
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
        worker = {
            "cpu_cores": 4,
            "memory_mib": 16384,
            "cpu": cpu,
            "gpu": subprocess.check_output(
                [
                    "nvidia-smi",
                    "--query-gpu=name,driver_version,memory.total",
                    "--format=csv,noheader",
                ],
                text=True,
            ).strip(),
        }
        print(worker, flush=True)
        (folder / "events_jutul.jl").write_text(driver)
        cmd = [
            "timeout",
            "--kill-after=8",
            str(seconds),
            "julia",
            "--startup-file=no",
            "--project=/gpu",
            "--threads=1",
            "events_jutul.jl",
            deck,
            "output.json",
            scheme,
            str(last_day),
        ]
        lines = []
        start = time.monotonic()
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
            code = proc.wait()
        output = folder / "output.json"
        return (
            worker,
            "".join(lines),
            output.read_text() if output.exists() else "{}",
            code,
            time.monotonic() - start,
        )


@app.local_entrypoint()
def main(
    flat: bool = False,
    cached: bool = False,
    seconds: int | None = None,
    sea: bool = False,
    reopen: bool = False,
    winter: bool = False,
):
    if seconds is None:
        seconds = 990 if winter else 540
    if not 1 <= seconds <= 990:
        raise ValueError("Choose a time limit in the range 1 to 990 seconds")
    sea = sea or reopen or winter
    flat = flat or sea
    scheme = "flat" if flat else "fused"
    folder = ROOT.with_name(ROOT.name + "-flat") if flat else ROOT
    result = RESULT.with_name("jutul_gpu_flat.json") if flat else RESULT
    flow = runpy.run_path("bench/norne/events_flow.py")
    horizon = "winter" if winter else "reopen" if reopen else "sea"
    days = flow[horizon.upper() + "_DAYS"] if sea else flow["DAYS"]
    if sea:
        folder = ROOT.with_name(f"norne-{days[-1]}-jutul-gpu-flat")
        result = RESULT.parent.with_name(horizon) / result.name
    files = flow["inputs"](sea, reopen, winter)
    deck = flow["DECK"]
    if cached:
        old = json.loads(result.read_text())
        worker, code, elapsed = old["worker"], old["returncode"], old["process_s"]
        seconds = old.get("limit_s", 540)
        log = (folder / "diagnostic.log").read_text()
        raw = (folder / "output.json").read_text()
    else:
        worker, log, raw, code, elapsed = benchmark.remote(
            files,
            Path("bench/norne/events_jutul_gpu.jl").read_text(),
            deck,
            scheme,
            seconds,
            days[-1],
        )
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "diagnostic.log").write_text(log)
        (folder / "output.json").write_text(raw)
    log = re.sub(r"\x1b\[[0-9;]*m", "", log)
    data = json.loads(raw)
    data.setdefault("secondary_scheme", scheme)
    data.update(
        worker=worker,
        returncode=code,
        limit_s=seconds,
        process_s=elapsed,
        manifest_sha256=runpy.run_path("bench/norne/fetch.py")["MANIFEST"],
        comparable=False,
        scope="Separate Modal H100 worker. One Julia and BLAS thread. Warm calls time parsing, case construction, simulation and synchronization. Reservoir execution uses ka_cuda. See host_evaluation for CPU components. No automatic CPU fallback.",
        messages=list(
            dict.fromkeys(
                line
                for line in log.splitlines()
                if line.startswith(
                    (
                        "Parser: ",
                        "Unsupported keyword:",
                        "Initialization:",
                        "Transmissibility:",
                    )
                )
            )
        ),
    )
    for k, name in (
        ("deck_sha256", deck),
        ("schedule_sha256", "INCLUDE/BC0407_HIST01122006.SCH"),
    ):
        digest = hashlib.sha256(zlib.decompress(files[name])).hexdigest()
        if data.setdefault(k, digest) != digest:
            raise ValueError(f"Different input {name}")
    # The Julia driver checkpoints each completed trial, including the last
    # report and device execution proof. Check even a time-limited sample.
    complete = code == 0 and data.get("status") == "complete"
    if (complete or data.get("trials")) and (
        data["threads"] != 1
        or data["blas_threads"] != 1
        or data["packages"]["JutulDarcy"] != "0.4.2"
        or data["packages"]["Jutul"] != "0.5.13"
        or data["packages"]["CUDA"] != "6.6.0"
        or data["proof"]["reservoir_execution"] != "SolveFullyOnDevice"
        or "CuArray" not in data["proof"]["linear_residual_type"]
        or data["secondary_scheme"] != scheme
        or (complete and len(data["trials"]) != 3)
        or [r["TIME"] for r in data["reports"]] != list(days)
        or data["final"] != data["reports"][-1]
    ):
        raise ValueError("Missing GPU execution proof or incomplete reports")
    if sea:
        # A successful water injection run alone is not evidence of tracer transport.
        warnings = [line for line in data["messages"] if "WTRACER" in line.upper()]
        data["tracer_warnings"] = warnings
        data["scope"] += (
            " Only black-oil and water injection outputs are compared. No tracer fields are exported."
        )
        print("WTRACER diagnostics", warnings)
        if complete or data.get("trials"):
            if not all(
                "FWIR" in row
                and "FWIT" in row
                and (row["TIME"] <= 252 or "WWIR_C-1H" in row)
                and (row["TIME"] <= 297 or "WOPR_E-3H" in row)
                for row in data["reports"]
            ):
                raise ValueError("Missing water injection or E-3H summary")
            if data["final"]["FWIT"] <= 0:
                raise ValueError("Missing cumulative water injection")
            if winter and not all(
                "WWIR_C-4H" in row
                and (row["TIME"] <= 441 or {"WBHP_C-2H", "WWIR_C-2H"} <= row.keys())
                for row in data["reports"]
            ):
                raise ValueError("Missing winter injection summaries")
    if not complete:
        data["status"] = "timeout" if code in (124, 137) else "failed"
        data["reasons"] = list(
            dict.fromkeys(
                line[:260] for line in log.splitlines() if line.startswith("Reason: ")
            )
        )[:4]
        print(
            "Incomplete Julia CUDA diagnostic", code, data.get("stage"), data["reasons"]
        )
    else:
        data["medians"] = {
            k: statistics.median(r[k] for r in data["trials"])
            for k in ("total_s", "setup_s", "simulation_s", "solver_s")
        }
        print(data["medians"], data["proof"])
    result.parent.mkdir(parents=True, exist_ok=True)
    result.write_text(
        json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )
    print(data["status"], result)
