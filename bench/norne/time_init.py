"""Measure fresh day-zero Darcy and Flow processes on one CPU, with an untimed warm-up pair.

Run `modal run bench/norne/time_init.py` at the repository root after bench/norne/fetch.py.
"""

import hashlib
import json
import math
import os
import re
import runpy
import statistics
import subprocess
import tempfile
import time
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-init-cost")
image = (
    modal.Image.from_dockerfile("bench/flow/Dockerfile")
    .apt_install("curl", "ca-certificates")
    .run_commands(
        "curl --proto '=https' --tlsv1.2 -fsS https://sh.rustup.rs | "
        "RUSTUP_INIT_SKIP_PATH_CHECK=yes sh -s -- -y --profile minimal --default-toolchain 1.88.0"
    )
    .env(
        {
            "PATH": "/root/.cargo/bin:/usr/local/bin:/usr/local/sbin:/usr/sbin:/usr/bin:/sbin:/bin"
        }
    )
)
DECK = "NORNE_ATW2013.DATA"
RUST = ["target/release/darcy-init", DECK]
FLOW = ["flow", DECK, "--threads-per-process=1", "--enable-dry-run=true"]
BUILD = ["cargo", "build", "--release", "--locked", "--bin", "darcy-init"]


def trial(root, command):
    """Only process creation through wait4 completion contributes to elapsed time."""
    base = root / DECK
    for path in root.glob(base.stem + ".*"):
        if path != base:
            path.unlink()
    with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
        start = time.monotonic_ns()
        proc = subprocess.Popen(command, cwd=root, stdout=stdout, stderr=stderr)
        _, status, usage = os.wait4(proc.pid, 0)
        elapsed = (time.monotonic_ns() - start) / 1e9
        proc.returncode = os.waitstatus_to_exitcode(status)
        stdout.seek(0)
        stderr.seek(0)
        out = stdout.read().decode(errors="replace")
        err = stderr.read().decode(errors="replace")
    result = {
        "name": "darcy" if command == RUST else "flow",
        "exit": proc.returncode,
        "process_s": elapsed,
        "user_s": usage.ru_utime,
        "kernel_s": usage.ru_stime,
        "peak_rss_kib": usage.ru_maxrss,
        "output_bytes": {
            p.suffix: p.stat().st_size for p in root.glob(base.stem + ".*") if p != base
        },
    }
    if proc.returncode:
        raise RuntimeError(f"Process failed {command}\n{out[-700:]}\n{err[-700:]}")
    if command == RUST:
        result["summary"] = json.loads(out)
    else:
        log = out + err
        if "Starting time step" in log or "Simulation turned off" not in log:
            raise ValueError("Expected Flow to stop before the first step")
        report = base.with_suffix(".PRT")
        if report.exists():
            text = report.read_text(errors="replace")
            if "FIELD TOTALS" in text:
                field = text.split("FIELD TOTALS", 1)[1].split("=====", 1)[0]
                result["field_block"] = "FIELD TOTALS" + field
        m = re.search(r"active cells: (\d+) / total pore volume: (\d+) RM3", log)
        result["active_cells"] = int(m[1])
        result["pore_volume_before_minpv_rm3"] = int(m[2])
    return result


@app.function(
    image=image,
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=300,
    max_containers=1,
    retries=0,
    scaledown_window=2,
)
def benchmark(files):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, data in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(zlib.decompress(data))
        subprocess.run(BUILD, cwd=root, check=True, timeout=180)

        def version(command):
            return subprocess.check_output(command, cwd=root, text=True).strip()

        cpu = {}
        for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines():
            name, _, value = line.partition(":")
            if name.strip() in ("cpu family", "model", "model name", "vendor_id"):
                cpu[name.strip()] = value.strip()
        # Prefer suppressing EGRID/INIT while retaining a checkable field inventory.
        trial(root, RUST)
        flow = FLOW + ["--enable-ecl-output=false"]
        warm = trial(root, flow)
        if "field_block" not in warm:
            flow = FLOW
            warm = trial(root, flow)
            if "field_block" not in warm:
                raise ValueError("No dry-run inventory in PRT")
        trials = []
        for command in (RUST, flow) * 3:
            run = trial(root, command)
            trials.append(run)
            print(run["name"], run["process_s"], run["output_bytes"], flush=True)
        return {
            "cpu": cpu,
            "worker": {"cpu_cores": 1, "memory_mib": 4096, "omp_threads": 1},
            "rustc": version(["rustc", "-V"]),
            "flow": version(["flow", "--version"]),
            "package": version(
                ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"]
            ),
            "build": BUILD,
            "commands": {"darcy": RUST, "flow": flow},
            "trials": trials,
        }


def validate(result, reference, inventory):
    if result["package"] != reference["package"]:
        raise ValueError("Different Flow package from the numerical reference")
    grid = reference["grid"]
    for run in result["trials"]:
        if run["name"] == "flow":
            run["initial_field"] = inventory(run.pop("field_block"))
            if (
                run["active_cells"] != grid["active_cells"]
                or run["initial_field"] != reference["initial_field"]
            ):
                raise ValueError("Flow inventory or active cells changed")
        else:
            summary = run["summary"]
            for key in (
                "active_cells",
                "minpv_removed_cells",
                "positive_transmissibility_counts",
            ):
                if summary[key] != grid[key]:
                    raise ValueError(f"Darcy grid mismatch for {key}")
            for key, expected in reference["initial_field"].items():
                value = (
                    summary[key]
                    if key == "reference_pore_volume_rm3"
                    else summary["initial_field"][key]
                )
                tolerance = 0.05 if key.endswith("_bara") else 0.5
                if not math.isfinite(value) or abs(value - expected) > tolerance:
                    raise ValueError(f"Darcy {key} differs from Flow field report")
    result["medians"] = {
        name: {
            k: statistics.median(t[k] for t in result["trials"] if t["name"] == name)
            for k in ("process_s", "peak_rss_kib")
        }
        for name in ("darcy", "flow")
    }


@app.local_entrypoint()
def main():
    fetch = runpy.run_path("bench/norne/fetch.py")
    inputs = Path(".data/norne")
    source = [Path(name) for name in ("Cargo.toml", "Cargo.lock", "build.rs")] + list(
        Path("src").rglob("*.rs")
    )
    raw = {str(path): path.read_bytes() for path in source}
    digest = hashlib.sha256(
        b"".join(k.encode() + b"\0" + raw[k] for k in sorted(raw))
    ).hexdigest()
    for name, expected in fetch["fetch"](inputs).items():
        content = (inputs / name).read_bytes()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f"Input changed during submission: {name}")
        raw[name] = content
    result = benchmark.remote(
        {name: zlib.compress(data, 1) for name, data in raw.items()}
    )
    reference = json.loads(Path("results/model1/norne.json").read_text())
    validate(result, reference, runpy.run_path("bench/model1/norne.py")["inventory"])
    result.update(
        source_sha256=digest,
        manifest_sha256=fetch["MANIFEST"],
        scope=[
            "One untimed run of each timed configuration warms the file cache. Each measured process is fresh. Compilation, downloads, provisioning and result parsing are excluded.",
            "Darcy reads the static model, builds geometry and connections, initializes all cells and prints a field summary. Cell and edge CSV output is disabled.",
            "Flow dry run also parses the history schedule, configures its simulator and writes diagnostics including the initial PRT inventory. Per-trial file sizes show the I/O retained.",
            "Timings compare day-zero workflows only. Neither process advances the history.",
        ],
    )
    output = Path("results/norne/timings.json")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(output, result["medians"])
