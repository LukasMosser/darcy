"""From repo root run modal run bench/spe10/gpu.py [--until 1]"""
import json
from pathlib import Path

import modal

app = modal.App("darcy-cuda")
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .apt_install("ca-certificates", "curl", "build-essential")
    .run_commands("curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain 1.88.0")
    .env({"PATH": "/root/.cargo/bin:/usr/local/cuda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"})
    .add_local_file("bench/spe10/fetch.py", "/case/fetch.py", copy=True)
    .run_commands("cd /case && python fetch.py")
)


resources = dict(image=image, cpu=(4, 4), memory=(16384, 16384), timeout=1200,
                 max_containers=1, scaledown_window=2, single_use_containers=True)


def simulate(arch, files, until, verbose, seconds, smoke, repeats):
    import hashlib
    import os
    import subprocess as sp
    import time
    os.chdir("/case")
    for name, content in files.items():
        path = Path(name)
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(content)
    gpu = sp.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                           "--format=csv,noheader"], text=True).strip()
    deck = Path(".data/spe10/SPE10-MOD02-01.DATA")
    yield dict(gpu=gpu, deck_sha256=hashlib.sha256(deck.read_bytes()).hexdigest(), rust=sp.check_output(["rustc", "-V"], text=True).strip())
    if not files:
        return
    os.environ["CUDA_ARCH"] = arch
    sp.run(["cargo", "build", "--release", "--locked", "--features=cuda", "--bin=darcy-cuda"], check=True)
    if smoke:
        sp.run(["cargo", "test", "--release", "--locked", "--features=cuda", "--test=water"], check=True)
    command = ["target/release/darcy-cuda", str(deck), str(until)]
    if verbose:
        command.append("--verbose")
    for trial in range(1, repeats + 1):
        start = time.monotonic()
        with sp.Popen(["timeout", str(seconds), *command], text=True, stdout=sp.PIPE) as proc:
            for line in proc.stdout:
                yield dict(trial=trial, row=line.strip(), wall_s=round(time.monotonic() - start, 4))
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        yield dict(trial=trial, exit_code=proc.returncode, wall_s=round(time.monotonic() - start, 4),
                   peak_rss_kib=usage.ru_maxrss)
        if proc.returncode:
            return


@app.function(gpu="H100", **resources)
def hopper(*args):
    yield from simulate("sm_90", *args)


@app.function(gpu="B200", **resources)
def blackwell(*args):
    yield from simulate("sm_100", *args)


@app.local_entrypoint()
def main(until: int = 2000, verbose: bool = False, seconds: int = 250, gpu: str = "H100",
         smoke: bool = False, repeats: int = 1):
    if not 0 < until <= 2000:
        raise ValueError("Specify an end day of 1 through 2000")
    if repeats not in (1, 3) or not 0 < seconds * repeats <= 1050:
        raise ValueError("Choose 1 or 3 repeats, up to 1050 seconds in total")
    run = {"H100": hopper, "B200": blackwell}[gpu]
    paths = [Path("Cargo.toml"), Path("Cargo.lock"), Path("build.rs"), *Path("src").rglob("*.rs"),
             *Path("cuda").glob("*.cu*")]
    if smoke:
        paths += [Path(p) for p in ("tests/water.rs", "tests/water.DATA", "tests/small.DATA")]
    files = {str(p): p.read_bytes() for p in paths}
    dest = Path("results/spe10")
    dest.mkdir(exist_ok=True, parents=True)
    name = "cuda" if gpu == "H100" else "b200"
    if until != 2000:
        name += f"-trial-{until}"
    meta = {"until": until, "timeout_per_run": seconds, "smoke": smoke}
    trials = []
    rows = []
    checkpoints = []
    for msg in run.remote_gen(files, until, verbose, seconds, smoke, repeats):
        if "row" in msg:
            rows.append(msg["row"])
            if len(rows) > 1:
                day = float(rows[-1].split(",")[0])
                checkpoints.append({"day": day, "wall_s": msg["wall_s"]})
                print(msg["trial"], day, msg["wall_s"], flush=True)
        elif "exit_code" in msg:
            print(msg, flush=True)
            if msg["exit_code"] or not checkpoints or abs(checkpoints[-1]["day"] - until) > 1e-6:
                raise RuntimeError("GPU run incomplete")
            trials.append((dict(msg, checkpoints=checkpoints), "\n".join(rows) + "\n"))
            rows, checkpoints = [], []
        else:
            print(msg, flush=True)
            meta.update(msg)
    if len(trials) != repeats:
        raise RuntimeError("Expected more completed trials")
    median, csv = sorted(trials, key=lambda t: t[0]["wall_s"])[repeats//2]
    meta.update(median)
    meta["trials"] = [run for run, _ in trials]
    (dest / (name + ".csv")).write_text(csv)
    (dest / (name + ".json")).write_text(json.dumps(meta, indent=2) + "\n")
    if repeats > 1:
        for run, csv in trials:
            if run != median:
                (dest / f"{name}-{run['trial']}.csv").write_text(csv)
