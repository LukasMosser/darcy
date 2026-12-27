"""Unmodified serial Flow releases through the first Norne HTO pulse."""

import hashlib
import json
import mmap
import re
import runpy
import struct
import subprocess
import tempfile
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-stock-pulse")
stable = modal.Image.from_dockerfile("bench/flow/Dockerfile")
recent = (
    runpy.run_path("bench/blackoil/flow.py")["image"]
    if modal.is_local()
    else modal.Image.debian_slim()
)
settings = {
    "cpu": (1, 1),
    "memory": (6144, 6144),
    "timeout": 1100,
    "retries": 0,
    "max_containers": 1,
    "single_use_containers": True,
}


def stock(files, opts, reports):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, buf in files.items():
            dst = root / name
            dst.parent.mkdir(exist_ok=True, parents=True)
            dst.write_bytes(zlib.decompress(buf))
        helper = runpy.run_path(str(root / "bench/norne/history_flow.py"))
        stats, log = helper["trial"](root, opts)
        stats.update(
            command=helper["FLOW"] + opts,
            version=subprocess.check_output(
                ["flow", "--version"], cwd=root, text=True, stderr=subprocess.STDOUT
            ).strip()[-200:],
            cpu=Path("/proc/cpuinfo").read_text().splitlines()[:6],
        )
        base = root / "NORNE_ATW2013.DATA"
        outputs = {
            ext: zlib.compress(base.with_suffix(ext).read_bytes(), 1)
            for ext in (".SMSPEC", ".UNSMRY", ".EGRID", ".INIT")
        }
        outputs[".log"] = zlib.compress(log.encode(), 1)
        marker = struct.pack(">I8sI4sII", 16, b"SEQNUM  ", 1, b"INTE", 16, 4)
        with (
            base.with_suffix(".UNRST").open("rb") as stream,
            mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data,
        ):
            for day, seq in reports.items():
                start = data.find(marker + struct.pack(">II", seq, 4))
                if start < 0:
                    raise ValueError(f"missing SEQNUM {seq}")
                end = data.find(marker, start + 1)
                outputs[f".{day}.UNRST"] = zlib.compress(
                    data[start : len(data) if end < 0 else end], 1
                )
        return stats, outputs


@app.function(image=stable, **settings)
def debian(files, opts, reports):
    return stock(files, opts, reports)


@app.function(
    image=recent.env(
        {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    ),
    **settings,
)
def official(files, opts, reports):
    return stock(files, opts, reports)


@app.local_entrypoint()
def main(release: str = "both"):
    flow = runpy.run_path("bench/norne/full_flow.py")
    files, opts, _ = flow["prepare"](event_check=True)
    sch = flow["SCHEDULE"]
    raw = zlib.decompress(files[sch])
    reports = {}
    for day in (685, 725):
        pos = raw.index(f"-- {day}.000000 days from start".encode())
        end = raw.index(b"\n/", pos) + 2
        reports[day] = len(re.findall(rb"(?m)^DATES[ \t]*$", raw[:end])) + sum(
            int(n) for n in re.findall(rb"(?m)^TSTEP\n (\d+)\*0\.25", raw[:end])
        )
    files[sch] = zlib.compress(raw[:end] + b"\nEND\n", 1)
    hashes = {
        k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
        for k in (flow["DECK"], sch)
    }
    print("pulse reports", reports, hashes, flush=True)
    runners = {"2024.10": debian, "2026.10": official}
    calls = {
        key: runner.spawn(files, opts, reports)
        for key, runner in runners.items()
        if release in ("both", key)
    }
    if not calls:
        raise ValueError("unknown release")
    for key, call in calls.items():
        stats, outputs = call.get()
        stats.update(input_sha256=hashes, reports=reports)
        out = Path(".data") / ("norne-pulse-" + key)
        out.mkdir(parents=True, exist_ok=True)
        for ext, buf in outputs.items():
            (out / ("NORNE_ATW2013" + ext)).write_bytes(zlib.decompress(buf))
        (out / "timing.json").write_text(json.dumps(stats, indent=2) + "\n")
        print(key, stats["version"], stats["simulation_s"], flush=True)
