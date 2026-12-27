"""Single CPU Flow study of the Norne C-4H pressure transient at day 417."""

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

app = modal.App("darcy-norne-stop-datum")
DECK = "NORNE_ATW2013.DATA"
SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"
OUT = Path(".data/norne-datum-flow")


def payload(workover=False):
    files = runpy.run_path("bench/norne/full_flow.py")["payload"]()
    raw = zlib.decompress(files[SCHEDULE])
    dates = list(re.finditer(rb"(?m)^DATES\s*\n[^\n]+/\s*\n/", raw))
    if len(dates) != 247 or b"1 'JAN' 1999" not in dates[31].group():
        raise ValueError("unexpected Norne schedule")
    baseline = raw[: dates[31].end()] + b"\nEND\n"
    raw = baseline
    for i, days in [(31, 7), (27, 4)]:
        pos = dates[i].start()
        raw = raw[:pos] + f"TSTEP\n {4 * days - 1}*0.25 /\n\n".encode() + raw[pos:]
    if re.sub(rb"(?m)^TSTEP\n \d+\*0\.25 /\n\n", b"", raw) != baseline:
        raise ValueError("changed controls")
    if workover:
        raw = runpy.run_path("bench/norne/workover.py")["at_connection"](raw)
    files[SCHEDULE] = zlib.compress(raw, 1)
    return files


def subset(path, week=False):
    marker = struct.pack(">I8sI4sII", 16, b"SEQNUM  ", 1, b"INTE", 16, 4)
    with (
        path.open("rb") as f,
        mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data,
    ):
        first = data.find(marker + struct.pack(">II", 47 if week else 58, 4))
        last = len(data) if week else data.find(marker + struct.pack(">II", 62, 4))
        if first < 0 or last <= first:
            raise ValueError("missing C-4H restart sequence")
        return data[first:last]


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=600,
    retries=0,
    max_containers=1,
    single_use_containers=True,
)
def reference(files, refined, week=False):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, chunk in files.items():
            dst = root / name
            dst.parent.mkdir(exist_ok=True, parents=True)
            dst.write_bytes(zlib.decompress(chunk))
        helper = runpy.run_path(str(root / "bench/norne/history_flow.py"))
        options = (
            [
                "--solver-max-time-step-in-days=3",
                "--tolerance-cnv=0.0001",
                "--tolerance-cnv-relaxed=0.0001",
                "--tolerance-mb-relaxed=1e-7",
            ]
            if refined
            else []
        )
        stats, log = helper["trial"](root, options)
        stats["command"] = helper["FLOW"] + options
        stats["package"] = subprocess.check_output(
            ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"], text=True
        ).strip()
        stats["cpu"] = {
            k.strip(): v.strip()
            for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
            if ":" in line
            for k, v in [line.split(":", 1)]
            if k.strip() in ("vendor_id", "cpu family", "model")
        }
        base = root / DECK
        outputs = {
            ext: zlib.compress(base.with_suffix(ext).read_bytes(), 1)
            for ext in (".SMSPEC", ".UNSMRY")
        }
        outputs[".UNRST"] = zlib.compress(subset(base.with_suffix(".UNRST"), week), 1)
        outputs[".log"] = zlib.compress(log.encode(), 1)
        return stats, outputs


@app.local_entrypoint()
def main(workover: bool = False, refined: bool = False, week: bool = False):
    out = Path(".data/norne-workover-flow") if workover else OUT
    if refined:
        out = out.with_name(out.name + "-refined")
    if week:
        out = out.with_name(out.name + "-week")
    files = payload(workover)
    stats, outputs = reference.remote(files, refined, week)
    stats["input_sha256"] = {
        k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
        for k in (DECK, SCHEDULE)
    }
    out.mkdir(parents=True, exist_ok=True)
    for ext, chunk in outputs.items():
        (out / DECK).with_suffix(ext).write_bytes(zlib.decompress(chunk))
    (out / "timing.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(stats)
