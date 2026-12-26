"""Run all 247 original Norne reports on one CPU. Only output requests change."""

import hashlib
import json
import re
import runpy
import subprocess
import tempfile
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-full-flow")
DECK = "NORNE_ATW2013.DATA"
SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"
OUT = Path(".data/norne-full-flow")


def payload():
    fetch = runpy.run_path("bench/norne/fetch.py")
    data = {}
    for name, expected in fetch["inputs"]().items():
        content = (Path(".data/norne") / name).read_bytes()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(name)
        data[name] = content
    # Request the same restart arrays throughout, regardless of the
    # varying output preferences in the historical schedule.
    for old, new in runpy.run_path("bench/norne/flow.py")["REPORTS"].items():
        if data[DECK].count(old.encode()) != 1:
            raise ValueError(old)
        data[DECK] = data[DECK].replace(old.encode(), new.encode())
    data[SCHEDULE], n = re.subn(
        rb"(?m)^(?:RPTSCHED|RPTRST)\s+[^/]+/", b"", data[SCHEDULE]
    )
    if n != 80 or len(re.findall(rb"(?m)^DATES\b", data[SCHEDULE])) != 247:
        raise ValueError("unexpected schedule")
    for name in (
        "bench/flow/Dockerfile",
        "bench/norne/history_flow.py",
        "bench/norne/refined_flow.py",
    ):
        data[name] = Path(name).read_bytes()
    return {name: zlib.compress(content, 1) for name, content in data.items()}


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=4200,
    retries=0,
    max_containers=1,
    single_use_containers=True,
)
def reference(files, options):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, chunk in files.items():
            dst = root / name
            dst.parent.mkdir(exist_ok=True, parents=True)
            dst.write_bytes(zlib.decompress(chunk))
        trial = runpy.run_path(str(root / "bench/norne/history_flow.py"))
        last = runpy.run_path(str(root / "bench/norne/refined_flow.py"))[
            "final_restart"
        ]
        stats, log = trial["trial"](root, options)
        stats["command"] = [*trial["FLOW"], *options]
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
            for ext in (".SMSPEC", ".UNSMRY", ".EGRID")
        }
        outputs[".UNRST"] = zlib.compress(last(base.with_suffix(".UNRST")), 1)
        outputs[".log"] = zlib.compress(log.encode(), 1)
        return stats, outputs


def prepare(
    control_check: bool = False, shut_check: bool = False, event_check: bool = False
):
    files = payload()
    out = OUT
    options = []
    if event_check:
        if shut_check or control_check:
            raise ValueError("Select one refinement study at a time")
        shut_check = True
        options = [
            "--solver-max-time-step-in-days=3",
            "--tolerance-cnv=0.0001",
            "--tolerance-cnv-relaxed=0.0001",
            "--tolerance-mb-relaxed=1e-7",
        ]
    if shut_check:
        if control_check:
            raise ValueError("Select one refinement study at a time")
        # All short (up to eight days) report intervals in which a previously
        # flowing injector first stops with open completions. Zero-based
        # DATES indices and lengths are pinned by the input manifest.
        raw = zlib.decompress(files[SCHEDULE])
        dates = list(re.finditer(rb"(?m)^DATES[ \t]*\n", raw))
        windows = {
            27: 4,
            31: 7,
            66: 8,
            73: 1,
            106: 1,
            113: 2,
            122: 3,
            140: 6,
            158: 2,
            175: 7,
            208: 1,
            214: 3,
            216: 1,
            228: 5,
            231: 6,
            241: 5,
            243: 8,
            245: 6,
        }
        for index, days in reversed(windows.items()):
            pos = dates[index].start()
            raw = raw[:pos] + f"TSTEP\n {4 * days - 1}*0.25 /\n\n".encode() + raw[pos:]
        if re.sub(rb"(?m)^TSTEP\n \d+\*0\.25 /\n\n", b"", raw) != zlib.decompress(
            files[SCHEDULE]
        ):
            raise ValueError("shut-in check modified the original schedule")
        files[SCHEDULE] = zlib.compress(raw)
        out = OUT.with_name(OUT.name + "-shut")
    if control_check:
        # Isolate the two control oscillations in the unmodified run.
        # Force daily reporting only inside each affected date range.
        raw = zlib.decompress(files[SCHEDULE])
        dates = list(re.finditer(rb"(?m)^DATES[ \t]*\n", raw))
        for index, days in [(207, 31), (194, 11)]:
            pos = dates[index].start()
            raw = raw[:pos] + f"TSTEP\n {days - 1}*1 /\n\n".encode() + raw[pos:]
        if re.sub(rb"(?m)^TSTEP\n (?:10|30)\*1 /\n\n", b"", raw) != zlib.decompress(
            files[SCHEDULE]
        ):
            raise ValueError("control check modified the original schedule")
        files[SCHEDULE] = zlib.compress(raw)
        out = OUT.with_name(OUT.name + "-controls")
    if event_check:
        out = OUT.with_name(OUT.name + "-events")
    return files, options, out


@app.local_entrypoint()
def main(
    control_check: bool = False, shut_check: bool = False, event_check: bool = False
):
    files, options, out = prepare(control_check, shut_check, event_check)
    stats, outputs = reference.remote(files, options)
    stats["input_sha256"] = {
        k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
        for k in (DECK, SCHEDULE)
    }
    out.mkdir(parents=True, exist_ok=True)
    for ext, chunk in outputs.items():
        (out / DECK).with_suffix(ext).write_bytes(zlib.decompress(chunk))
    (out / "timing.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(stats)
