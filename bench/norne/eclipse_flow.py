"""OPM Flow continuation from the Norne days 8 or 502 in unformatted UNRST."""

import hashlib
import json
import re
import runpy
import subprocess
import tempfile
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-eclipse-restart")
OUT = Path(".data/eclipse")
DECK = "NORNE_ATW2013.DATA"
SCHEDULE = "INCLUDE/BC0407_HIST01122006.SCH"


def payload(day, switch=False):
    n, date = {8: (1, b"1 'DEC' 1997"), 502: (40, b"26 'MAR' 1999")}[day]
    files = runpy.run_path("bench/norne/full_flow.py")["payload"]()
    deck = zlib.decompress(files[DECK])
    equil = b"INCLUDE\n'./INCLUDE/PETRO/E3.prop' /"
    if deck.count(equil) != 1:
        raise ValueError("unexpected EQUIL include")
    files[DECK] = zlib.compress(
        deck.replace(equil, f"RESTART\n 'SAVED' {n} /".encode())
    )
    raw = zlib.decompress(files[SCHEDULE])
    dates = list(re.finditer(rb"(?m)^DATES\s*\n[^\n]+/\s*\n/", raw))
    if len(dates) != 247 or date not in dates[n].group():
        raise ValueError("unexpected continuation date")
    stop = dates[n]
    prefix = raw[: stop.start()]
    if switch:
        if day != 502:
            raise ValueError("--switch requires --day 502")
        prefix += b"TSTEP\n 2*1 /\n\n"
    files[SCHEDULE] = zlib.compress(prefix + stop.group() + b"\nEND\n")
    return files


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=300,
    retries=0,
    max_containers=1,
    single_use_containers=True,
)
def reference(files, switch, strict):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, chunk in files.items():
            path = root / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(zlib.decompress(chunk))
        trial = runpy.run_path(str(root / "bench/norne/history_flow.py"))
        opts = ["--sched-restart=true", "--solver-max-time-step-in-days=1"]
        if strict:
            opts += [
                "--tolerance-cnv=0.0001",
                "--tolerance-cnv-relaxed=0.0001",
                "--tolerance-mb-relaxed=1e-7",
            ]
        stats, log = trial["trial"](root, opts)
        stats["cpu"] = {
            k.strip(): v.strip()
            for line in Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
            if ":" in line
            for k, v in [line.split(":", 1)]
            if k.strip() in ("vendor_id", "cpu family", "model")
        }
        stats["command"] = trial["FLOW"] + opts
        stats["package"] = subprocess.check_output(
            ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"], text=True
        ).strip()
        base = root / DECK
        extensions = [".SMSPEC", ".UNSMRY"]
        if switch:
            extensions.append(".UNRST")
        outputs = {
            ext: zlib.compress(base.with_suffix(ext).read_bytes(), 1)
            for ext in extensions
        }
        outputs[".log"] = zlib.compress(log.encode(), 1)
        return stats, outputs


@app.local_entrypoint()
def main(day: int = 8, switch: bool = False, strict: bool = False):
    if strict and not switch:
        raise ValueError("--strict requires --switch")
    files = payload(day, switch)
    root = OUT
    sources = [("control", Path(f".data/norne-{day}-flow") / "NORNE_ATW2013.UNRST")]
    if switch:
        root = Path(".data/strict-switch" if strict else ".data/examine-switch")
    else:
        sources.append(("candidate", OUT / f"CLEAN{day}.UNRST"))
    for label, src in sources:
        files["SAVED.UNRST"] = zlib.compress(src.read_bytes(), 1)
        stats, outputs = reference.remote(files, switch, strict)
        stats["input_sha256"] = {
            k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
            for k in (DECK, SCHEDULE, "SAVED.UNRST")
        }
        out = root / f"{label}-{day}"
        out.mkdir(parents=True, exist_ok=True)
        for ext, chunk in outputs.items():
            (out / DECK).with_suffix(ext).write_bytes(zlib.decompress(chunk))
        (out / "timing.json").write_text(json.dumps(stats, indent=2) + "\n")
        print(stats)
