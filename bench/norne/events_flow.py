"""Regenerate OPM Flow's Norne reference through the last pre-tracer date."""

import hashlib
import re
import runpy
import zlib
from pathlib import Path

import modal

app = modal.App("darcy-norne-252-flow")
DECK = "NORNE_ATW2013.DATA"
DAYS = (
    8,
    25,
    41,
    56,
    87,
    115,
    143,
    144,
    146,
    168,
    176,
    201,
    202,
    207,
    220,
    229,
    230,
    237,
    252,
)
OUT = Path(".data/norne-252-flow")
RESULTS = Path("results/norne/events")


def inputs():
    files = runpy.run_path("bench/norne/history_flow.py")["inputs"]()
    schedule = runpy.run_path("bench/norne/flow.py")["SCHEDULE"]
    data = (Path(".data/norne") / schedule).read_bytes()
    expected = runpy.run_path("bench/norne/fetch.py")["inputs"]()[schedule]
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Unexpected Norne schedule")
    dates = list(re.finditer(rb"(?m)^DATES[ \t]*\n([^\n]+)\n/", data))
    end = dates[len(DAYS) - 1]
    if end[1].strip() != b"16 'JUL' 1998 /":
        raise ValueError("Expected report 19 on 16 July 1998")
    data = data[: end.end()] + b"\nEND\n"
    data, count = re.subn(rb"(?m)^RPTSCHED\s+[^/]+/", b"", data)
    if count != 5:
        raise ValueError("Unexpected RPTSCHED records")
    files[schedule] = zlib.compress(data, 1)
    return files


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=210,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def reference(files):
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, chunk in files.items():
            p = folder / name
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(zlib.decompress(chunk))
        source = runpy.run_path(str(folder / "bench/norne/history_flow.py"))
        trial, log = source["trial"](folder, [])
        trial["package"] = subprocess.check_output(
            ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"], text=True
        ).strip()
        trial["command"] = source["FLOW"]
        output = {
            ext: zlib.compress((folder / DECK).with_suffix(ext).read_bytes(), 1)
            for ext in (".UNRST", ".SMSPEC", ".UNSMRY", ".EGRID", ".PRT")
        }
        output[".log"] = zlib.compress(log.encode(), 1)
        return trial, output


@app.local_entrypoint()
def main(cached: bool = False):
    if not cached:
        files = inputs()
        for name in ("bench/norne/history_flow.py", "bench/flow/Dockerfile"):
            files[name] = zlib.compress(Path(name).read_bytes(), 1)
        stats, blobs = reference.remote(files)
        helpers = runpy.run_path("bench/norne/extended_flow.py")
        helpers["save"]("reference", stats, blobs, folder=OUT, days=DAYS)
    report()


def report():
    import json
    import sys

    sys.path.insert(0, str(Path.cwd()))
    from bench.flow.run import arrays
    from bench.norne import fetch

    base = OUT / DECK
    helpers = runpy.run_path("bench/norne/extended_flow.py")
    source = runpy.run_path("bench/norne/history_flow.py")
    digest = source["digest"]
    meta = json.loads((OUT / "reference.json").read_text())
    names = ("B-2H", "D-1H", "D-2H", "B-4H", "D-4H", "C-4H", "C-1H")
    required = set(source["FIELD_VECTORS"]) | {"FGIR", "WGIR_C-4H"}
    required.update(
        f"{key}_{name}" for name in names for key in ("WBHP", "WOPR", "WWPR", "WGPR")
    )
    steps, rows, units = helpers["histories"](base, arrays, required, days=DAYS)
    if len(steps) != meta["steps"]:
        raise ValueError("Wrong substep count")
    previous = json.loads(Path("results/norne/extended/flow.json").read_text())
    grid_hash = digest(base.with_suffix(".EGRID"))
    if grid_hash != previous["binary_sha256"]["EGRID"]:
        raise ValueError("Grid differs from the 143-day reference")
    connections = {}
    hashes = {}
    for seq, day in enumerate(DAYS, 1):
        path = OUT / f"day-{day}" / base.with_suffix(".UNRST").name
        rst = dict(arrays(path))
        header = rst["INTEHEAD"]
        if (rst["SEQNUM"], rst["DOUBHEAD"][0], header[11]) != ((seq,), day, 44431):
            raise ValueError(f"Incorrect restart at day {day}")
        hashes[day] = digest(path)
        wells = {}
        for w in range(header[16]):
            name = rst["ZWEL"][w * header[27]]
            count = rst["IWEL"][w * header[24] + 4]
            active = []
            for j in range(count):
                index = w * header[17] + j
                offset = index * header[32]
                if rst["ICON"][offset + 5] > 0:
                    active.append(list(rst["ICON"][offset + 1 : offset + 4]))
            wells[name] = active
        connections[day] = wells
    output = {
        "manifest_sha256": fetch.MANIFEST,
        "deck": previous["deck"],
        "scope": "First 19 dates, through 16 July 1998. Same solution output requests as the 143-day study. Removed five RPTSCHED output requests to save each restart.",
        "with_output": meta,
        "units": units,
        "substeps": steps,
        "reports": rows,
        "grid_sha256": grid_hash,
        "restart_sha256_by_day": hashes,
        "open_connections": connections,
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "flow.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )
    times = " ".join(f"{r['TIME']:g}" for r in steps)
    (RESULTS / "steps.txt").write_text(times + "\n")
    print(meta, times)
