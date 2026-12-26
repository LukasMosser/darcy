"""Regenerate Flow's Norne reference through day 252, 341 (--sea) or 360 (--reopen)."""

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
SEA_DAYS = DAYS + (268, 297, 298, 299, 316, 326, 329, 341)
REOPEN_DAYS = SEA_DAYS + (345, 360)
OUT = Path(".data/norne-252-flow")
RESULTS = Path("results/norne/events")


def inputs(sea=False, reopen=False):
    days = REOPEN_DAYS if reopen else SEA_DAYS if sea else DAYS
    date, requests = {
        252: (b"16 'JUL' 1998 /", 5),
        341: (b"13 'OCT' 1998 /", 7),
        360: (b"1 'NOV' 1998 /", 8),
    }[days[-1]]
    files = runpy.run_path("bench/norne/history_flow.py")["inputs"]()
    schedule = runpy.run_path("bench/norne/flow.py")["SCHEDULE"]
    data = (Path(".data/norne") / schedule).read_bytes()
    expected = runpy.run_path("bench/norne/fetch.py")["inputs"]()[schedule]
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Unexpected Norne schedule")
    dates = list(re.finditer(rb"(?m)^DATES[ \t]*\n([^\n]+)\n/", data))
    end = dates[len(days) - 1]
    if end[1].strip() != date:
        raise ValueError("Unexpected final date")
    data = data[: end.end()] + b"\nEND\n"
    data, count = re.subn(rb"(?m)^RPTSCHED\s+[^/]+/", b"", data)
    if count != requests:
        raise ValueError("Unexpected RPTSCHED records")
    files[schedule] = zlib.compress(data, 1)
    return files


@app.function(
    image=modal.Image.from_dockerfile("bench/flow/Dockerfile"),
    cpu=(1, 1),
    memory=(4096, 4096),
    timeout=465,
    max_containers=1,
    retries=0,
    single_use_containers=True,
)
def reference(files, sea=False, strict=False):
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, chunk in files.items():
            p = folder / name
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(zlib.decompress(chunk))
        source = runpy.run_path(str(folder / "bench/norne/history_flow.py"))
        options = (
            [
                "--tolerance-cnv=0.0001",
                "--tolerance-cnv-relaxed=0.0001",
                "--tolerance-mb-relaxed=1e-7",
            ]
            if strict
            else []
        )
        trial, log = source["trial"](folder, options)
        trial["package"] = subprocess.check_output(
            ["dpkg-query", "-W", "-f=${Version}", "libopm-simulators-bin"], text=True
        ).strip()
        trial["command"] = [*source["FLOW"], *options]
        output = {
            ext: zlib.compress((folder / DECK).with_suffix(ext).read_bytes(), 1)
            for ext in (".UNRST", ".SMSPEC", ".UNSMRY", ".EGRID", ".PRT")
        }
        output[".log"] = zlib.compress(log.encode(), 1)
        if sea and not strict:
            trial["cpu"] = {
                k.strip(): v.strip()
                for line in Path("/proc/cpuinfo")
                .read_text()
                .split("\n\n")[0]
                .splitlines()
                if ":" in line
                for k, v in [line.split(":", 1)]
                if k.strip() in ("vendor_id", "cpu family", "model")
            }
            trial["timed_options"] = source["SILENT"]
            trial["trials"] = [
                source["trial"](folder, source["SILENT"])[0] for _ in range(3)
            ]
        return trial, output


@app.local_entrypoint()
def main(
    cached: bool = False, sea: bool = False, strict: bool = False, reopen: bool = False
):
    sea = sea or strict or reopen
    days = REOPEN_DAYS if reopen else SEA_DAYS if sea else DAYS
    suffix = "-strict" if strict else ""
    folder = OUT.with_name(f"norne-{days[-1]}-flow{suffix}")
    if not cached:
        files = inputs(sea, reopen)
        for name in ("bench/norne/history_flow.py", "bench/flow/Dockerfile"):
            files[name] = zlib.compress(Path(name).read_bytes(), 1)
        stats, blobs = reference.remote(files, sea, strict)
        if reopen:
            stats["input_sha256"] = {
                k: hashlib.sha256(zlib.decompress(files[k])).hexdigest()
                for k in (DECK, runpy.run_path("bench/norne/flow.py")["SCHEDULE"])
            }
        helpers = runpy.run_path("bench/norne/extended_flow.py")
        helpers["save"]("reference", stats, blobs, folder=folder, days=days)
    report(folder, days, sea, strict)


def report(folder=OUT, days=DAYS, sea=False, strict=False):
    import json
    import sys

    sys.path.insert(0, str(Path.cwd()))
    from bench.flow.run import arrays
    from bench.norne import fetch

    base = folder / DECK
    helpers = runpy.run_path("bench/norne/extended_flow.py")
    source = runpy.run_path("bench/norne/history_flow.py")
    digest = source["digest"]
    meta = json.loads((folder / "reference.json").read_text())
    names = ("B-2H", "D-1H", "D-2H", "B-4H", "D-4H", "C-4H", "C-1H")
    required = set(source["FIELD_VECTORS"]) | {"FGIR", "WGIR_C-4H"}
    if sea:
        names += ("E-3H",)
        required.update(
            {
                "FWIR",
                "WWIR_C-1H",
                "WGIR_C-1H",
                "FTIRSEA",
                "FTITSEA",
                "FTPRSEA",
                "FTPTSEA",
                "FTPCSEA",
                "WTIRSEA_C-1H",
            }
        )
    required.update(
        f"{key}_{name}" for name in names for key in ("WBHP", "WOPR", "WWPR", "WGPR")
    )
    steps, rows, units = helpers["histories"](base, arrays, required, days=days)
    if len(steps) != meta["steps"]:
        raise ValueError("Wrong substep count")
    previous = json.loads(Path("results/norne/extended/flow.json").read_text())
    grid_hash = digest(base.with_suffix(".EGRID"))
    if grid_hash != previous["binary_sha256"]["EGRID"]:
        raise ValueError("Grid differs from the 143-day reference")
    connections = {}
    hashes = {}
    for seq, day in enumerate(days, 1):
        path = folder / f"day-{day}" / base.with_suffix(".UNRST").name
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
        if days == REOPEN_DAYS and day == 345:
            from bench.norne.reopen_connections import shutdown_c1h

            crossflow = shutdown_c1h(rst, rows[seq - 1])
    output = {
        "manifest_sha256": fetch.MANIFEST,
        "deck": previous["deck"],
        "scope": "First 27 dates through 13 October 1998. Removed seven RPTSCHED output requests. The three timed trials omit file output."
        if sea
        else "First 19 dates, through 16 July 1998. Same solution output requests as the 143-day study. Removed five RPTSCHED output requests to save each restart.",
        "with_output": meta,
        "units": units,
        "substeps": steps,
        "reports": rows,
        "grid_sha256": grid_hash,
        "restart_sha256_by_day": hashes,
        "open_connections": connections,
    }
    results = Path("results/norne/sea") if sea else RESULTS
    if days == REOPEN_DAYS:
        results = Path("results/norne/reopen")
        output["shutdown_c1h"] = crossflow
        output["scope"] = (
            "First 29 dates through 1 November 1998. Removed eight RPTSCHED output requests. The three timed trials omit file output."
        )
    if strict:
        results = results / "strict"
        output["scope"] = (
            f"Flow convergence sensitivity only. Same {len(days)} dates and inputs, tighter local and relaxed material balance criteria. No timed repeats."
        )
    results.mkdir(parents=True, exist_ok=True)
    (results / "flow.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )
    times = " ".join(f"{r['TIME']:.17g}" for r in steps)
    (results / "steps.txt").write_text(times + "\n")
    print(meta, times)
