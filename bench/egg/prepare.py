"""Pin Equinor's Egg variant and translate its two-phase METRIC case to FIELD."""

import hashlib
import re
import tarfile
from pathlib import Path
from urllib.request import urlopen

REVISION = "30d01907f0f8fea4483a12f7a3a2b499a2ea2330"
URL = f"https://raw.githubusercontent.com/equinor/flownet-testdata/{REVISION}/egg/input_model/egg.tar.gz"
ARCHIVE_ID = "edbbcbb9aa22466a40b5f6dbd4554490b983b875c68bd67d2f1dd174b1a65413"
DATA = Path(".data/egg")
ARCHIVE = DATA / "egg.tar.gz"
DECK = DATA / "EGG_FIELD.DATA"
ORIGINAL = DATA / "EGG_MODEL_ECL.DATA"
FT = 1 / 0.3048
BBL = 1 / 0.158987294928
PSI = 1e5 / 6894.757293168
LB_PER_FT3 = 0.3048**3 / 0.45359237


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch():
    DATA.mkdir(exist_ok=True, parents=True)
    if not ARCHIVE.exists():
        with urlopen(URL, timeout=90) as source:
            raw = source.read(16_000_000)
        if hashlib.sha256(raw).hexdigest() != ARCHIVE_ID:
            raise ValueError("incorrect archive")
        ARCHIVE.write_bytes(raw)
    if digest(ARCHIVE) != ARCHIVE_ID:
        raise ValueError("incorrect cached archive")
    with tarfile.open(ARCHIVE) as archive:
        names = ["SCHEDULE_NEW.INC", "ACTIVE.INC", "mDARCY.INC", "README"]
        names += [
            "EGG_MODEL_ECL." + ext
            for ext in ("DATA", "SMSPEC", "UNSMRY", "PRT", "INIT")
        ]
        for name in names:
            with archive.extractfile("egg/" + name) as source:
                (DATA / name).write_bytes(source.read())


def table(text, key):
    return text.split("\n" + key + "\n", 1)[1].split("/", 1)[0].strip()


def controls(text, key, unit_columns):
    records = text.split("\n" + key + "\n", 1)[1].split("\n/", 1)[0].strip()
    result = [key]
    for line in records.splitlines():
        fields = line.strip().rstrip("/").split()
        for slot, scale in unit_columns.items():
            fields[slot] = str(float(fields[slot]) * scale)
        result.append(" " + " ".join(fields) + " /")
    return "\n".join([*result, "/"])


def oil_table(pv):
    # Sample the quadratic inverse formation-volume factor of constant-
    # compressibility dead oil. Darcy interpolates 1/B and 1/(B*mu).
    ref, b0, c, mu, visc = pv
    if visc != 0:
        raise ValueError("pressure dependent viscosity")
    for p in range(300, 501):
        x = c * (p - ref)
        yield f" {p * PSI} {b0 / (1 + x + x * x / 2)} {mu}"


def translate():
    text = "\n" + "\n".join(
        line.partition("--")[0].strip() for line in ORIGINAL.read_text().splitlines()
    )
    schedule = "\n" + (DATA / "SCHEDULE_NEW.INC").read_text()
    if len(re.findall(r"TSTEP\s+30\s*/", schedule)) != 120:
        raise ValueError("unexpected Egg schedule")
    density = " ".join(
        str(float(x) * LB_PER_FT3) for x in table(text, "DENSITY").split()
    )
    oil = "\n".join(oil_table(list(map(float, table(text, "PVCDO").split()))))
    ref, bw, cw, mu, cvis = map(float, table(text, "PVTW").split())
    datum, pressure, woc, pc = map(float, table(text, "EQUIL").split())
    rock, cr = map(float, table(text, "ROCK").split())
    tuning = text.split("\nTUNING\n", 1)[1].split("INCLUDE", 1)[0].strip()
    # Fixed metric dimensions and NTG=1 in the checksum-pinned deck. All
    # geological arrays and every well, completion and target come from it.
    return f"""RUNSPEC
TITLE
Egg waterflood, Equinor FlowNet variant converted to FIELD
DIMENS
 {table(text, "DIMENS")} /
FIELD
OIL
WATER
GAS
START
 {table(text, "START")} /
GRID
DX
 25200*{8 * FT} /
DY
 25200*{8 * FT} /
DZ
 25200*{4 * FT} /
TOPS
 3600*{4000 * FT} /
PORO
 {table(text, "PORO")} /
{(DATA / "ACTIVE.INC").read_text().strip()}
{(DATA / "mDARCY.INC").read_text().strip()}
PROPS
DENSITY
 {density} /
PVDO
{oil}
/
PVTW
 {ref * PSI} {bw} {cw / PSI} {mu} {cvis / PSI} /
ROCK
 {rock * PSI} {cr / PSI} /
SWOF
 {table(text, "SWOF")}
/
-- Inert gas storage. No gas initially or injected and no gas mobility.
PVDG
 1 1 1
 10000 1 1 /
SGOF
 0 0 0.8 0
 0.9 0 0 0 /
SOLUTION
EQUIL
 {datum * FT} {pressure * PSI} {woc * FT} {pc * PSI} 0 0 0 0 0 /
SCHEDULE
{controls(text, "WELSPECS", {})}
{controls(text, "COMPDAT", {7: FT})}
{controls(text, "WCONPROD", {4: PSI})}
TUNING
{tuning}
{controls(schedule, "WCONINJE", {4: BBL, 6: PSI})}
TSTEP
{schedule.split("TSTEP", 1)[1].strip()}
"""


if __name__ == "__main__":
    fetch()
    DECK.write_bytes(translate().encode("ascii"))
    print(DECK, digest(DECK))
