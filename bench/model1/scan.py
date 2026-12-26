"""Audit selected input records at fixed Git revisions without fetching the grids.

The selected files put each keyword on a separate line. Counts below are
keyword occurrences, independent of the number of records per keyword.
This is a source inventory, not a deck parser or simulation.
"""

import hashlib
from urllib.request import urlopen

TESTS = "OPM/opm-tests/9707edc3cc965f107bd00234b61dd8f4b180f586"
SPE11 = "OPM/pyopmspe11/47f2b44fd6b8bebe7ac8392a1e92ae3b4f885bf7"
# repository/revision, path, Git blob, evidence to locate
FILES = [
    (
        TESTS,
        "norne/NORNE_ATW2013.DATA",
        "068ab596d969301307cd4ecbdb7777e972375535",
        "DIMENS METRIC DISGAS VAPOIL PINCH MINPV ENDSCALE EHYSTR TRACER THPRES DRSDT",
    ),
    (
        TESTS,
        "norne/INCLUDE/PETRO/E3.prop",
        "bec3c5fc0955354e2e95fa69bcc74464d4c55904",
        "EQUIL RSVD",
    ),
    (
        TESTS,
        "norne/INCLUDE/BC0407_HIST01122006.SCH",
        "28b3143b06ffe5aafe42c17c31def62a51eff93e",
        "WELSPECS COMPDAT WCONHIST WCONINJE WELOPEN GRUPTREE GCONINJE WTRACER VAPPARS DATES",
    ),
    (
        TESTS,
        "spe02/SPE02-RADIAL-01.DATA",
        "2e1305a9e0095de4cf0846adf7ae0eab039d2470",
        "DIMENS RADIAL INRAD DRV DTHETAV DZV EQUIL COMPDAT TUNING WELTARG TSTEP",
    ),
    (
        TESTS,
        "spe5/SPE5.BASE",
        "25a55027ed23438903ad66b066d655e56a577515",
        "DIMENS SOLVENT MISCIBLE SSFN PMISC TLMIXPAR PVDS",
    ),
    (
        TESTS,
        "spe5/SPE5CASE1.DATA",
        "9e137d39d363a04ea0d14f576b917148c8b01edd",
        "WSOLVENT WELOPEN TSTEP",
    ),
    (
        SPE11,
        "tests/decks/spe11b/r1_Cart_10m/R1_CART_10M.DATA",
        "fab58e04225a0950281c7f66dc180e4371934a5d",
        "DIMENS METRIC CO2STORE DISGASW VAPWAT DIFFUSE THERMAL BCPROP SOURCE TSTEP",
    ),
]


def scan(path, raw, digest, keys):
    blob = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
    if blob != digest:
        raise ValueError(f"{path} Git blob {blob} differs from {digest}")
    rows = [line.partition("--")[0].strip() for line in raw.decode().splitlines()]
    print(path)
    for key in keys.split():
        ids = [i + 1 for i, line in enumerate(rows) if line == key]
        if not ids:
            raise ValueError(f"Missing {key} in {path}")
        print(f"  {key:<10} {len(ids):>3}  first line {ids[0]}")
        if key == "DIMENS":
            print("    grid", " × ".join(rows[ids[0]].split()[:3]))
        elif key == "DATES":
            print("    first and last", rows[ids[0]].strip(" /"), "to", rows[ids[-1]].strip(" /"))
        elif key == "TSTEP":
            count = 0
            days = 0.0
            for start in ids:
                record = " ".join(rows[start:]).split("/", 1)[0]
                for word in record.split():
                    repeat, _, length = word.rpartition("*")
                    n = int(repeat or 1)
                    count += n
                    days += n * float(length)
            print(f"    {count} intervals over {days:g} days")


def main():
    for repo, path, digest, keys in FILES:
        with urlopen(f"https://raw.githubusercontent.com/{repo}/{path}", timeout=30) as stream:
            scan(path, stream.read(), digest, keys)


if __name__ == "__main__":
    main()
