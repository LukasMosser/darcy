"""Fetch just the OPM decks under test, pinned to a single git revision."""
import hashlib
from pathlib import Path
from urllib.request import urlopen

REVISION = "9707edc3cc965f107bd00234b61dd8f4b180f586"
ROOT = Path(__file__).resolve().parents[1] / ".data"
FILES = {
    "spe3/SPE3CASE1.DATA": "409aa99aed849ca027422feaf5a4facb854f4167",
    "spe3/SPE3CASE2.DATA": "be85022e120cc425a34775f523c0f17ae76d8504",
    "spe1/SPE1CASE1.DATA": "8bd348e0e286633bcc7f49fc9ece74b92d9575c2",
    "spe1/SPE1CASE2.DATA": "4d5f051b57e1a297684e2796f98156f828bf8a55",
    "spe1/SPE1CASE2_ACTNUM.DATA": "91b342b3ad88765b3b7ffb83d36ff4f886ee4a33",
    "spe1/SPE1CASE2_FAMII.DATA": "624bc4f9541dbe94aa845336dce389172adf3a39",
    "spe1/SPE1CASE2_NOWELLS.DATA": "17ffd5621d20b787e6ea4b74b1ffc436695d7698",
    "spe1/SPE1CASE2_OILGAS.DATA": "9733b6d247741407fb0715c01b3604e695be23c1",
    "spe1/SPE1CASE2_SLGOF.DATA": "7e6040072c84dca53e889fdcf89ab7e3753c4457",
    "spe9/PERMVALUES.DATA": "54c88a056e19b159f3a24c10c25e754bcd9a0773",
    "spe9/SPE9.DATA": "cda84a5790a90c7cdd69b453cb32470f6a2f7c7b",
    "spe9/TOPSVALUES.DATA": "2364c3663582e176960f05959c9a4b4f29d49921",
    "spe10/SPE10-MOD01-01.DATA": "67949de825a7d1597356e839f755c0f0686827ba",
    "spe10/include/SPE10-MOD01-PERM.inc": "eb920a08bf765c3b66c6055f5ec7221e392acee2",
}


def blob_id(data):
    header = f"blob {len(data)}\0".encode()
    return hashlib.sha1(header + data).hexdigest()


def fetch():
    for path, expected in FILES.items():
        dst = ROOT / path
        if dst.exists() and blob_id(dst.read_bytes()) == expected:
            continue
        print(f"Fetching {path}", flush=True)
        with urlopen(f"https://raw.githubusercontent.com/OPM/opm-tests/{REVISION}/{path}",
                     timeout=60) as source:
            data = source.read()
        if blob_id(data) != expected:
            raise ValueError(f"Git blob mismatch for {path}")
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(data)


if __name__ == "__main__":
    fetch()
