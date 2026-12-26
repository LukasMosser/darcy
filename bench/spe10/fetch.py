"""Fetch the 1,122,000-cell SPE10 model 2 inputs. Run from repository root."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import time
from urllib.request import urlopen

REVISION = "9707edc3cc965f107bd00234b61dd8f4b180f586"
ROOT = Path(".data/spe10")
DECK = ROOT / "SPE10-MOD02-01.DATA"
FILES = {
    "SPE10-MOD02-01.DATA": "186367757a489d8fd7184978e6dcda15589f6683",
    "include/SPE10-MOD02-PERM.inc": "1d2c12d3e81df442fce2ce0b64b2daaa4d75634b",
    "include/SPE10-MOD02-PORO.inc": "8de1912c2d8b367b072efae596148e13bbab3aca",
    "include/SPE10-MOD02-TOPS.inc": "1b5e28c52f6ad8f6d09a9586bcfb9a4da9799316",
}


def matches(path, digest):
    if not path.is_file():
        return False
    h = hashlib.sha1(f"blob {path.stat().st_size}\0".encode())
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest() == digest


def fetch_one(item):
    name, expected = item
    dest = ROOT / name
    if matches(dest, expected):
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".partial")
    for attempt in range(3):
        try:
            url = f"https://raw.githubusercontent.com/OPM/opm-tests/{REVISION}/spe10/{name}"
            with urlopen(url, timeout=120) as src, tmp.open("wb") as dst:
                for block in iter(lambda: src.read(1 << 20), b""):
                    dst.write(block)
            if not matches(tmp, expected):
                raise ValueError(f"Incorrect Git blob for {name}")
            tmp.replace(dest)
            return
        except (OSError, ValueError):
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def fetch():
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch_one, FILES.items()))
    return DECK


if __name__ == "__main__":
    print(fetch())
