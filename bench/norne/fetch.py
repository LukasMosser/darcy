"""Download the 58 SHA-256-pinned inputs for the Norne ATW 2013 benchmark.

Norne data © 2015 Statoil, licensed under ODbL 1.0 and DbCL 1.0.
Run with python3 bench/norne/fetch.py. Verified cached files need no network.
"""

import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

REV = "9707edc3cc965f107bd00234b61dd8f4b180f586"
DECK = "NORNE_ATW2013.DATA"
URL = f"https://raw.githubusercontent.com/OPM/opm-tests/{REV}/norne/"
MANIFEST = "8c755885fe0b7eb50a370abed996f7c747843757ee179911defa6729782493d5"


def inputs():
    hashes = json.loads(Path(__file__).with_name("inputs.json").read_text())
    payload = json.dumps(hashes, sort_keys=True).encode()
    if len(hashes) != 58 or hashlib.sha256(payload).hexdigest() != MANIFEST:
        raise ValueError("Invalid Norne input manifest")
    return hashes


def fetch(root):
    """Keep matching files and download only missing or invalid ones."""
    hashes = inputs()

    def get(name):
        path = root / name
        expected = hashes[name]
        if path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == expected:
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        for attempt in range(4):
            try:
                with urlopen(URL + name, timeout=30) as response:
                    data = response.read()
                if hashlib.sha256(data).hexdigest() != expected:
                    raise ValueError(f"Invalid SHA-256 for {name}")
                path.write_bytes(data)
                return
            except OSError as error:
                if attempt == 3:
                    raise RuntimeError(f"Download failed for {name}: {error}") from error
                time.sleep(2**attempt)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(get, hashes))
    return hashes


if __name__ == "__main__":
    dest = Path(__file__).resolve().parents[2] / ".data/norne"
    verified = fetch(dest)
    print(f"Verified {len(verified)} files in {dest}")
