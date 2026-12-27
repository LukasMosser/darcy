"""Build two derived FIELD sectors locally. No extracted rock data in git."""

import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench import fetch as spe1
from bench.spe10 import fetch as spe10

OUT = ROOT / ".data/scale"
LAYERS = {"TARBERT": 1, "NESS": 56}
NX, NY, NZ = 60, 220, 5
N = NX * NY * NZ
BLOCK = NX * NY * 85
DAYS = list(range(1, 9))


def sections():
    target = {key: {} for key in LAYERS}
    for component in ("PORO", "PERM"):
        name = f"include/SPE10-MOD02-{component}.inc"
        path = ROOT / ".data/spe10" / name
        if not spe10.matches(path, spe10.FILES[name]):
            raise ValueError(
                f"missing or modified {path}, run python3 bench/spe10/fetch.py"
            )
        key = None
        with path.open() as source:
            for line in source:
                text = line.partition("--")[0].strip()
                if not text:
                    continue
                if key is None:
                    if text in ("NOECHO", "ECHO"):
                        continue
                    if text not in ("PERMX", "PERMY", "PERMZ", "PORO"):
                        raise ValueError(f"unexpected record {text}")
                    key, offset = text, 0
                    for data in target.values():
                        data[key] = []
                    continue
                values, end, _ = text.partition("/")
                values = values.split()
                for case, first in LAYERS.items():
                    begin = (first - 1) * NX * NY - offset
                    if begin < len(values) and begin + N > 0:
                        target[case][key].extend(values[max(begin, 0) : begin + N])
                offset += len(values)
                if end:
                    if offset != BLOCK:
                        raise ValueError(
                            f"expected {BLOCK} values for {key}, got {offset}"
                        )
                    key = None
        if key is not None:
            raise ValueError(f"unterminated {key}")
    for case, arrays in target.items():
        if not all(len(v) == N for v in arrays.values()) or len(arrays) != 4:
            raise ValueError(f"incomplete sector {case}")
    return target


WELLS = {
    "TARBERT": [(4, 12), (54, 14), (2, 208), (59, 210), (31, 118)],
    "NESS": [(10, 12), (56, 22), (2, 207), (54, 204), (33, 105)],
}


def fluid():
    name = "spe1/SPE1CASE2.DATA"
    path = ROOT / ".data" / name
    if not path.is_file() or spe1.blob_id(path.read_bytes()) != spe1.FILES[name]:
        raise ValueError("run python3 bench/fetch.py to fetch the pinned SPE1 inputs")
    # Keep the original PVT and relative permeability tables, with no model-specific comments.
    text = path.read_text().split("\nPROPS\n", 1)[1].split("\nSOLUTION\n", 1)[0]
    return "\n".join(
        t for line in text.splitlines() if (t := line.partition("--")[0].strip())
    )


def render(case, arrays):
    lines = [
        "-- Derived black-oil sector. SPE10 rock and SPE1CASE2 fluid tables.",
        "-- OPM opm-tests. Copyright 2015 Statoil and 2022 Equinor.",
        "-- https://opendatacommons.org/licenses/odbl/1-0/",
        "-- https://opendatacommons.org/licenses/dbcl/1-0/",
        "RUNSPEC",
        "TITLE",
        f"Darcy derived {case} live oil sector",
        "DIMENS",
        f" {NX} {NY} {NZ} /",
        "EQLDIMS",
        "/",
        "TABDIMS",
        "/",
        "OIL",
        "GAS",
        "WATER",
        "DISGAS",
        "FIELD",
        "START",
        " 1 JAN 2015 /",
        "WELLDIMS",
        " 5 5 1 5 /",
        "UNIFOUT",
        "GRID",
        "NOECHO",
        "DX",
        f" {N}*20 /",
        "DY",
        f" {N}*10 /",
        "DZ",
        f" {N}*2 /",
        "TOPS",
        f" {NX * NY}*8395 /",
    ]
    for name, values in arrays.items():
        lines.append(name)
        lines.extend(" ".join(values[i : i + 8]) for i in range(0, N, 8))
        lines.append("/")
    lines.extend(
        [
            "ECHO",
            "PROPS",
            fluid(),
            "SOLUTION",
            "EQUIL",
            " 8400 4050 8450 0 8300 0 1 0 0 /",
            "RSVD",
            " 8300 1.270",
            " 8450 1.270 /",
            "SUMMARY",
            "FPR",
            "FOPR",
            "FGPR",
            "FWPR",
            "FGIR",
            "FWIR",
            "FOPT",
            "FGPT",
            "FWPT",
            "FGIT",
            "FWIT",
            "WBHP",
            "/",
        ]
    )
    names = ["P1", "P2", "P3", "P4", "G1"]
    wells = dict(zip(names, WELLS[case], strict=True))
    probes = []
    for i, j in wells.values():
        for k in range(1, NZ + 1):
            if float(arrays["PORO"][i - 1 + NX * (j - 1 + NY * (k - 1))]) <= 0:
                raise ValueError("inactive completion")
        probes.append(f" {i} {j} 3 /")
    for key in ("BPR", "BGSAT", "BRS"):
        lines.extend([key, *probes, "/"])
    lines.extend(["SCHEDULE", "WELSPECS"])
    for name, (i, j) in wells.items():
        phase = "GAS" if name == "G1" else "OIL"
        lines.append(f" '{name}' 'R1' {i} {j} 8400 {phase} /")
    lines.extend(["/", "COMPDAT"])
    for name, (i, j) in wells.items():
        lines.append(f" '{name}' {i} {j} 1 5 OPEN 2* 0.5 /")
    lines.extend(
        [
            "/",
            "WCONPROD",
            " 'P*' OPEN BHP 5* 4025 /",
            "/",
            "WCONINJE",
            " 'G1' GAS OPEN RATE 100 1* 6000 /",
            "/",
            "TSTEP",
            f" {len(DAYS)}*1 /",
            "END",
        ]
    )
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for case, data in sections().items():
        content = render(case, data).encode("ascii")
        path = OUT / (case + ".DATA")
        path.write_bytes(content)
        print(path, hashlib.sha256(content).hexdigest())
