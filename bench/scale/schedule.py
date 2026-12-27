"""Construct the identical validation input for either solver from the archived CPU steps."""

import hashlib
import json
from decimal import Decimal
from pathlib import Path


def prepare(case, refine):
    deck = Path(".data/scale", case + ".DATA").read_bytes()
    base = Path("results/scale/cpu", case)
    meta = json.loads(base.with_suffix(".json").read_text())
    if hashlib.sha256(deck).hexdigest() != meta["deck_sha256"]:
        raise ValueError("wrong sector deck")
    ends = [Decimal(x) for x in base.with_suffix(".steps").read_text().split()]
    if len(ends) != meta["with_output"]["darcy"]["accepted_steps"] or not set(
        range(1, 9)
    ).issubset(ends):
        raise ValueError("missing accepted endpoints")
    original = b"TSTEP\n 8*1 /"
    if deck.count(original) != 1:
        raise ValueError("unexpected TSTEP")
    sizes = [b - a for a, b in zip([0, *ends[:-1]], ends, strict=True)]
    if min(sizes) <= 0 or ends[-1] != 8:
        raise ValueError("wrong schedule")
    div = 2 if refine else 1
    sizes = [s / div for s in sizes for _ in range(div)]
    patch = ("TSTEP\n " + " ".join(str(s) for s in sizes) + " /").encode()
    return deck.replace(original, patch), meta["deck_sha256"], [float(s) for s in sizes]
