"""Exercise binary restart selection and global IDs on a small synthetic grid."""

import math
import struct
import tempfile
import unittest
from pathlib import Path

from bench.norne.history_compare import compare


def record(data):
    size = struct.pack(">I", len(data))
    return size + data + size


def field(name, *values):
    kind, fmt = (b"INTE", "i") if isinstance(values[0], int) else (b"DOUB", "d")
    header = struct.pack(">8si4s", name.ljust(8).encode(), len(values), kind)
    return record(header) + record(struct.pack(f">{len(values)}{fmt}", *values))


class HistoryCompare(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.csv = Path(tmp.name, "cells.csv")
        self.rst = Path(tmp.name, "case.UNRST")
        self.rst.with_suffix(".EGRID").write_bytes(field("ACTNUM", 1, 0, 1))
        self.rst.write_bytes(
            field("SEQNUM", 1)
            + field("DOUBHEAD", 8.0)
            + field("PRESSURE", 260.0, 280.0)
            + field("SWAT", 0.1, 0.2)
            + field("SGAS", 0.2, 0.3)
            + field("RS", 100.0, 105.0)
            + field("RV", 0.01, 0.02)
        )
        self.csv.write_text(
            "global,pressure,sw,sg,rs,rv\n2,284,.2,.3,105,.02\n0,257,.1,.2,100,.01\n"
        )

    def test_unordered_and_parent_grid(self):
        child = self.rst.parent / "one-day"
        child.mkdir()
        moved = self.rst.rename(child / self.rst.name)
        result = compare(self.csv, moved)
        self.assertEqual(
            result["pressure"],
            {
                "mae": 3.5,
                "rmse": 5 / math.sqrt(2),
                "max_abs": 4,
                "worst_global": 2,
            },
        )
        for key in ("sw", "sg", "rs", "rv"):
            self.assertEqual(result[key]["rmse"], 0)

    def test_masks_use_flow_and_preserve_global_ids(self):
        # Flow cell zero has gas with negligible oil. The last active cell
        # has oil with gas at the exact exclusion threshold.
        source = self.rst.read_bytes()
        source = source.replace(field("SWAT", 0.1, 0.2), field("SWAT", 0.799999, 0.2))
        source = source.replace(field("SGAS", 0.2, 0.3), field("SGAS", 0.2, 1e-5))
        self.rst.write_bytes(source)
        self.csv.write_text(
            "global,pressure,sw,sg,rs,rv\n2,280,.2,.3,101,.6\n0,260,.1,0,10,.03\n"
        )
        result = compare(self.csv, self.rst)
        self.assertEqual(result["rs"]["max_abs"], 90)
        self.assertAlmostEqual(result["rv"]["max_abs"], 0.58)
        for k, g, expected in (("rs_oil", 2, 4), ("rv_gas", 0, 0.02)):
            self.assertEqual(result[k]["count"], 1)
            self.assertEqual(result[k]["worst_global"], g)
            for field_name in ("rmse", "max_abs", "mae"):
                self.assertAlmostEqual(result[k][field_name], expected)

    def test_empty_mask(self):
        source = self.rst.read_bytes().replace(
            field("SGAS", 0.2, 0.3), field("SGAS", 0.0, 0.0)
        )
        self.rst.write_bytes(source)
        stats = compare(self.csv, self.rst)["rv_gas"]
        self.assertEqual(stats["count"], 0)
        self.assertIsNone(stats["rmse"])
        self.assertIsNone(stats["worst_global"])

    def test_invalid_rows(self):
        source = self.csv.read_text()
        for old, new in (
            ("0,257", "1,257"),
            ("0,257", "2,257"),
            ("284", "inf"),
            ("105", "nan"),
            ("0,257,.1,.2,100,.01\n", ""),
            ("sw", "sg"),
        ):
            with self.subTest(value=new), self.assertRaises(ValueError):
                self.csv.write_text(source.replace(old, new))
                compare(self.csv, self.rst)

    def test_wrong_restart(self):
        source = self.rst.read_bytes()
        for old, new in (
            (field("DOUBHEAD", 8.0), field("DOUBHEAD", 1.0)),
            (field("SEQNUM", 1), field("SEQNUM", 0)),
            (field("SGAS", 0.2, 0.3), field("SGAS", 0.2)),
            (field("SGAS", 0.2, 0.3), field("SGAS", 0.2, float("nan"))),
            (field("SGAS", 0.2, 0.3), b""),
            (source, source + source),
        ):
            with self.subTest(record=old[:14]), self.assertRaises(ValueError):
                self.rst.write_bytes(source.replace(old, new))
                compare(self.csv, self.rst)
