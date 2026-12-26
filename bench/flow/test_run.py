"""Synthetic, tiny Eclipse records require no Flow installation."""
import struct
import tempfile
import unittest
from pathlib import Path

from run import arrays, history


def record(data):
    size = struct.pack(">I", len(data))
    return size + data + size


def array(name, kind, values):
    fmt = {"CHAR": ">8s", "INTE": ">i", "REAL": ">f"}[kind]
    header = struct.pack(">8si4s", name.ljust(8), len(values), kind.encode())
    # One element per record to exercise the multiple-record reader.
    return record(header) + b"".join(record(struct.pack(fmt, x)) for x in values)


class FlowSummaryTest(unittest.TestCase):
    def test_reports(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp, "CASE")
            keys = [b"TIME", b"FOPR", b"FGOR", b"BRS", b"WWPR", b"WWPR", b"WBHP"]
            names = [b"", b"", b"", b"", b"A", b"B", b"INJ"]
            base.with_suffix(".SMSPEC").write_bytes(
                array(b"KEYWORDS", "CHAR", [k.ljust(8) for k in keys])
                + array(b"WGNAMES", "CHAR", [k.ljust(8) for k in names])
                + array(b"NUMS", "INTE", [0, 0, 0, 304, 0, 0, 0])
            )
            base.with_suffix(".UNSMRY").write_bytes(
                array(b"SEQHDR", "INTE", [1])
                + array(b"PARAMS", "REAL", [1, 99, 1, 1, 1, 1, 99])
                + array(b"PARAMS", "REAL", [5, 10, 2, 3, 4, 5, 6])
                + array(b"SEQHDR", "INTE", [2])
                + array(b"PARAMS", "REAL", [9, 20, 4, 6, 8, 10, 12])
            )
            rows = list(history(base))
            self.assertEqual([r["day"] for r in rows], [5, 9])
            self.assertEqual(rows[0]["FGPR"], 20)
            self.assertEqual(rows[0]["FWPR"], 9)
            self.assertEqual(rows[0]["BRS_304"], 3)
            self.assertEqual(rows[1]["WBHP_INJ"], 12)
            self.assertNotIn("FGIR", rows[0])

    def test_truncated_array(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, "bad.SMSPEC")
            path.write_bytes(array(b"NUMS", "INTE", [1])[:-1])
            with self.assertRaises(ValueError):
                list(arrays(path))


if __name__ == "__main__":
    unittest.main()
