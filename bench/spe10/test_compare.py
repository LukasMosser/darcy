"""Offline failure checks for the SPE10 timeline and comparison metrics."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import compare


class TestComparison(unittest.TestCase):
    def test_incomplete_or_corrupt_history(self):
        header, *rows = (compare.ROOT / "cuda.csv").read_text().splitlines()
        invalid = [rows[:-1], [rows[0], *rows[:-1]],
                   ["nan," + rows[0].split(",", 1)[1], *rows[1:]]]
        with tempfile.TemporaryDirectory() as root, patch.object(compare, "ROOT", Path(root)):
            for bad in invalid:
                (Path(root) / "bad.csv").write_text("\n".join([header, *bad]))
                with self.assertRaises(ValueError):
                    compare.history("bad")

    def test_signed_and_absolute_metrics(self):
        with patch.object(compare, "VECTORS", ["rate"]):
            rows = [{"rate": 5}, {"rate": 8}]
            ref = [{"rate": 2}, {"rate": 12}]
            result, = compare.errors("example", rows, ref)
            self.assertEqual(result["max_absolute"], 4)
            self.assertEqual(result["final_difference"], -4)
            self.assertAlmostEqual(result["rmse"], (25/2)**0.5)
            self.assertAlmostEqual(result["peak_normalized_rmse_pct"], 100*(25/2)**0.5/12)


if __name__ == "__main__":
    unittest.main()
