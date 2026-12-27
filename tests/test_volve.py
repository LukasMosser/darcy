"""Offline checks for the optional METRIC oil-entry experiment."""
from pathlib import Path
import tempfile
import unittest

from bench.volve import prepare


class OilEntry(unittest.TestCase):
    def test_predictor_isolated_and_before_acceptance(self):
        original = (prepare.ROOT / prepare.HISTORY).read_text(encoding="utf8")
        self.assertNotIn("incoming_oil_guess", original)
        with tempfile.TemporaryDirectory() as tmp:
            for mode in ("all", "retry"):
                dest = Path(tmp) / mode
                prepare.prepare(dest, mode)
                text = (dest / prepare.HISTORY).read_text(encoding="utf8")
                self.assertEqual(text.count("self.incoming_oil_guess"), 1)
                self.assertEqual("if predict && !probed" in text, mode == "retry")
                self.assertLess(text.index("if dt < target"), text.index("self.incoming_oil_guess"))
                self.assertLess(text.index("probed = true"), text.index("self.stats.max_cnv ="))
                with self.assertRaises(FileExistsError):
                    prepare.prepare(dest, mode)
        self.assertEqual(original, (prepare.ROOT / prepare.HISTORY).read_text(encoding="utf8"))

    def test_source_drift_fails_closed(self):
        with self.assertRaisesRegex(ValueError, "solver has changed"):
            prepare.instrument("fn renamed() {}", "retry")
