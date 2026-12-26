"""Offline checks for FIELD aquifer input identity, stepping and signed exchanges."""

import json
import unittest

from bench.aquifers.compare import OUT, compare


class AquiferChecks(unittest.TestCase):
    def setUp(self):
        self.darcy = json.loads((OUT / "darcy.json").read_text())
        self.flow = json.loads((OUT / "flow.json").read_text())

    def test_all_days_and_quantities(self):
        errors = compare(self.darcy, self.flow)
        self.assertEqual(len(errors), 8)
        self.assertLess(errors["FETP", "AAQT"], 7e-6)
        self.assertEqual(errors["FLUX", "AAQR"], 0.0)
        for name, case in self.darcy["cases"].items():
            total = 0.0
            for r in case["reports"]:
                total += r["AAQR"]
                self.assertAlmostEqual(r["AAQT"], total, places=8)
                if name == "FLUX":
                    self.assertEqual(r["AAQR"], 0.02 * 500)
                else:
                    self.assertAlmostEqual(r["AAQP"], 2200 - total / 100, places=8)

    def test_reject_different_data(self):
        case = self.flow["cases"]["FETP"]
        for key, bad in (("deck_sha256", "wrong"), ("steps", 7), ("vectors", {})):
            with self.subTest(key=key), self.assertRaises(ValueError):
                changed = self.flow | {"cases": {"FETP": case | {key: bad}}}
                compare(self.darcy, changed)

    def test_reject_mid_run_drift(self):
        row = self.darcy["cases"]["FLUX"]["reports"][2]
        for key in ("AAQT", "AAQR", "AAQP", "BPR", "TIME"):
            old = row[key]
            row[key] += 0.001
            with self.subTest(key=key), self.assertRaises(ValueError):
                compare(self.darcy, self.flow)
            row[key] = old
