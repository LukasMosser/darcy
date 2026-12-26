"""Paired C-4H shut-in on the refined Flow time grid."""

import json
import unittest

from bench.norne import workover as w


class Workover(unittest.TestCase):
    def setUp(self):
        archive = json.loads((w.ROOT / "results/norne/datum/workover.json").read_text())
        self.runs = archive["runs"]
        self.comparison = archive["comparison"]

    def test_workover_preserves_the_original_deck_comparison(self):
        result = w.verify(self.runs)
        self.assertEqual(result, self.comparison)
        self.assertGreater(result["original"]["peak_bar"], 10)
        self.assertLess(result["workover"]["peak_bar"], 0.001)
        self.assertLess(result["peak_change_at_top_bar"], 0.001)

    def test_one_explicit_datum_change_at_the_replacement_interval(self):
        raw = b"COMPDAT\n 'C-4H'   11   35   16   16      'OPEN' /\n/\nWCONHIST\n"
        modified = w.at_connection(raw)
        self.assertEqual(modified.split(b"\nWELSPECS")[0], raw.split(b"\nWCONHIST")[0])
        self.assertTrue(modified.endswith(b"\nWCONHIST\n"))
        with self.assertRaises(ValueError):
            w.at_connection(modified)
        with self.assertRaises(ValueError):
            w.at_connection(raw + raw)

    def test_omit_an_observation_or_copy_bhp(self):
        rows = self.runs["workover"]["readings"]
        rows[0][2] = rows[0][1] + 0.5
        with self.assertRaisesRegex(ValueError, "nonzero head"):
            w.verify(self.runs)
        rows.pop(0)
        with self.assertRaisesRegex(ValueError, "incomplete week"):
            w.verify(self.runs)

    def test_changed_geometry_and_unbalanced_internal_rates(self):
        s = self.runs["workover"]["samples"][1]
        s["datum_m"] -= 10
        with self.assertRaisesRegex(ValueError, "reference depth"):
            w.verify(self.runs)
        s["datum_m"] += 10
        s["connections"][1]["darcy_gas_sm3_d"] += 5
        with self.assertRaisesRegex(ValueError, "crossflow imbalance"):
            w.verify(self.runs)
