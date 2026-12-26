"""Validate the two archived FIELD sector runs offline."""

import json
import unittest
from unittest.mock import patch

from bench.scale import check


class Sectors(unittest.TestCase):
    def test_archived_results(self):
        summary = check.run(("cpu", "flow", "gpu"), ("matched", "refined"))
        self.assertEqual(
            summary, json.loads((check.ROOT / "comparison.json").read_text())
        )
        for case, data in summary.items():
            for engine in ("cpu", "gpu"):
                result = data[engine]
                # Keep the original rate discrepancy visible in the archive.
                self.assertEqual(
                    result["vs_flow"]["outside_limits"],
                    ["FGPR", "FOPR"] if case == "NESS" else [],
                )
                self.assertFalse(result["vs_matched"]["outside_limits"])
                self.assertFalse(result["vs_refined"]["outside_limits"])

    def test_deck_identity_and_solver_checks(self):
        case = "TARBERT"
        meta, rows = check.read(case, "gpu")
        with self.assertRaisesRegex(ValueError, "input identity"):
            check.validate("NESS", "gpu", meta, rows)
        for key, value in (
            ("active_cells", 66000),
            ("inventory_error", [0, float("nan"), 0]),
            ("max_cnv", 0.001),
            ("max_balance", 1e-5),
            ("gpu_cpr", {"method": "aggregation", "cycles": 0}),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                meta, rows = check.read(case, "gpu")
                meta["runs"][-1]["darcy"][key] = value
                check.validate(case, "gpu", meta, rows)

    def test_timeline_and_state(self):
        case = "NESS"
        meta, rows = check.read(case, "cpu")
        with self.assertRaisesRegex(ValueError, "missing daily reports"):
            check.validate(case, "cpu", meta, rows[1:])
        for key, value in (
            ("FGIT", 0),
            ("BGSAT_32673", 0),
            ("BPR_32673", -1),
            ("BRS_32673", float("inf")),
            ("WBHP_P4", 4010),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                mutated = [*rows[:-1], {**rows[-1], key: value}]
                check.validate(case, "cpu", meta, mutated)

    def test_flow_replay_schedule(self):
        for key in ("durations", "summary_days"):
            meta, rows = check.read("NESS", "matched")
            meta[key][0] += 0.01
            cpu = check.read("NESS", "cpu")
            with (
                self.subTest(key=key),
                patch.object(check, "read", side_effect=[(meta, rows), cpu]),
                self.assertRaises(ValueError),
            ):
                check.matched("NESS", "matched")
