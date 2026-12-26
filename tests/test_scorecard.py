"""Verify the archived scorecard without running a solver or fetching data."""

import math
import unittest

from bench import scorecard


class ScorecardTests(unittest.TestCase):
    def test_published_archive(self):
        self.assertEqual(scorecard.render(), scorecard.OUTPUT.read_text(encoding="utf-8"))

    def test_elapsed_and_host_peak_are_independent_medians(self):
        trials = [
            {"process_s": 2, "peak_rss_kib": 8192},
            {"process_s": 3, "peak_rss_kib": 4096},
            {"process_s": 1, "peak_rss_kib": 2048},
        ]
        self.assertEqual(scorecard.process(trials), (2, 4))
        for bad in (
            {"exit": 1},
            {"returncode": 124},
            {"process_s": math.nan},
            {"peak_rss_kib": math.inf},
            {"peak_rss_kib": 0},
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                scorecard.process([*trials[:2], trials[-1] | bad])
        with self.assertRaises(ValueError):
            scorecard.process(trials[:2])

    def test_reject_incompatible_or_stale_cpu_measurements(self):
        flow = scorecard.read("flow/SPE9")
        darcy = scorecard.read("darcy-flow/SPE9")
        for key in ("cpu", "arch", "deck_sha256", "median_wall_s", "median_peak_rss_kib"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                scorecard.cpu_pair(flow, darcy | {key: "changed"})
        darcy["runs"][0]["threads"] = 2
        with self.assertRaises(ValueError):
            scorecard.cpu_pair(flow, darcy)

    def test_paired_runtime_and_memory_claim(self):
        for case in scorecard.CPU_REPORTS:
            with self.subTest(case=case):
                speed, memory = scorecard.cpu_pair(
                    scorecard.read(f"flow/{case}"), scorecard.read(f"darcy-flow/{case}")
                )
                self.assertGreater(speed, 1)
                self.assertGreater(memory, 1)
