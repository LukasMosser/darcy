"""Gas start-up regression on independent and time-refined SPE10 sectors."""

import json
import unittest
from unittest.mock import patch

from bench.scale import check, startup


class Startup(unittest.TestCase):
    def test_sector_regression(self):
        archive = json.loads((startup.OUT / "comparison.json").read_text())
        engines = list(archive["sources"])
        self.assertEqual(set(engines), {"cpu", "gpu"})
        self.assertEqual(archive, startup.compare(engines))
        for case, result in archive["cases"].items():
            target = result["flow_day_one_oil"]
            for engine in engines:
                with self.subTest(case=case, engine=engine):
                    current = result[engine]
                    self.assertLess(abs(current["day_one_oil"] / target - 1), 0.01)
                    for rate in ("FOPR", "FGPR"):
                        self.assertLess(current["vs_flow"][rate], 0.05)
            refinement = result["refined_cpu"]
            self.assertEqual(refinement["reports"], {"TARBERT": 22, "NESS": 24}[case])
            for group in ("all", "daily"):
                self.assertEqual(refinement[group]["outside_limits"], [])

    def test_device_and_host_startup_agree(self):
        for case in check.CASES:
            _, cpu = check.read(case, "startup/cpu")
            _, gpu = check.read(case, "startup/gpu")
            delta = check.compare(gpu, cpu)
            for rate in ("FOPR", "FGPR"):
                self.assertLess(delta[rate], 0.001)
            for pressure in ("BPR", "WBHP"):
                self.assertLess(delta[pressure], 0.1)
            self.assertLess(delta["BGSAT"], 1e-4)

    def test_unequal_timesteps_still_expose_the_startup_transient(self):
        case = startup.compare(["cpu"])["cases"]["NESS"]
        self.assertGreater(case["flow_resolution_effect"]["FOPR"], 0.1)
        self.assertEqual(
            case["cpu"]["vs_fine_flow"]["outside_limits"], ["FGPR", "FOPR"]
        )
        self.assertLess(case["refined_cpu"]["daily"]["FOPR"], 0.005)

    def test_instantaneous_rate_error_cannot_hide_behind_totals(self):
        _, legacy = check.read("NESS", "cpu")
        _, reference = check.read("NESS", "flow")
        _, fixed = check.read("NESS", "startup/cpu")
        for rate in ("FOPR", "FGPR"):
            wrong = dict(fixed[0])
            wrong[rate] = legacy[0][rate]
            with self.subTest(rate=rate), self.assertRaisesRegex(ValueError, rate):
                startup.compare_rates([wrong, *fixed[1:]], reference)

    def test_solver_settings_must_match_the_recorded_experiment(self):
        original = check.read

        def altered(case, engine):
            meta, rows = original(case, engine)
            if engine == "startup/cpu":
                meta["command"][-1] = "0.1"
            return meta, rows

        with (
            patch.object(check, "read", side_effect=altered),
            self.assertRaisesRegex(ValueError, "solver options"),
        ):
            startup.compare(["cpu"])

    def test_failed_first_step_and_provisional_mass_are_rejected(self):
        meta, rows = check.read("NESS", "startup/cpu")
        with self.assertRaisesRegex(ValueError, "double-counted"):
            startup.verify_startup(meta, [dict(rows[0], FGIT=125), *rows[1:]])
        meta["runs"][0]["darcy"]["rejected_steps"] = 1
        with self.assertRaisesRegex(ValueError, "cutbacks"):
            startup.verify_startup(meta, rows)

    def test_refinement_checks_deck_binary_and_times(self):
        case = "NESS"
        meta, data = check.read(case, "startup/refined")
        digest = meta["binary_sha256"]
        with self.assertRaisesRegex(ValueError, "CPU build"):
            startup.refined(case, "wrong binary")
        original = check.read

        def trial(name, engine):
            if engine == "startup/refined":
                return meta, data
            return original(name, engine)

        with patch.object(check, "read", side_effect=trial):
            data[1]["day"] += 0.01
            with self.assertRaisesRegex(ValueError, "misaligned"):
                startup.refined(case, digest)
            meta["deck_sha256"] = "other sector"
            with self.assertRaisesRegex(ValueError, "refined input"):
                startup.refined(case, digest)
