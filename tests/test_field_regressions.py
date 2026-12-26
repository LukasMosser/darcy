"""The archived and live FIELD runners must catch the same accuracy failures."""

import json
import unittest

from bench.check import RESULTS, check_history, history
from bench.scorecard import CPU_REPORTS


def load_case(case, source="darcy"):
    path = RESULTS / source / (case + ".csv")
    stats = json.loads(path.with_suffix(".json").read_text())["with_output"]
    reference = history(RESULTS / "flow" / path.name)
    return history(path), reference, stats.get("darcy", stats)


class FieldChecks(unittest.TestCase):
    def test_both_archives_against_complete_flow_schedules(self):
        for source in ("darcy", "darcy-flow"):
            for case, count in CPU_REPORTS.items():
                with self.subTest(source=source, case=case):
                    data, ref, stats = load_case(case, source)
                    self.assertEqual(stats["report_steps"], count)
                    metrics = check_history(case, data, ref, stats)
                    self.assertTrue(metrics)
                    if case == "SPE9":
                        self.assertEqual(
                            sum(k.startswith("WBHP_") for k in metrics), 26
                        )

    def test_spe3_idle_and_flowing_column_errors(self):
        for case in ("SPE3CASE1", "SPE3CASE2"):
            data, ref, stats = load_case(case)
            for stopped in (False, True):
                with self.subTest(case=case, stopped=stopped):
                    changed = [
                        x + (4 if (q == 0) == stopped else 0)
                        for x, q in zip(ref["WBHP_INJ"], ref["FGIR"], strict=True)
                    ]
                    with self.assertRaisesRegex(ValueError, "injector pressure"):
                        check_history(case, data | {"WBHP_INJ": changed}, ref, stats)

    def test_missing_series_and_single_pressure_spike_are_visible(self):
        data, ref, stats = load_case("SPE9")
        well = next(k for k in data if k.startswith("WBHP_"))
        missing = data.copy()
        del missing[well]
        with self.assertRaisesRegex(ValueError, "Missing comparison fields"):
            check_history("SPE9", missing, ref, stats)
        data[well][5] = ref[well][5] + 80
        with self.assertRaisesRegex(ValueError, "pressure peak"):
            check_history("SPE9", data, ref, stats)

    def test_gas_appearance_cannot_hide_invalid_phase_totals(self):
        data, ref, stats = load_case("SPE1CASE2_ACTNUM")
        # Oil saturation is absent in this Flow export. Checking only the
        # intersection of the two sets of columns would miss the extra oil.
        self.assertNotIn("BOSAT_1", ref)
        data["BOSAT_1"][1] += 0.01
        with self.assertRaisesRegex(ValueError, "invalid saturation"):
            check_history("SPE1CASE2_ACTNUM", data, ref, stats)

    def test_water_and_solution_gas_cannot_escape_the_screen(self):
        for case, key in [
            ("SPE1CASE2", "FWPT"),
            ("SPE9", "FWPT"),
            ("SPE3CASE1", "BRS_1"),
        ]:
            with self.subTest(case=case, key=key):
                data, ref, stats = load_case(case)
                data[key][-1] = ref[key][-1] * 1.02 + 1
                with self.assertRaisesRegex(ValueError, key):
                    check_history(case, data, ref, stats)

    def test_empty_inventory_check_is_not_a_pass(self):
        data, ref, stats = load_case("SPE1CASE1")
        for bad in ([], [0, 0], [0, 0, float("nan")]):
            with self.assertRaisesRegex(ValueError, "Component balance"):
                check_history("SPE1CASE1", data, ref, stats | {"inventory_error": bad})
