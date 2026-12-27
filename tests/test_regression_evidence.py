"""Guard the historical distinctions between measurements and failed diagnostics."""

import json
import unittest
from unittest.mock import patch

from bench.aquifers.compare import decks
from bench.compare import ROOT
from bench.norne import check_events as events
from bench.norne import check_winter as winter
from bench.norne import full_compare as full


class Evidence(unittest.TestCase):
    def test_flow_aquifer_controls_have_strictly_decreasing_pvdo(self):
        # Even the water-filled test cell needs a valid oil table for Flow.
        for name, deck in decks().items():
            with self.subTest(case=name):
                table = deck.split(b"\nPVDO\n", 1)[1].split(b"/", 1)[0]
                values = [float(x) for x in table.split()]
                self.assertEqual(len(values), 6)
                self.assertLess(values[0], values[3])
                self.assertGreater(values[1], values[4])

    def test_dilu_exhaustion_is_a_ten_day_diagnostic(self):
        data = json.loads((ROOT / "model1/ablation/SPE10-MOD01-01.json").read_text())
        short = {}
        for trial in data["trials"]:
            flags = trial["flags"]
            if flags[0] != "10":
                self.assertEqual(trial["stats"]["report_steps"], 800)
                continue
            self.assertEqual(trial["stats"]["report_steps"], 1)
            short[flags[flags.index("--preconditioner") + 1]] = trial
        dilu = short["dilu"]
        self.assertGreater(dilu["linear_failures"], 0)
        self.assertGreaterEqual(
            dilu["stats"]["rejected_steps"], dilu["linear_failures"]
        )
        for name, method in (
            ("cpr-amg", "reduction"),
            ("cpr-aggregation", "aggregation"),
        ):
            trial = short[name]
            self.assertEqual(trial["stats"]["gpu_cpr"]["method"], method)
            self.assertGreater(trial["stats"]["gpu_cpr"]["cycles"], 0)
            self.assertEqual(trial["linear_failures"], 0)
            self.assertLess(
                trial["stats"]["linear_iterations"], dilu["stats"]["linear_iterations"]
            )

    def test_timed_out_and_failed_julia_runs_cannot_claim_medians(self):
        hashes = events.read("flow_gpu")["input_sha256"]
        original = events.read
        for name, count in (("jutul_gpu", 0), ("jutul_gpu_flat", 2)):
            sample = original(name)
            self.assertEqual(len(sample["trials"]), count)
            self.assertNotEqual(sample["returncode"], 0)
            for change in ({"medians": {"total_s": 1}}, {"returncode": 0}):
                with (
                    self.subTest(name=name, change=change),
                    patch.object(
                        events,
                        "read",
                        side_effect=lambda key, data=sample | change, target=name: (
                            data if key == target else original(key)
                        ),
                    ),
                    self.assertRaisesRegex(ValueError, "failed CUDA diagnostic"),
                ):
                    events.check_julia(hashes)

    def test_julia_grid_and_omitted_controls_survive_projection(self):
        # Both CPU Julia runs operate on a smaller active grid. The older
        # export also records saturation and transmissibility corrections.
        early = json.loads((ROOT / "norne/extended/jutul.json").read_text())
        self.assertFalse(early["comparable"])
        messages = " ".join(early["model_messages"])
        self.assertIn("Negative saturation in 215 cells", messages)
        self.assertIn("2 non-finite half-transmissibilities", messages)
        meta, reports = full.decode((full.OUTPUT / "jutul.json").read_text())
        self.assertEqual(early["active"], 44417)
        self.assertEqual(full.performance("jutul", meta)["active"], early["active"])
        self.assertTrue(
            {"WTRACER", "GCONINJE", "GRUPTREE", "THPRES"}
            <= set(meta["keyword_diagnostics"]["unsupported"])
        )
        self.assertFalse(any(set(full.TRACE) & row.keys() for row in reports))

    def test_julia_diagnostics_accept_both_warning_forms_and_console_color(self):
        report = full.julia_diagnostics(
            "SOLUTION/\x1b[1mTHPRES\x1b[0m - Unsupported keyword\n"
            "Unsupported keyword: Keyword GRUPTREE was present, but is not supported.\n"
            "GRID/PINCH - PINCH is only partially supported.\n"
            "SOLUTION/THPRES - Unsupported keyword\n"
        )
        self.assertEqual(
            report, {"unsupported": ["GRUPTREE", "THPRES"], "partial": ["PINCH"]}
        )

    def test_gpu_jacobian_mismatches_cannot_pass_verification(self):
        flow = winter.read("flow")
        h100 = winter.read("h100")
        run = h100["gpu"]["validation"]
        audit = h100["verification"]
        winter.verify_device(audit, run, flow)
        # Scaled block errors from the two failed winter assembly audits.
        # The last case catches accidental reuse of SEA storage for a slug.
        for key, error in [
            ("max_matrix_difference", 1.0831267012288766e-7),
            ("max_matrix_difference", 1.595973707635423e-7),
            ("max_tracer_difference", 1e-6),
        ]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, key):
                winter.verify_device(audit | {key: error}, run, flow)
