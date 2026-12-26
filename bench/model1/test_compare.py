"""Regression checks using the checked-in numeric summaries only."""

import json
import unittest

from bench.model1.compare import CASE, ROOT, history, timing, validate


def recorded(name):
    path = ROOT / name / (CASE + ".csv")
    return history(path), json.loads(path.with_suffix(".json").read_text())


class Model1(unittest.TestCase):
    def test_provenance_and_dates(self):
        data, meta = recorded("darcy-gpu")
        with self.assertRaisesRegex(ValueError, "include"):
            validate("darcy-gpu", data, {**meta, "include_sha256": "wrong"})
        data["day"][200] += 1
        with self.assertRaisesRegex(ValueError, "report 201"):
            validate("darcy-gpu", data, meta)

    def test_convergence_in_timed_trial(self):
        data, meta = recorded("darcy-gpu")
        meta["warm"][1]["max_balance"] = 0.1
        with self.assertRaisesRegex(ValueError, "max_balance"):
            validate("darcy-gpu", data, meta)

    def test_device_proof(self):
        for name in ("darcy-gpu", "jutul-gpu", "flow-gpu"):
            with self.subTest(name=name):
                data, meta = recorded(name)
                validate(name, data, meta)
                if name == "darcy-gpu":
                    meta["with_output"]["gpu_cpr"]["cycles"] = 0
                elif name == "jutul-gpu":
                    meta["proof"]["linear_residual_type"] = "Vector"
                else:
                    meta["cupti"] = []
                with self.assertRaises(ValueError):
                    validate(name, data, meta)

    def test_controls_and_phase_state(self):
        for field in ("FGIR", "WBHP_OP01", "BGSAT_1", "FOPT"):
            with self.subTest(field=field):
                data, meta = recorded("darcy-gpu")
                data[field][300] = -1
                with self.assertRaises(ValueError):
                    validate("darcy-gpu", data, meta)

    def test_time_scopes(self):
        for name in ("darcy-gpu", "flow-cpu", "jutul-gpu"):
            _, meta = recorded(name)
            result = timing(name, meta)
            self.assertEqual(
                result["median_process_s"],
                meta.get("median_process_s", meta.get("median_wall_s")),
            )
            self.assertEqual(result["median_warm_s"], meta.get("median_warm_s"))
