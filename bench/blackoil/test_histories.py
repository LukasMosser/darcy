"""Regression checks using the checked-in CPU and device histories."""

import itertools
import json
import unittest

from bench.blackoil.compare import DECK_SHA256, ROOT, collect, load
from bench.blackoil.timings import timing


class Histories(unittest.TestCase):
    def test_dissolved_gas_limit(self):
        limited, _ = load(ROOT, "SPE1CASE1", "darcy-gpu")
        free, _ = load(ROOT, "SPE1CASE2", "darcy-gpu")
        for key in limited:
            if key.startswith("BRS_"):
                rs = limited[key]
                self.assertTrue(all(b <= a + 1e-9 for a, b in itertools.pairwise(rs)), key)
        self.assertGreater(max(free["BRS_1"]), max(limited["BRS_1"]) + 0.1)
        self.assertGreater(max(free["BGSAT_300"]), 0.1)
        self.assertEqual(min(free["BGSAT_300"]), 0.0)

    def test_condensate(self):
        for case in ("SPE3CASE1", "SPE3CASE2"):
            data, _ = load(ROOT, case, "darcy-gpu")
            self.assertGreater(max(data["BOSAT_304"]), 0.2)
            self.assertEqual(data["BOSAT_304"][-1], 0.0)
            self.assertGreater(min(data["BRV_304"]), 0.0)
            self.assertGreater(max(data["BRS_304"]), min(data["BRS_304"]))

    def test_device_agreement(self):
        # Per-sample limits on dissolved gas, free gas, condensate and pressure.
        # Different linear solvers can change the adaptive time partition.
        limits = {
            "BGSAT_": 0.001,
            "BOSAT_": 0.001,
            "BRS_": 0.001,
            "BRV_": 0.0001,
            "WBHP_": 2.0,
            "BPR_": 2.0,
        }
        for case in DECK_SHA256:
            gpu, _ = load(ROOT, case, "darcy-gpu")
            cpu, _ = load(ROOT, case, "darcy-cpu")
            for key in gpu:
                for prefix, bound in limits.items():
                    if key.startswith(prefix):
                        err = max(abs(x - y) for x, y in zip(gpu[key], cpu[key], strict=True))
                        self.assertLess(err, bound, (case, key))

    def test_complete_comparison(self):
        groups, missing = collect(ROOT)
        self.assertFalse(missing)
        self.assertEqual(len(groups), 25)
        for case in DECK_SHA256:
            for backend in ("darcy", "flow", "jutul"):
                for device in ("cpu", "gpu"):
                    name = f"{backend}-{device}"
                    d = json.loads((ROOT / name / f"{case}.json").read_text())
                    row = timing(case, name, d)
                    if device == "gpu":
                        self.assertIn("H100", row["accelerator"])
