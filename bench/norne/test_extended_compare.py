"""Synthetic report alignment, injection balance, and restart selection tests."""

import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench.norne import extended_compare as comp
from bench.norne.test_history_compare import field


class ExtendedCompare(unittest.TestCase):
    def setUp(self):
        rows = []
        for day in (1, *comp.DAYS):
            injected = max(0, day - 8) * 4
            row = {
                "TIME": day,
                "report": day in comp.DAYS,
                "FPR": 275.0 - day / 10,
                "FOPR": 1.0,
                "FWPR": 0.1,
                "FGPR": 2.0,
                "FGIR": 4.0 if day > 8 else 0.0,
                "FGIT": injected,
                "FOPT": day,
                "FWPT": day / 10,
                "FGPT": 2 * day,
                "FOIP": 1000 - day,
                "FWIP": 1000 - day / 10,
                "FGIP": 1000 - 2 * day + injected,
                "WBHP_C-4H": 270.0,
                "WBHP_B-2H": 250.0,
                "WBHP_D-1H": 225.0,
            }
            if day > 41:
                row["WBHP_D-2H"] = 235.0
            rows.append(row)
        self.run_data = {
            "initial": [1000] * 3,
            "reports": rows,
            "accepted": len(rows),
            "inventory_error": [0.0] * 3,
        }
        self.flow = {"reports": [dict(row) for row in rows if row["report"]]}

    def test_substeps_and_late_well(self):
        # The extra first-day substep must be excluded from the rate RMSE,
        # while all seven dates including zero-injection day eight count.
        self.run_data["reports"][0]["FGIR"] = 99.0
        self.flow["reports"][4]["FGIR"] = 2.0
        self.flow["reports"][-1]["FOPT"] += 3.0
        self.flow["reports"][3]["WBHP_D-2H"] -= 1.0
        errors = comp.compare_reports(self.run_data, self.flow)
        self.assertAlmostEqual(
            errors["peak_normalized_rate_rmse"]["FGIR"], 2 / math.sqrt(7) / 4
        )
        self.assertEqual(errors["max_wbhp_error_bar"]["WBHP_D-2H"], 1.0)
        self.assertEqual(errors["signed_final_errors"]["FOPT"], -3.0)
        self.assertEqual(errors["max_inventory_error"], [0.0] * 3)

    def test_bad_history(self):
        for key, value in (
            ("report", False),
            ("TIME", 12),
            ("FPR", math.nan),
            ("FGIT", 1),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                row = self.run_data["reports"][2]
                original = row[key]
                try:
                    row[key] = value
                    comp.compare_reports(self.run_data, self.flow)
                finally:
                    row[key] = original
        self.flow["reports"].pop(3)
        with self.assertRaises(ValueError):
            comp.compare_reports(self.run_data, self.flow)

    def test_seventh_report_sequence_and_day(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(comp, "REFERENCE", Path(tmp)),
        ):
            base = Path(tmp, comp.DECK)
            base.with_suffix(".EGRID").write_bytes(field("ACTNUM", 0, 1))
            folder = Path(tmp, "day-143")
            folder.mkdir()
            cells = Path(tmp, "end.csv")
            cells.write_text("global,pressure,sw,sg,rs,rv\n1,260,.2,.2,100,.01\n")
            for seq, day in [(7, 143.0), (6, 143.0), (7, 115.0)]:
                rst = folder / base.with_suffix(".UNRST").name
                rst.write_bytes(
                    field("SEQNUM", seq)
                    + field("DOUBHEAD", day)
                    + field("PRESSURE", 260.0)
                    + field("SWAT", 0.2)
                    + field("SGAS", 0.2)
                    + field("RS", 100.0)
                    + field("RV", 0.01)
                )
                if seq == 7 and day == 143:
                    self.assertEqual(comp.compare(cells, 143)["pressure"]["rmse"], 0.0)
                else:
                    with self.assertRaises(ValueError):
                        comp.compare(cells, 143)
