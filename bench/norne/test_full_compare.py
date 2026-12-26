"""Offline checks of report selection, tracer accounting and Norne error masks."""

import copy
import json
import math
import tempfile
import unittest
from pathlib import Path

from bench.norne import full_compare as full


def point(day, pressure):
    return {
        **dict.fromkeys(full.FIELD, 1.0),
        "TIME": day,
        "WBHP_A": pressure,
        "WBHP_B": 0.0,
        "FTPTSEA": 0.0,
    }


class FullHistory(unittest.TestCase):
    def test_select_final_substep_and_reject_missing_blocks(self):
        blocks = [
            ("SEQHDR", (1,)),
            ("MINISTEP", (0,)),
            ("PARAMS", (1.0, 22.0)),
            ("PARAMS", (8.0, 11.0)),
            ("SEQHDR", (2,)),
            ("PARAMS", (25.0, 33.0)),
        ]
        keys = ["TIME", "FPR"]
        rows, count = full.endpoints(blocks, keys)
        self.assertEqual(count, 3)
        self.assertEqual(
            rows, [{"TIME": 8.0, "FPR": 11.0}, {"TIME": 25.0, "FPR": 33.0}]
        )
        for damaged in (
            blocks[1:],
            blocks[:2] + blocks[4:],
            blocks[:-1],
            blocks + [("SEQHDR", (4,))],
            blocks + [("PARAMS", (25.0, 23.0))],
        ):
            with self.subTest(damaged=damaged), self.assertRaises(ValueError):
                full.endpoints(damaged, keys)

    def test_fractions_zero_rate_and_shut_in_pressure(self):
        flow = [point(8, 10), {**point(25, 25), "STOP_A": 1, "FWIR": 4, "FWIT": 8}]
        darcy = copy.deepcopy(flow)
        darcy[0].update(WBHP_B=700.0, FWIR=3)
        darcy[1].update(WBHP_A=22, FWIT=6, FPR=5)
        stats = full.measure(darcy, flow, flow, tracer=False)
        self.assertAlmostEqual(
            stats["peak_normalized_rmse"]["FWIR"], 2 / math.sqrt(2) / 4
        )
        self.assertEqual(stats["relative_final"]["FWIT"], -0.25)
        self.assertEqual(stats["max_fpr_error_bar"], 4)
        self.assertNotIn("FTPTSEA", stats["relative_final"])
        bhp = stats["bhp"]
        self.assertEqual(bhp["connected"]["count"], 2)
        self.assertEqual(bhp["connected_zero_rate"]["count"], 1)
        self.assertEqual(bhp["connected_zero_rate"]["max_abs_bar"], 3)
        self.assertEqual(bhp["worst_connected_by_well"]["A"]["day"], 25)
        self.assertEqual(bhp["flow_zero_either_nonzero"]["max_abs_bar"], 700)
        del darcy[0]["WBHP_A"]
        with self.assertRaisesRegex(ValueError, "Missing connected"):
            full.measure(darcy, flow, flow, tracer=False)
        sparse = full.measure(darcy, flow, flow, tracer=False, require_all=False)
        self.assertEqual(sparse["bhp"]["missing_connected"], 1)
        darcy[0]["TIME"] = 9
        with self.assertRaisesRegex(ValueError, "Mismatched"):
            full.measure(darcy, flow, flow, tracer=False, require_all=False)

    def test_secondary_pulses_and_absent_tracers(self):
        pulse = {
            "TIME": 685,
            "FTIRS36": 100.0,
            "FTITS36": 100.0,
            "FTPRS36": 0.0,
            "FTPTS36": 0.0,
            "FTPCS36": 0.0,
            "S36_in_place": 100.0,
            "S36_balance_error": 0.0,
        }
        rows = [{"TIME": 684}, pulse, {**pulse, "TIME": 694, "FTIRS36": 0.0}]
        self.assertEqual(full.tracer_history(rows, "S36"), 0)
        self.assertEqual(rows[0]["FTITS36"], 0)
        rows[-1]["S36_in_place"] = 90
        with self.assertRaisesRegex(ValueError, "balance"):
            full.tracer_history(rows[1:], "S36")
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            full.tracer_history([pulse, {"TIME": 694}], "S36")
        with self.assertRaisesRegex(ValueError, "No injected"):
            full.tracer_history([{"TIME": 3312}], "HTO")

    def test_direct_replay_preserves_raw_sparse_rows(self):
        before = {
            **dict.fromkeys(full.FIELD, 0.0),
            **dict.fromkeys([k for k in full.TRACE if k.endswith("SEA")], 0.0),
            "sea_in_place": 0.0,
        }
        after = {**before, **dict.fromkeys(full.TRACE, 0.0), "TIME": 1}
        for species in full.TRACERS[1:]:
            after["FTIT" + species] = 30.0
            after[species + "_in_place"] = 30.0
            after[species + "_balance_error"] = 0.0
        projected = full.project([before, after])
        self.assertEqual(projected[0]["FTITS36"], 0)
        self.assertNotIn("FTITS36", before)
        self.assertEqual(projected[1]["FTITS36"], 30)

    def test_compact_archive_and_exact_dates(self):
        archive = full.OUTPUT / "flow.json"
        meta, rows = full.decode(archive.read_text())
        first = full.compact(meta, rows)
        self.assertEqual(full.decode(first), (meta, rows))
        self.assertEqual(len(rows), 247)
        prefix = full.winter_prefix(
            rows, json.loads(full.FINE.read_text()), tracer=True
        )
        self.assertEqual(prefix["day_502_ftptsea_sm3"], rows[39]["FTPTSEA"])
        stats = full.measure(rows, rows, rows)
        self.assertEqual(stats["bhp"]["connected"]["count"], 3968)
        self.assertEqual(stats["bhp"]["connected_zero_rate"]["count"], 576)
        self.assertTrue(set(full.TRACE) <= set(stats["peak_normalized_rmse"]))
        rows[80]["TIME"] += 0.5
        with self.assertRaisesRegex(ValueError, "247"):
            full.check_dates(rows)
        rows[80]["TIME"] -= 0.5
        rows[-1]["FWPT"] = float("inf")
        with self.assertRaisesRegex(ValueError, "Nonfinite"):
            full.check_dates(rows)

    def test_well_closure_kept_in_maximum(self):
        flow = [{**point(8, 300), "STOP_A": 1}, {**point(25, 310), "STOP_A": 1}]
        darcy = [point(8, 1), {**point(25, 300), "STOP_A": 1}]
        stats = full.pressures(darcy, flow, flow, require_all=True, paired_rates=True)
        self.assertEqual(stats["connected_zero_rate"]["max_abs_bar"], 299)
        self.assertEqual(stats["both_zero_rate"]["max_abs_bar"], 10)
        self.assertEqual(stats["only_one_zero_rate"]["count"], 1)
        events = full.control_events(
            "Starting time step 0, stepsize 2 days, at day 2733/2764, date = 01-May-2005\n"
            "    The control mode for well E-3CH is oscillating\n"
            "    The control is kept at RESV\n"
            "Well E-3CH will be stopped as it can not operate under current reservoir conditions."
        )
        self.assertEqual(
            events,
            [
                {
                    "well": "E-3CH",
                    "report_day": 2764,
                    "locked_at": "RESV",
                    "stopped": True,
                }
            ],
        )

    def test_warm_julia_memory_and_device_proof(self):
        warnings = full.julia_diagnostics(
            "\x1b[33;1mParser:\x1b[0m GRID/PINCH - PINCH is only partially supported by JutulDarcy.\n"
            "Parser: SCHEDULE/WTRACER - Unsupported keyword. It will be ignored.\n"
            "Unsupported keyword: Keyword GRUPTREE was present, but is not supported.\n"
        )
        self.assertEqual(
            warnings, {"unsupported": ["GRUPTREE", "WTRACER"], "partial": ["PINCH"]}
        )
        meta = {
            "timing": {
                "active": 44417,
                "accepted": 300,
                "newton": 700,
                "linear": 2000,
                "total_s": 450,
                "simulation_s": 445,
            },
            "input_sha256": full.INPUT,
            "peak_rss_bytes": 512 * 2**20,
            "proof": {
                "device": "NVIDIA H100",
                "reservoir_execution": "SolveFullyOnDevice",
                "residual_type": "CuArray",
            },
            "vram": {
                "samples": 14,
                "peak_bytes": 700 * 2**20,
                "baseline_bytes": 10 * 2**20,
            },
        }
        stats = full.performance("jutul_gpu", meta)
        self.assertEqual(stats["active"], 44417)
        self.assertEqual(stats["warm_total_s"], 450)
        self.assertNotIn("process_s", stats)
        self.assertEqual(stats["peak_rss_mib"], 512)
        self.assertEqual(stats["device_peak_mib"], 700)
        meta["vram"]["error"] = "sampling failed"
        self.assertNotIn("device_peak_mib", full.performance("jutul_gpu", meta))
        meta["proof"]["residual_type"] = "Array"
        with self.assertRaisesRegex(ValueError, "CUDA"):
            full.performance("jutul_gpu", meta)

    def test_recompute_archive(self):
        saved = json.loads((full.OUTPUT / "comparison.json").read_text())
        runs = {
            name: (full.OUTPUT / f"{name}.json").read_text() for name in saved["runs"]
        }
        self.assertEqual(full.analyze(runs), saved)
        self.assertTrue(any(name.startswith("darcy-") for name in runs))

    def test_repeats_share_only_identical_vectors(self):
        command = ["darcy-history", "--gpu"]
        base = {
            "device": "H100",
            "cpu": "test",
            "rustc": "1.88",
            "nvcc": "12.8",
            "source_sha256": "a" * 64,
            "manifest_sha256": full.MANIFEST,
            "active": 44431,
            "command": command,
            "gpu_assemblies": 10,
            "gpu_updates": 10,
            "gpu_well_solves": 10,
            "gpu_tracer_steps": 10,
            "accepted": 450,
            "newton": 1000,
            "linear": 5000,
            "simulation_s": 9.0,
            "peak_rss_kib": 40000,
        }
        _, rows = full.decode((full.OUTPUT / "flow.json").read_text())
        other = copy.deepcopy(rows)
        other[20]["FPR"] += 1
        runs = full.trials(
            [
                (
                    "darcy-a",
                    dict(
                        base, process_s=14, command=command + ["--cells", "final.csv"]
                    ),
                    rows,
                ),
                ("darcy-b", dict(base, process_s=10), rows),
                ("darcy-c", dict(base, process_s=11), other),
            ]
        )
        self.assertEqual(set(runs), {"darcy-a", "darcy-c"})
        meta, values = full.decode(runs["darcy-a"])
        self.assertEqual(full.repeated("darcy-a", meta, values, runs)["process_s"], 11)
        meta["repeats"][0]["cpu"] = "changed"
        with self.assertRaisesRegex(ValueError, "Different cpu"):
            full.repeated("darcy-a", meta, values, runs)

    def test_trial_directory_preserves_individual_runs(self):
        with tempfile.TemporaryDirectory() as directory:
            trials = [Path(directory, f"run-{i}.json") for i in range(2)]
            for path in trials:
                path.touch()
            self.assertEqual(
                list(full.label("test=" + directory)),
                [("darcy-test", trials[0]), ("darcy-test-1", trials[1])],
            )
            with self.assertRaisesRegex(ValueError, "NAME=PATH"):
                list(full.label("../test=" + directory))
