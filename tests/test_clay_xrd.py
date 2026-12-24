"""clay-xrd 的行为测试。"""
from __future__ import annotations

import csv
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from clay_xrd import (
    CU_KA, classify_treatment, d_spacing, find_peaks, identify, smectite_expansion,
    two_theta_from_d,
)

PKG_ROOT = Path(__file__).resolve().parents[1]


class BraggTest(unittest.TestCase):
    def test_quartz(self):
        # 石英 (101) d = 3.34 Å
        self.assertAlmostEqual(d_spacing(two_theta_from_d(3.34)), 3.34, places=9)

    def test_round_trip(self):
        for d in (14.2, 10.0, 7.15, 4.26, 3.03):
            self.assertAlmostEqual(d_spacing(two_theta_from_d(d)), d, places=9)

    def test_invalid(self):
        for angle in (0.0, -1.0, 360.0, 400.0):
            with self.assertRaises(ValueError):
                d_spacing(angle)
        with self.assertRaises(ValueError):
            two_theta_from_d(0.5)
        with self.assertRaises(ValueError):
            d_spacing(10.0, wavelength=0.0)


def synthetic(positions_deg, heights, n=2000, lo=2.0, hi=40.0):
    x = np.linspace(lo, hi, n)
    y = np.zeros_like(x)
    for pos, h in zip(positions_deg, heights):
        y += h * np.exp(-0.5 * ((x - pos) / 0.08) ** 2)
    y += 0.01
    return x, y


class PeaksTest(unittest.TestCase):
    def test_finds_gaussian_peaks(self):
        x, y = synthetic([two_theta_from_d(10.0), two_theta_from_d(7.15), two_theta_from_d(3.34)],
                         [100, 60, 20])
        peaks = find_peaks(x, y)
        ds = sorted(p.d for p in peaks)
        self.assertEqual(len(peaks), 3)
        for got, want in zip(ds, [3.34, 7.15, 10.0]):
            self.assertAlmostEqual(got, want, delta=0.05)

    def test_prominence_filter(self):
        x, y = synthetic([10.0], [100])
        y = y + 2.0 * np.exp(-0.5 * ((x - 15.0) / 0.08) ** 2)  # 小鼓包
        peaks = find_peaks(x, y, min_prominence=0.1)
        self.assertEqual(len(peaks), 1)

    def test_equal_height_neighbours_do_not_inflate_prominence(self):
        peaks = find_peaks([0.0, 1.0, 2.0, 3.0, 4.0], [0.0, 10.0, 9.9, 10.0, 0.0],
                           min_prominence=0.005)
        self.assertEqual(len(peaks), 2)
        for p in peaks:
            self.assertAlmostEqual(p.prominence, 0.1)

    def test_plateau_keeps_full_prominence(self):
        peaks = find_peaks([0.0, 1.0, 2.0, 3.0], [0.0, 10.0, 10.0, 0.0])
        self.assertEqual(len(peaks), 1)
        self.assertAlmostEqual(peaks[0].prominence, 10.0)

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            find_peaks([1], [1])
        with self.assertRaises(ValueError):
            find_peaks([1.0, 2.0, 3.0], [1.0, float("nan"), 1.0])
        with self.assertRaises(ValueError):
            find_peaks([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], min_prominence=-0.1)


class IdentifyTest(unittest.TestCase):
    def test_matches_known_phases(self):
        got = identify([9.98, 7.14, 3.35])
        names = {m["mineral"] for m in got}
        self.assertIn("illite", names)
        self.assertIn("kaolinite", names)
        self.assertIn("quartz", names)

    def test_treatment_specific(self):
        self.assertTrue(any(m["mineral"] == "smectite" for m in identify([16.9], "glycol")))
        self.assertFalse(any(m["mineral"] == "smectite" for m in identify([16.9], "air")))

    def test_unknown_d(self):
        self.assertEqual(identify([6.0]), [])

    def test_bad_arguments(self):
        with self.assertRaises(ValueError):
            identify([10.0], "glycolated")
        with self.assertRaises(ValueError):
            identify([10.0], "air", tolerance=0.0)
        with self.assertRaises(ValueError):
            classify_treatment([10.0], tolerance=-0.01)


class ExpansionTest(unittest.TestCase):
    def test_smectite_expands(self):
        self.assertAlmostEqual(smectite_expansion([15.0, 10.0], [17.0, 10.0]), 2.0, places=6)

    def test_no_glycol_peak(self):
        self.assertIsNone(smectite_expansion([14.2], [14.2]))

    def test_chlorite_14_2_is_not_smectite(self):
        self.assertIsNone(smectite_expansion([14.2], [17.0]))

    def test_no_air_peak(self):
        self.assertIsNone(smectite_expansion([10.0], [10.0]))
        self.assertIsNone(smectite_expansion([15.0], []))

    def test_generator_input_to_classify(self):
        got = {r["mineral"]: r["confidence"]
               for r in classify_treatment((d for d in [15.0, 10.0]), [17.0])}
        self.assertEqual(got.get("smectite"), "medium")
        self.assertEqual(got.get("illite"), "medium")


class CliTest(unittest.TestCase):
    def test_cli_runs(self):
        x, y = synthetic([two_theta_from_d(10.0), two_theta_from_d(7.15)], [100, 50])
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "pattern.csv"
            with path.open("w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["two_theta", "intensity"])
                for a, b in zip(x, y):
                    w.writerow([f"{a:.4f}", f"{b:.4f}"])
            r = subprocess.run([sys.executable, "-m", "clay_xrd", str(path)],
                               capture_output=True, text=True,
                               env={"PYTHONPATH": str(PKG_ROOT / "src")}, timeout=60)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("illite", r.stdout)


    def test_cli_bad_input(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "bad.csv"
            path.write_text("wrong_col,intensity\n1,2\n", encoding="utf-8")
            r = subprocess.run([sys.executable, "-m", "clay_xrd", str(path)],
                               capture_output=True, text=True,
                               env={"PYTHONPATH": str(PKG_ROOT / "src")}, timeout=60)
        self.assertEqual(r.returncode, 2)
        self.assertIn("错误", r.stderr)
        self.assertNotIn("Traceback", r.stderr)


class SyntheticPatternTest(unittest.TestCase):
    def test_known_peaks_are_recovered(self):
        x = np.linspace(3.0, 35.0, 3201)
        targets = [15.0, 10.0, 7.15, 4.26, 3.34]  # smectite / illite / kaolinite / quartz
        y = np.full_like(x, 0.05)
        for d in targets:
            y += np.exp(-0.5 * ((x - two_theta_from_d(d)) / 0.08) ** 2)
        peaks = find_peaks(x, y, min_prominence=0.05)
        observed = [p.d for p in peaks]
        for d in targets:
            self.assertTrue(any(abs(o - d) <= 0.05 * d for o in observed),
                            f"missing d={d}: {observed}")
        minerals = {m["mineral"] for m in identify(observed, "air")}
        self.assertTrue({"smectite", "illite", "kaolinite", "quartz"} <= minerals)


class TreatmentTest(unittest.TestCase):
    @staticmethod
    def by_mineral(air, glycol=None, heated=None):
        return {r["mineral"]: r["confidence"]
                for r in classify_treatment(air, glycol, heated)}

    def test_smectite_expands_and_collapses(self):
        got = self.by_mineral([15.0, 10.0], [17.0, 10.0], [10.0])
        self.assertEqual(got.get("smectite"), "high")

    def test_kaolinite_collapses_on_heating(self):
        got = self.by_mineral([7.15, 10.0], [7.15, 10.0], [10.0])
        self.assertEqual(got.get("kaolinite"), "high")

    def test_chlorite_does_not_expand(self):
        got = self.by_mineral([14.2, 7.1], [14.2, 7.1])
        self.assertEqual(got.get("chlorite"), "medium")
        self.assertNotIn("smectite", got)

    def test_ambiguous_seven_angstrom(self):
        res = classify_treatment([7.15])
        self.assertEqual(res[0]["mineral"], "kaolinite/chlorite")
        self.assertEqual(res[0]["confidence"], "low")

    def test_non_clay_peaks(self):
        got = self.by_mineral([4.26, 3.34, 3.03, 3.19])
        self.assertTrue({"quartz", "calcite", "feldspar"} <= set(got))


class ExamplesTest(unittest.TestCase):
    def test_cli_three_treatments(self):
        root = PKG_ROOT / "examples"
        r = subprocess.run(
            [sys.executable, "-m", "clay_xrd", str(root / "air.csv"),
             "--glycol", str(root / "glycol.csv"), "--heated", str(root / "heated.csv")],
            capture_output=True, text=True,
            env={"PYTHONPATH": str(PKG_ROOT / "src")}, timeout=60)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("smectite", r.stdout)
        self.assertIn("high", r.stdout)


if __name__ == "__main__":
    unittest.main()
