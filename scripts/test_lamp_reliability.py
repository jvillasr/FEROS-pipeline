"""Regression checks for the opt-in FEROS reliability reports."""
import argparse
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy.special import ndtr

import reduce_targets_parallel as parallel

ROOT = Path(__file__).resolve().parents[1]
sys.path.extend(str(ROOT / "utils" / folder) for folder in ("GLOBALutils", "CCF", "OptExtract"))
import lamp_reliability as qa


class ReliabilityTests(unittest.TestCase):
    def test_reference_excluded_and_missing_evidence(self):
        coeff = np.zeros(33)
        coeff[:2] = 220000, 3000
        sol = dict(p1=coeff, G_ord=np.array([9, 9]), G_wav=np.array([6398., 6399.]),
                   G_res=np.zeros(2), G_wav_co=np.ones(2)*6500, G_res_co=np.zeros(2))
        names = ["a/FEROS.01.fits", "b/FEROS.01.fits"]
        with patch.object(qa, "load_solution", return_value=sol) as loader, \
                patch.object(qa, "write_report", side_effect=lambda path, report, tables: report):
            report = qa.check_night(names, names[0], ROOT, ROOT, [100]*25, 90, qa.GEOMETRY)
            self.assertEqual(report["other_lamps"], 0)
            self.assertEqual(report["status"], "insufficient")
            report = qa.check_night(names, names[0], ROOT, ROOT, [], 90, (2,))
            self.assertEqual(report["status"], "unsupported_geometry")
            loader.assert_called_once_with(ROOT, "FEROS.01")

    def test_flag_is_optional(self):
        parser = argparse.ArgumentParser()
        parallel.add_reference_arguments(parser)
        flag = "--check-lamp-reliability"
        args = (ROOT, ROOT, ROOT, "target", 1)
        self.assertNotIn(flag, parallel.feros_command(*args))
        self.assertIn(flag, parallel.feros_command(*args, **vars(parser.parse_args([flag]))))

    def test_profile_and_masks(self):
        x = np.arange(60)
        def peak(mu):
            return ndtr(x-mu+.5)-ndtr(x-mu-.5)
        flux = 1000*peak(32.3) + 600*peak(28.1) + 23.
        self.assertAlmostEqual(qa.profile_centre(flux, np.ones(60), 32., -4.), 32.3, places=5)
        self.assertIsNone(qa.profile_centre(flux, np.zeros(60), 32.))
        self.assertIsNone(qa.profile_centre(flux, np.ones(60), 1.))
        self.assertIsNone(qa.profile_centre(.01*peak(32.), np.ones(60), 32.))

    def test_disjoint_exposures_and_sparse_support(self):
        samples = {i: {(8 if i < 6 else 9, 6547.): 500.} for i in range(12)}
        lines, pairs = qa.line_checks(samples, {(8, 6548.)}, "catalogue")
        self.assertEqual(pairs[0]["n"], 0)
        self.assertEqual(pairs[0]["status"], "insufficient")
        self.assertEqual(next(r for r in lines if r["retained"])["status"], "insufficient+rare")
        self.assertEqual(qa.statistics([400.]*4)["status"], "insufficient")
        self.assertEqual(qa.statistics([-500., -400., 0., 500., 600.])["status"], "unstable")

    def test_distinct_transitions_and_signed_offsets(self):
        samples = {i: {(9, 6398.): i, (10, 6398.): 400+i} for i in range(10)}
        def check(status):
            _, pairs = qa.line_checks(samples, set(), "catalogue")
            self.assertEqual(qa.region_checks(pairs)[0]["status"], status)
            self.assertEqual(next(p for p in pairs if p["wave_A"] == 6398.)["median_ms"], 400)
        check("insufficient")
        for i, sample in samples.items():
            sample.update({(9, 6396.): i, (10, 6396.): 320+i})
        check("disagreement")
        for sample in samples.values():
            for wave in (6391., 6392., 6393.):
                sample.update({(9, wave): 0., (10, wave): 20.})
        check("unconfirmed")
        for i, sample in samples.items():
            sample[10, 6396.] = i-320.
        check("conflicting")

    def test_drift_and_duplicate_line(self):
        grid = np.tile(4000. + .04*qa.COLUMNS, (33, 1))
        x = np.arange(101., 161.)
        trace = np.repeat([11, 12, 13], 20)
        wave = (4000.+.04*x)/(1+375./qa.C)
        sol = dict(All_Pixel_Centers=np.r_[x, x[0]], All_Wavelengths=np.r_[wave, wave[0]],
                   All_Orders=np.r_[trace, trace[0]])
        drift, data = qa.catalogue(sol, grid, np.full(25, 100))
        self.assertAlmostEqual(drift, 375., places=5)
        self.assertEqual(len(data), 59)
        self.assertLess(max(map(abs, data.values())), 1.e-5)

    def test_maps_remove_common_shift_and_require_both_fibres(self):
        coeff = np.zeros(33)
        coeff[:2] = 220000, 3000
        grids = np.zeros((33, 4096))
        for t in range(8, 33):
            grids[t] = qa.evaluate(coeff, qa.COLUMNS, np.full(4096, t))
        starts = np.full(25, 100)
        maps, _ = qa.map_checks(coeff, [coeff*1.00001]*5, grids, starts)
        self.assertLess(max(abs(r["median_ms"]) for r in maps), 1.e-5)
        sol = dict(p1=coeff, G_ord=np.array([9, 9]), G_wav=np.array([6398., 6399.]),
                   G_res=np.zeros(2), G_wav_co=np.ones(2)*6500, G_res_co=np.array([-.02, .02]))
        with patch.object(qa, "load_solution", return_value=sol):
            result, tables = qa.assess(sol, ["a", "a"], ROOT, starts, 90)
        self.assertEqual(result["other_lamps"], 1)
        self.assertEqual(result["eligible_maps"], 0)
        self.assertEqual(result["map_support"], "insufficient")
        self.assertEqual(tables["maps"][0]["status"], "insufficient")
        self.assertEqual(result["lamp_issues"], 1)
