"""Regression checks for the optional FEROS global wavelength solver."""
import argparse
import contextlib
import io
from pathlib import Path
import sys
import unittest

import numpy as np

import reduce_targets_parallel as parallel
from lamp_reference import DIRECT_SOLVER, check_wavelength_solver

ROOT = Path(__file__).resolve().parents[1]
sys.path.extend(str(ROOT / "utils" / folder) for folder in ("GLOBALutils", "CCF", "OptExtract"))
import GLOBALutils as gu


class DirectWavelengthTests(unittest.TestCase):
    def setUp(self):
        self.x = np.tile(np.linspace(80., 4000., 12), 25)
        self.o = np.repeat(np.arange(8., 33.), 12)
        self.w = np.linspace(.1, 1., len(self.x))
        self.p = np.arange(33, dtype=float) + 1
        self.p[0] = 220000.
        self.options = dict(order0=26, ntotal=25, npix=4096, Cheby=True, Inv=True,
                            nx=5, nm=7, minlines=200, maxrms=90, direct=True)
        self.y = self.evaluate(self.p)

    def evaluate(self, p):
        m = self.o + 26
        terms = gu.Calculate_chebs(self.x, m, order0=26, ntotal=25, npix=4096,
                                   Inverse=True, nx=5, nm=7)
        return gu.Joint_Polynomial_Cheby(p, terms, 5, 7) / m

    def fit(self, y):
        with contextlib.redirect_stdout(io.StringIO()):
            return gu.Fit_Global_Wav_Solution(self.x, y, self.o, self.w,
                                              np.zeros_like(self.p), **self.options)

    def test_outlier_removed_and_model_recovered(self):
        y = self.y.copy()
        y[117] += 1
        p, x, o, wavelengths, kept, rms, residual = self.fit(y)
        self.assertEqual(kept, [i for i in range(len(y)) if i != 117])
        for result, original in ((x, self.x), (o, self.o), (wavelengths, y)):
            np.testing.assert_array_equal(result, original[kept])
        np.testing.assert_allclose(self.evaluate(p), self.y, rtol=0, atol=1e-8)
        np.testing.assert_allclose(residual, 0, atol=1e-8)
        self.assertLess(rms, .001)

    def test_weighted_fit_returns_unweighted_residuals(self):
        self.options["minlines"] = len(self.x) + 1
        y = self.y + np.sin(self.x) * .002
        p, _, _, _, _, rms, residual = self.fit(y)
        design = np.column_stack([self.evaluate(e) for e in np.eye(len(p))])
        expected = np.linalg.lstsq(design * self.w[:, None], y * self.w, rcond=None)[0]
        np.testing.assert_allclose(self.evaluate(p), self.evaluate(expected), rtol=0, atol=1e-8)
        np.testing.assert_allclose(residual, self.evaluate(p) - y, rtol=0, atol=1e-8)
        self.assertAlmostEqual(rms, np.std(299792458. * residual / y), places=8)

    def test_bad_inputs(self):
        self.w[:] = 0
        with self.assertRaisesRegex(ValueError, "rank"):
            self.fit(self.y)
        self.w[0] = np.nan
        with self.assertRaisesRegex(ValueError, "Non-finite"):
            self.fit(self.y)
        self.options["Cheby"] = False
        with self.assertRaisesRegex(ValueError, "Chebyshev"):
            self.fit(self.y)

    def test_cache_identity(self):
        direct = {"wavelength_solver": DIRECT_SOLVER}
        check_wavelength_solver({}, False, "old")
        check_wavelength_solver(direct, True, "new")
        for model, flag in (({}, True), (direct, False), ({"wavelength_solver": "unknown"}, True)):
            with self.assertRaises(ValueError):
                check_wavelength_solver(model, flag, "cache")

    def test_command_forwarding(self):
        parser = argparse.ArgumentParser()
        parallel.add_reference_arguments(parser)
        flag = "--direct-wavelength-fit"
        for directory in (None, ROOT):
            pos = (ROOT, ROOT, ROOT, "target", 1, directory)
            self.assertNotIn(flag, parallel.feros_command(*pos))
            opts = vars(parser.parse_args([flag]))
            self.assertIn(flag, parallel.feros_command(*pos, **opts))


if __name__ == "__main__":
    unittest.main()
