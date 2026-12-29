"""Checks for experimental line fitting, independently of the global solver."""
import argparse
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy.special import ndtr

import reduce_targets_parallel as parallel
from lamp_reference import CONSTRAINED_FIT, DIRECT_SOLVER, check_wavelength_solver

ROOT = Path(__file__).resolve().parents[1]
sys.path.extend(str(ROOT / "utils" / folder) for folder in ("GLOBALutils", "CCF", "OptExtract"))
import GLOBALutils as gu


class GaussianTests(unittest.TestCase):
    def fit(self, centres, predictions, areas, width=.93, masked=False):
        x = np.arange(3676., 3689.)
        y = sum(area * (ndtr((x-mu+.5)/width) - ndtr((x-mu-.5)/width))
                for area, mu in zip(areas, centres))
        weight = np.ones_like(y)
        if masked:
            weight[2], y[2] = 0., np.nan
        return gu.constrained_gaussian_fit(x, y, weight, predictions)

    def test_isolated(self):
        for masked in (False, True):
            fit = self.fit([3679.858], [3680.45], [296.], masked=masked)
            np.testing.assert_allclose(fit, [296., 3679.858, .93], rtol=0, atol=1e-7)

    def test_blend(self):
        fit = self.fit([3680.1, 3682.6], [3680., 3683.], [320., 55.])
        np.testing.assert_allclose(fit, [320., 3680.1, .93, 55., 3682.6, .93], rtol=0, atol=1e-6)

    def test_bad_profiles(self):
        self.assertIsNone(self.fit([3680.], [3680.], [0.]))
        self.assertIsNone(self.fit([3680.], [3680.], [100.], width=3.5))
        self.assertIsNone(self.fit([3680.], [3680., 3680.], [100.]))
        self.assertIsNone(self.fit([3685.], [3681.], [200.]))
        self.assertIsNone(gu.constrained_gaussian_fit(np.arange(9), np.ones(9), np.zeros(9), [4.]))
        with patch.object(gu.optimize, "least_squares") as solver:
            solver.return_value.success = False
            self.assertIsNone(self.fit([3680.], [3680.], [100.]))

    def test_cache(self):
        for direct in (True, False):
            old = {"wavelength_solver": DIRECT_SOLVER} if direct else {}
            new = dict(old, line_fit=CONSTRAINED_FIT)
            check_wavelength_solver(new, direct, "arc", True)
            check_wavelength_solver(old, direct, "arc")
            for model, option in ((old, True), (new, False), (dict(new, line_fit="unknown"), True)):
                with self.assertRaisesRegex(ValueError, "line fit"):
                    check_wavelength_solver(model, direct, "arc", option)

    def test_forwarding(self):
        parser = argparse.ArgumentParser()
        parallel.add_reference_arguments(parser)
        flag = "--constrained-gaussian-fit"
        for directory in (None, ROOT):
            pos = (ROOT, ROOT, ROOT, "target", 1, directory)
            self.assertNotIn(flag, parallel.feros_command(*pos))
            opts = vars(parser.parse_args([flag]))
            self.assertIn(flag, parallel.feros_command(*pos, **opts))
