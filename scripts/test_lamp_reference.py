"""Run with uv run python scripts/test_lamp_reference.py. No FEROS data required."""
import argparse
from pathlib import Path
import unittest

import numpy as np

import reduce_targets_parallel as parallel
from lamp_reference import fibre_rms, select_reference


class LampReferenceTests(unittest.TestCase):
    def setUp(self):
        self.names = [f"/night/FEROS.2024-01-01T10:0{i}:00.123.fits" for i in range(7)]
        self.rms = dict.fromkeys(self.names, (80., 82.))
        # Deliberately different from time order.
        self.shifts = {"names": np.array(self.names[::-1]), "vals": np.array([4, 1, 2, 0, 3, 5, 6.])}

    def choose(self, **kwargs):
        return select_reference(self.names, self.rms, self.shifts, 90, **kwargs)

    def test_quality_keeps_previous_winner_when_good(self):
        self.assertEqual(self.choose(), 3)
        self.assertEqual(self.choose(check=True), 3)

    def test_either_fibre_can_disqualify_a_lamp(self):
        self.rms[self.names[3]] = (90., 89.)
        self.rms[self.names[5]] = (70., 120.)
        self.assertEqual(self.choose(check=True), 4)
        self.assertEqual(self.choose(), 3)
        np.testing.assert_array_equal(self.shifts["vals"], [4, 1, 2, 0, 3, 5, 6])

    def test_unranked_night_uses_first_eligible(self):
        self.names = self.names[:6]
        self.shifts = {}
        self.rms[self.names[0]] = (110., 20.)
        self.assertEqual(self.choose(), 0)
        self.assertEqual(self.choose(check=True), 1)

    def test_no_eligible_lamp(self):
        self.rms = dict.fromkeys(self.names, (np.inf, 80.))
        with self.assertRaisesRegex(ValueError, "No lamp"):
            self.choose(check=True)
        with self.assertWarnsRegex(RuntimeWarning, "No lamp"):
            self.assertEqual(self.choose(), 3)
        with self.assertRaisesRegex(ValueError, "No matching"):
            select_reference([], {}, {}, 90, check=True)

    def test_manual_reference_is_exact_and_respects_check(self):
        path = Path(self.names[2])
        for requested in (path.name, path.stem):
            self.assertEqual(self.choose(requested=requested, check=True), 2)
        for requested in (str(path), "FEROS.2024", "missing.fits"):
            with self.assertRaisesRegex(ValueError, "Expected one"):
                self.choose(requested=requested)
        self.rms[self.names[2]] = (110., 40.)
        with self.assertWarnsRegex(RuntimeWarning, "fails"):
            self.assertEqual(self.choose(requested=path.name), 2)
        with self.assertRaisesRegex(ValueError, "fails"):
            self.choose(check=True, requested=path.name)

    def test_unusable_scores_do_not_win(self):
        self.shifts["vals"][3] = np.nan
        self.assertEqual(self.choose(check=True), 5)
        self.shifts["vals"][:] = np.inf
        with self.assertRaisesRegex(ValueError, "finite"):
            self.choose(check=True)

    def test_old_scalar_is_ignored_and_invalid_residuals_fail(self):
        fit = dict(G_res=[-0.001, 0.001], G_wav=[5000., 5000.], rms_ms=999.,
                   G_res_co=[-0.002, 0.002], G_wav_co=[5000., 5000.], rms_ms_co=20.)
        np.testing.assert_allclose(fibre_rms(fit), [59.9584916, 119.9169832])
        for invalid in ([], [0.], [1., np.nan], [1., 0.], [1., 2., 3.]):
            self.assertTrue(np.isinf(fibre_rms(dict(fit, G_wav=invalid))[0]))
        self.assertEqual(fibre_rms({}), (np.inf, np.inf))

    def test_both_options_reach_seed_and_target_workers(self):
        parser = argparse.ArgumentParser()
        parallel.add_reference_arguments(parser)
        flags = ["--check-lamp-quality", "--reference-lamp", Path(self.names[0]).stem]
        root = Path.cwd()
        for directory in (None, root / "calibration"):
            command = parallel.feros_command(root, root, root, "test", 1, directory,
                                             **vars(parser.parse_args(flags)))
            self.assertEqual(command[-3:], flags)
            default = parallel.feros_command(root, root, root, "test", 1, directory)
            self.assertEqual(default, command[:-3])


if __name__ == "__main__":
    unittest.main()
