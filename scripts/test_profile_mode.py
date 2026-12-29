"""Check profile mode forwarding and separation without writing project data."""
import argparse
from pathlib import Path
import unittest
from unittest.mock import MagicMock, mock_open

import reduce_targets_parallel as parallel
from profile_mode import MARKER, SCALED, _check_directory


class ProfileModeTests(unittest.TestCase):
    def test_seed_and_target_flags(self):
        parser = argparse.ArgumentParser()
        parallel.add_profile_argument(parser)
        parallel.add_reference_arguments(parser)
        flags = ["--scale-profile-columns", "--check-lamp-quality"]
        for directory in (None, Path.cwd() / "calibration"):
            args = (Path.cwd(), Path.cwd(), Path.cwd(), "star", 1, directory)
            self.assertNotIn(flags[0], parallel.feros_command(*args))
            command = parallel.feros_command(*args, **vars(parser.parse_args(flags)))
            self.assertEqual(command[-2:], flags)
        self.assertIn(MARKER, parallel.CALIBRATION_PATTERNS)

    def setUp(self):
        self.directory = MagicMock()
        self.marker = self.directory / MARKER
        self.marker.is_file.return_value = False
        self.marker.open = mock_open()
        self.directory.glob.side_effect = lambda pattern: iter(())

    def check(self, scaled, external=False):
        _check_directory(self.directory, scaled, external=external)

    def test_only_new_scaled_output_is_marked(self):
        self.check(False)
        self.marker.open.assert_not_called()
        self.check(True)
        self.marker.open.assert_called_once_with("x")
        self.marker.open().write.assert_called_once_with(SCALED + "\n")

    def test_external_calibration_is_read_only(self):
        self.check(False, external=True)
        with self.assertRaises(ValueError):
            self.check(True, external=True)
        self.marker.open.assert_not_called()

    def test_stale_outputs(self):
        for kind in ("P*.fits", "S_flat*.fits", "*.spec.*.fits.S", "*.wavsolpars.pkl", "shifts.pkl", "proc/*_sp.fits"):
            self.directory.glob.side_effect = lambda pattern: iter([Path("saved")] if pattern == kind else [])
            with self.assertRaises(ValueError):
                self.check(True)
        self.marker.open.assert_not_called()

    def test_marked_outputs(self):
        self.marker.is_file.return_value = True
        self.marker.read_text.return_value = SCALED + "\n"
        self.check(True, external=True)
        with self.assertRaises(ValueError):
            self.check(False)
        self.marker.read_text.return_value = "unknown"
        with self.assertRaises(ValueError):
            self.check(True)
        self.marker.open.assert_not_called()


if __name__ == "__main__":
    unittest.main()
