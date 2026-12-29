"""Small offline tests for FEROS detector, time and flat options."""
import argparse
import io
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

from astropy.io import fits
import numpy as np

import reduce_targets_parallel as parallel
import detector
import flat_field

ROOT = Path(__file__).resolve().parents[1]
sys.path.extend(str(ROOT / "utils" / d) for d in ("GLOBALutils", "CCF", "OptExtract"))
import ferosutils
import GLOBALutils


def frame(clock="R 60Kps High Gain"):
    return {"NAXIS1": 2148, "NAXIS2": 4096, "CDELT1": 1., "CDELT2": 1.,
            "ESO DET CHIP1 ID": "CCD-60", "ESO DET READ MODE": "normal",
            "ESO DET READ CLOCK": clock, "ESO DET WIN1 BINX": 1, "ESO DET WIN1 BINY": 1,
            "ESO DET OUTPUTS": 1, "ESO DET OUT1 RON": 2.6, "ESO DET OUT1 CONAD": .83,
            "ESO DET OUT1 GAIN": 1.20}


class DetectorTests(unittest.TestCase):
    def test_science_summary_time_conventions(self):
        primary = fits.PrimaryHDU()
        primary.header['MBJD'] = 57000.1
        primary.header['HIERARCH TEXP (s)'] = 900.
        snr = fits.ImageHDU(np.ones((11, 2101)), name='Signal-to-noise ratio')
        spectrum = fits.HDUList([primary, snr])
        for expected in [2457000.6, 2457000.6008]:
            if expected != 2457000.6:
                primary.header['BJD_TDB'] = expected
            row = ferosutils.summarise_extracted_spectrum(spectrum, 'star', 2400000.5, 1)
            self.assertEqual(primary.header['BJD_OUT'], expected)
            self.assertEqual(float(row.split()[1]), expected)

    def test_header_units_and_legacy(self):
        h = fits.Header()
        for key, value in frame().items():
            h[("HIERARCH " if key.startswith("ESO") else "")+key] = value
        self.assertEqual(ferosutils.get_RG(h), (5.1, 3.2))
        self.assertEqual(ferosutils.get_RG(h, True), (2.6, .83))
        self.assertEqual(detector.readout(h)["ESO DET OUT1 CONAD"], .83)
        for bad in (0., -1., np.nan, np.inf):
            other = frame()
            other["ESO DET OUT1 CONAD"] = bad
            with self.assertRaises(ValueError):
                detector.readout(other)

    def test_mixed_and_missing_metadata(self):
        with patch.object(fits, "getheader", side_effect=[frame(), frame("R 225Kps Low Gain")]):
            with self.assertRaisesRegex(ValueError, "READ CLOCK"):
                detector.check_readouts(["science", "bias"], 1)
        h = frame()
        del h["ESO DET OUT1 RON"]
        with patch.object(fits, "getheader", return_value=h):
            with self.assertRaisesRegex(ValueError, "RON"):
                detector.check_readouts(["star"], 1)

    def test_reject_out_of_range_before_install(self):
        with patch.object(detector.iers.IERS_A, "open") as table, \
                patch.object(fits, "getheader", return_value={"MJD-OBS": 60000., "EXPTIME": 30.}), \
                patch.object(detector.iers.earth_orientation_table, "set") as install:
            table.return_value.ut1_utc.return_value = (None, np.array([0, -2]))
            with self.assertRaisesRegex(ValueError, "cover"):
                detector.configure_iers(__file__, ["star"])
            install.assert_not_called()

    def test_cache_guards(self):
        # The existing repository has no detector marker. Never write into it.
        with self.assertRaisesRegex(ValueError, "Unmarked"):
            detector.prepare_detector(ROOT/"outputs", ROOT, frame(), False, [], header_readout=True)
        with patch.object(Path, "exists", return_value=True), patch.object(Path, "read_text", return_value="{}"):
            with self.assertRaisesRegex(ValueError, "Incompatible"):
                detector.prepare_detector(ROOT, ROOT, None, False, [], header_readout=False)

    def test_forwarding(self):
        parser = argparse.ArgumentParser()
        detector.add_detector_arguments(parser)
        flags = ["--header-readout", "--saturation-aware-flats", "--iers-file", "table.all"]
        for directory in (ROOT, None):
            args = (ROOT, ROOT, ROOT, "target", 1, directory)
            self.assertNotIn("--header-readout", parallel.feros_command(*args))
            command = parallel.feros_command(*args, **vars(parser.parse_args(flags)))
            for flag in flags:
                self.assertIn(flag, command)


class FlatTests(unittest.TestCase):
    def test_bright_short_exposure_and_missing_data(self):
        # Nominal time ratio 2, actual illumination ratio 1.5.
        short = np.full((96, 98), 8000.)
        long = np.full_like(short, 12000.)
        short[0, 1:4] = [45000, 65535, 41000]
        long[0, 1:4] = [65535, 65535, 60000]
        def prepare(raw, bad):
            return raw[:, 1:-1]
        pairs = [(short, {"EXPTIME": 4.}), (long, {"EXPTIME": 8.})]
        with patch.object(fits, "getdata", side_effect=pairs):
            master, counts, records = flat_field.combine(["short", "long"], np.zeros((96, 96)), prepare)
        self.assertEqual(records[0][4], 1.5)
        np.testing.assert_array_equal(counts[0, :4], [1, 0, 1, 2])
        np.testing.assert_array_equal(master[0, [0, 2, 3]], [67500, 61500, 12000])
        self.assertTrue(np.all(np.isfinite(master)))
        f = io.BytesIO()
        flat_field.flat_product(master, counts, records).writeto(f)
        f.seek(0)
        with fits.open(f) as hd:
            np.testing.assert_array_equal(hd["FLAT_N"].data, counts)
            self.assertEqual(hd[0].header["FLATBAD"], 1)
            self.assertEqual(hd["FLAT_INPUTS"].data["CLIPPED"].tolist(), [1, 2])

    def test_no_overlap(self):
        raw = np.full((96, 98), 65535.)
        with patch.object(fits, "getdata", return_value=(raw, {"EXPTIME": 10.})):
            with self.assertRaisesRegex(ValueError, "Too few"):
                flat_field.combine(["saturated"], np.zeros((96, 96)), lambda d, bad: d[:, 1:-1])

    def test_bad_peak_does_not_set_blaze_scale(self):
        extracted = np.ones((2, 3, 1500))
        extracted[:, 1, 200:1300] = 900.
        bad = np.zeros((2, 1500), bool)
        bad[0, 200:1300] = True
        bad[1] = True
        result = flat_field.normalise(extracted, bad)
        self.assertEqual(result[0, 1, 100], 1.)
        self.assertEqual(result[0, 1, 800], 0.)
        self.assertFalse(result[1].any())
        self.assertTrue(np.isfinite(result).all())

    def test_trace_orientation(self):
        counts = np.ones((9, 20))
        counts[3, 5] = 0
        mask = flat_field.aperture_mask(counts, [[0, 6], [0, 12]], 2)
        self.assertEqual(np.argwhere(mask).tolist(), [[0, 3]])

    def test_no_interpolated_weight_across_gap(self):
        spec = np.ones((11, 2, 5))
        spec[0] = 3900. + np.arange(5)*.06
        spec[5, 0] = 4.
        spec[8] = 20.
        mask = np.zeros((2, 5), bool)
        mask[0, 2] = True
        with np.errstate(invalid="ignore"):
            grid, _, weight, merged = GLOBALutils.join_orders(spec, flat_bad=mask)
        self.assertEqual(merged[2], 1.)
        self.assertEqual(merged[3], 1.)
        self.assertEqual(merged[4], 1.)
        self.assertEqual(weight[3], 400.)
        self.assertGreater(weight[0], 400.)
