"""Offline checks for FEROS observatory time and barycentric arrival time."""
import argparse
from pathlib import Path
import unittest

from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

import reduce_targets_parallel as parallel
from black_holes import (exposure_midpoint, feros_site, midpoint_correction,
                         record_midpoint, science_coordinates)


class BarycentricTests(unittest.TestCase):
    site = EarthLocation.from_geodetic(-70.73, -29.2567, 2347)

    def test_midpoint_across_leap_second(self):
        start = Time('2016-12-31T23:59:59', scale='utc')
        mid = exposure_midpoint({'MJD-OBS': start.mjd, 'EXPTIME': 6}, self.site)
        self.assertEqual(mid.utc.isot, '2017-01-01T00:00:01.000')

    def test_invalid_times(self):
        for bad in [{'TIMESYS': 'TT'}, {'EXPTIME': -1}, {'EXPTIME': 0},
                    {'EXPTIME': float('nan')}, {'MJD-OBS': float('inf')}]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                exposure_midpoint({'MJD-OBS': 57000, 'EXPTIME': 120, **bad}, self.site)
        with self.assertRaises(KeyError):
            exposure_midpoint({'EXPTIME': 120}, self.site)

    def test_separate_time_arguments(self):
        mid = exposure_midpoint({'MJD-OBS': 57000, 'EXPTIME': 1800}, self.site)
        target = SkyCoord(82, -25, unit='deg')
        with iers.conf.set_temp('auto_download', False):
            velocity, arrival = midpoint_correction(mid, 82, -25)
            t = Time(57000 + 900/86400, format='mjd', scale='utc', location=self.site)
            expected = target.radial_velocity_correction(obstime=t).to_value(u.km/u.s)
            bjd = t.tdb + t.light_travel_time(target, 'barycentric')
            wrong_time = t + t.light_travel_time(target, 'heliocentric')
            wrong = target.radial_velocity_correction(obstime=wrong_time).to_value(u.km/u.s)
        self.assertAlmostEqual(velocity, expected, places=8)
        self.assertGreater(abs(velocity-wrong), 1.e-4)
        self.assertEqual(arrival.scale, 'tdb')
        self.assertLess(abs((arrival-bjd).sec), 1.e-6)
        header = fits.Header()
        record_midpoint(header, mid, arrival, 'ESO-TARG')
        self.assertEqual(header['BERVTIME'], 'UTC-MID')
        self.assertEqual(header['BERVCOOR'], 'ESO-TARG')
        self.assertEqual(header['BERVSITE'], 'ESO-GEO')
        self.assertEqual(header['BERVMJD'], mid.utc.mjd)
        self.assertEqual(header['BJD_TDB'], bjd.jd)

    def test_feros_location(self):
        header = {'ESO TEL GEOLON': -70.7346, 'ESO TEL GEOLAT': -29.2543, 'ESO TEL GEOELEV': 2335}
        site = feros_site(header)
        self.assertAlmostEqual(site.lon.deg, -70.7346)
        self.assertAlmostEqual(site.lat.deg, -29.2543)
        self.assertAlmostEqual(site.height.value, 2335)
        with self.assertRaises(ValueError):
            feros_site({**header, 'ESO TEL GEOLON': 70.7346})

    def test_synthetic_barycorrpy_reference(self):
        # Synthetic observation, barycorrpy 0.4.4 with DE440s, zero motion and zmeas=0.
        # Allow 1 cm/s and 1 ms for ephemeris and offline IERS differences.
        header = {'MJD-OBS': 60863.25, 'EXPTIME': 1200.,
                  'ESO TEL GEOLON': -70.7346, 'ESO TEL GEOLAT': -29.2543, 'ESO TEL GEOELEV': 2335,
                  'RA': 188.71, 'DEC': -23.76, 'ESO TEL TARG EQUINOX': 2000.,
                  'ESO TEL TARG ALPHA': 123456., 'ESO TEL TARG DELTA': -234500.}
        # Final values from finals2000A.all for the two bracketing UTC days.
        table = iers.IERS({'MJD': [60863, 60864] * u.day,
                           'UT1_UTC': [0.0477786, 0.0490784] * u.s,
                           'PM_x': [0.171159, 0.173388] * u.arcsec,
                           'PM_y': [0.437828, 0.438077] * u.arcsec})
        with iers.conf.set_temp('auto_download', False), iers.earth_orientation_table.set(table):
            mid = exposure_midpoint(header, feros_site(header))
            ra, dec, source = science_coordinates(header, None)
            velocity, arrival = midpoint_correction(mid, ra, dec)
        self.assertEqual(source, 'ESO-TARG')
        self.assertAlmostEqual(velocity * 1000, -28106.7460777722, delta=0.01)
        self.assertAlmostEqual(arrival.jd, 2460863.7580287163, delta=0.001 / 86400)

    def test_target_over_pointing_and_reference_over_target(self):
        header = {'RA': 120.10, 'DEC': -29.24, 'ESO TEL TARG ALPHA': 80030.5,
                  'ESO TEL TARG DELTA': -291500., 'ESO TEL TARG EQUINOX': 2000.}
        ra, dec, source = science_coordinates(header, None)
        self.assertAlmostEqual(ra, 120.1270833333)
        self.assertAlmostEqual(dec, -29.25)
        self.assertEqual(source, 'ESO-TARG')
        self.assertEqual(science_coordinates(header, (0., 4.)), (0., 4., 'REFFILE'))
        header.update({'RA': 0., 'DEC': -0.5, 'ESO TEL TARG ALPHA': 235959.,
                       'ESO TEL TARG DELTA': -3000.})
        ra, dec, source = science_coordinates(header, None)
        self.assertAlmostEqual(ra, 359.9958333333)
        self.assertEqual(dec, -0.5)
        self.assertEqual(source, 'ESO-TARG')

    def test_bad_target_warns_and_marks_fallback(self):
        header = {'RA': 120., 'DEC': -29., 'ESO TEL TARG EQUINOX': 2000.,
                  'ESO TEL TARG DELTA': -290000.}
        for bad in [{}, {'ESO TEL TARG ALPHA': 81000.}, {'ESO TEL TARG ALPHA': 80060.},
                    {'ESO TEL TARG ALPHA': 80000., 'ESO TEL TARG EQUINOX': 1950.},
                    {'ESO TEL TARG ALPHA': float('nan')}]:
            with self.subTest(bad=bad), self.assertWarnsRegex(RuntimeWarning, 'pointing'):
                self.assertEqual(science_coordinates({**header, **bad}, None), (120., -29., 'POINTING'))

    def test_default_and_legacy_for_seed_and_workers(self):
        parser = argparse.ArgumentParser()
        parallel.add_detector_arguments(parser)
        flag = '--barycentric-midpoint'
        legacy = '--legacy-barycentric'
        for flags in ([], [flag], [legacy]):
            args = parser.parse_args(flags)
            self.assertEqual(args.barycentric_midpoint, legacy not in flags)
            for cache in (None, Path('calibration')):
                params = (Path('.'), Path('raw'), Path('out'), 'star', 1, cache)
                cmd = parallel.feros_command(*params, barycentric_midpoint=args.barycentric_midpoint)
                self.assertEqual(cmd.count(legacy), int(legacy in flags))
                self.assertNotIn(legacy, parallel.feros_command(*params))
