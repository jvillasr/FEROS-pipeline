"""Time, site and line of sight for FEROS science spectra."""
import math
import warnings


def feros_site(header):
    """Use the MPG/ESO 2.2-m location recorded in each FEROS exposure."""
    from astropy.coordinates import EarthLocation

    lon, lat, height = (float(header['ESO TEL GEO' + key]) for key in ('LON', 'LAT', 'ELEV'))
    # Guard against swapped axes, wrong signs and placeholder observatory values.
    if not (abs(lon + 70.7346) < 0.02 and abs(lat + 29.2543) < 0.02 and abs(height - 2335) < 100):
        raise ValueError('Invalid FEROS telescope location in ESO TEL GEO headers')
    return EarthLocation.from_geodetic(lon, lat, height)


def _unpack_angle(value, hours=False):
    """Decode ESO HHMMSS.s or signed DDMMSS.s without losing the sign at zero."""
    value = float(value)
    major, rest = divmod(abs(value), 10000)
    minutes, seconds = divmod(rest, 100)
    if not math.isfinite(value) or minutes >= 60 or seconds >= 60:
        raise ValueError('Invalid sexagesimal coordinate')
    angle = math.copysign(major + minutes / 60 + seconds / 3600, value)
    if (hours and not 0 <= angle < 24) or (not hours and abs(angle) > 90):
        raise ValueError('Target coordinate out of range')
    return angle * 15 if hours else angle


def science_coordinates(header, reference):
    """Prefer a supplied reference, then the requested target over the pointing."""
    from astropy.coordinates import SkyCoord

    if reference is not None:
        ra, dec = map(float, reference)
        if not (0 <= ra < 360 and -90 <= dec <= 90):
            raise ValueError('Invalid reference coordinates')
        return ra, dec, 'REFFILE'
    pointing = SkyCoord(float(header['RA']), float(header['DEC']), unit='deg')
    try:
        if float(header['ESO TEL TARG EQUINOX']) != 2000:
            raise ValueError('Expected J2000 target coordinates')
        ra = _unpack_angle(header['ESO TEL TARG ALPHA'], hours=True)
        dec = _unpack_angle(header['ESO TEL TARG DELTA'])
        # ESO reports typical FEROS pointing errors up to two arcminutes.
        # Larger offsets may indicate acquisition on a different star.
        if (ra == dec == 0) or pointing.separation(SkyCoord(ra, dec, unit='deg')).arcmin > 2:
            raise ValueError('Empty target or offset exceeds two arcminutes')
    except (KeyError, ValueError, TypeError) as exc:
        warnings.warn(f'Using FEROS pointing for {header.get("OBJECT", "unknown")}. '
                      f'Check target coordinates before RV use. {exc}', RuntimeWarning)
        return pointing.ra.deg, pointing.dec.deg, 'POINTING'
    return ra, dec, 'ESO-TARG'


def exposure_midpoint(header, location):
    """Return the time at the telescope, before any light travel correction."""
    from astropy.time import Time, TimeDelta

    if str(header.get('TIMESYS', 'UTC')).strip().upper() != 'UTC':
        raise ValueError('Expected UTC for FEROS MJD-OBS')
    start = float(header['MJD-OBS'])
    duration = float(header['EXPTIME'])
    if not math.isfinite(start) or not math.isfinite(duration) or duration <= 0:
        raise ValueError('Expected finite MJD-OBS and positive finite EXPTIME')
    return Time(start, format='mjd', scale='utc', location=location) + TimeDelta(duration / 2, format='sec')


def midpoint_correction(midpoint, ra, dec):
    """Return optical barycentric correction in km/s and arrival time as BJD(TDB)."""
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    target = SkyCoord(ra, dec, unit=u.deg, frame='icrs')
    velocity = target.radial_velocity_correction(kind='barycentric', obstime=midpoint)
    arrival = midpoint.tdb + midpoint.light_travel_time(target, kind='barycentric')
    return velocity.to_value(u.km / u.s), arrival


def record_midpoint(header, midpoint, arrival, source):
    """Identify the time convention on new science products."""
    header['BERVTIME'] = ('UTC-MID', 'Velocity evaluated at mid-exposure at telescope')
    header['BERVMJD'] = (midpoint.utc.mjd, 'UTC MJD at telescope used for velocity')
    header['BERVCOOR'] = (source, 'Source of RA BARY and DEC BARY')
    header['BERVSITE'] = ('ESO-GEO', 'Site from ESO TEL GEO cards')
    header['BJD_TDB'] = (arrival.tdb.jd, 'Barycentric mid-exposure JD (TDB)')


def calculate_barycenter_correction_kms(ra, dec, jd, site = 'keck'):
    """Legacy helper. Interpret the supplied Julian date as UTC at the site."""
    from astropy.time import Time
    from astropy import units as u
    from astropy.coordinates import SkyCoord, EarthLocation
    
    loc = EarthLocation.of_site(site)

    sc = SkyCoord(ra=ra*u.deg, dec=dec*u.deg)
    barycorr = sc.radial_velocity_correction(obstime= Time(jd, format = 'jd'), location=loc) 
    return barycorr.to(u.km/u.s).value


def heliocentric_correction(mjd_utc, ra, dec, site = 'Lick Observatory'):
    '''
    convert timestamps from mjd utc to HJD
    '''
    from astropy.time import Time
    from astropy import units as u
    from astropy.coordinates import SkyCoord, EarthLocation
    jd_utc = mjd_utc + 2400000.5
    
    loc = EarthLocation.of_site(site)
    time_inp = Time(jd_utc, format='jd', scale='utc', location=loc)

    target = SkyCoord(ra, dec, unit=(u.deg, u.deg), frame='icrs')
    ltt_helio = time_inp.light_travel_time(target, 'heliocentric')
    hjd_utc = jd_utc + ltt_helio
    
    return hjd_utc.value 
