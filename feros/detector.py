"""Opt-in FEROS detector setup, calibration provenance and offline timing."""
import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.utils import iers


MARKER = "detector_setup.json"
FLAT_MODE = "scaled-masked-v1"


def add_detector_arguments(parser):
    parser.add_argument("--header-readout", action="store_true",
                        help="Validate the detector configuration and use FITS OUT1 CONAD and RON.")
    parser.add_argument("--iers-file", type=Path,
                        help="Local IERS-A finals2000A.all for reproducible offline timing.")
    timing = parser.add_mutually_exclusive_group()
    timing.add_argument("--barycentric-midpoint", action="store_true", default=True,
                        help="Use UTC midpoint, target coordinates and ESO site, and report BJD(TDB) (default).")
    timing.add_argument("--legacy-barycentric", dest="barycentric_midpoint", action="store_false",
                        help="Reproduce the old heliocentric time, pointing and La Silla site convention.")
    parser.add_argument("--saturation-aware-flats", action="store_true",
                        help="Experimental: scale individual flats, reject clipped pixels and flag lost coverage.")


def readout(header):
    """CONAD converts ADU to electrons. ESO's GAIN card uses the opposite units."""
    fields = ("NAXIS1", "NAXIS2", "CDELT1", "CDELT2", "ESO DET CHIP1 ID",
              "ESO DET READ MODE", "ESO DET READ CLOCK", "ESO DET WIN1 BINX",
              "ESO DET WIN1 BINY", "ESO DET OUT1 CONAD", "ESO DET OUT1 RON")
    result = {key: header[key] for key in fields}
    if header["ESO DET OUTPUTS"] != 1:
        raise ValueError("Expected one FEROS detector output")
    for key, value in result.items():
        if isinstance(value, str) and key in fields[4:7]:
            if value.strip():
                continue
        elif key not in fields[4:7] and np.isfinite(float(value)) and float(value) > 0:
            continue
        raise ValueError(f"Invalid {key} value {value!r}")
    return result


def check_readouts(paths, binning):
    setup = None
    for path in paths:
        try:
            current = readout(fits.getheader(path))
        except (KeyError, ValueError, TypeError) as exc:
            raise ValueError(f"Cannot determine detector settings for {path}. {exc}") from exc
        if setup is None:
            setup = current
        differences = [k for k in current if current[k] != setup[k]]
        if differences:
            raise ValueError(f"Mixed detector settings in {path}. Check {', '.join(differences)}")
    if setup is None or any(setup["ESO DET WIN1 BIN"+axis] != binning for axis in "XY"):
        raise ValueError("Missing frames or detector binning differs from -binning")
    return setup


def prepare_detector(output, calibration, setup, flat_mode, calibrations, *, header_readout):
    """Fail closed on incompatible or unmarked detector products, including target caches."""
    output, calibration = Path(output), Path(calibration)
    expected = None
    if setup is not None or flat_mode:
        expected = dict(readout=setup, header_readout=header_readout, flat=FLAT_MODE if flat_mode else "legacy",
                        inputs=sorted(Path(f).name for f in calibrations))
    external = calibration.resolve() != output.resolve()
    for folder in ([calibration, output] if external else [output]):
        marker = folder / MARKER
        if marker.exists():
            if expected is None or json.loads(marker.read_text()) != expected:
                raise ValueError(f"Incompatible detector or flat settings in {folder}. Use a fresh directory.")
        elif expected is not None:
            patterns = ("MasterBias.fits", "Flat.fits", "trace.pkl", "P*.fits", "S_flat*.fits",
                        "*.spec.*.fits.S", "*.wavsolpars.pkl", "shifts.pkl", "proc/*_sp.fits")
            if folder != output or any(next(folder.glob(p), None) for p in patterns):
                raise ValueError(f"Unmarked detector products in {folder}. Use a fresh directory.")
            with marker.open("x") as stream:
                json.dump(expected, stream, indent=2, sort_keys=True)
                stream.write("\n")


def configure_iers(path, science):
    """Use a named local table only within its actual Earth orientation coverage."""
    path = Path(path).resolve(strict=True)
    table = iers.IERS_A.open(str(path))
    dates = []
    for frame in science:
        header = fits.getheader(frame)
        start = float(header["MJD-OBS"])
        dates.extend([start, start + float(header["EXPTIME"])/86400.])
    if dates:
        jd = np.asarray(dates) + 2400000.5
        if not np.all(np.isfinite(jd)):
            raise ValueError("Non-finite science observation time")
        for lookup in (table.ut1_utc, table.pm_xy):
            *values, status = lookup(jd, return_status=True)
            if np.any(status < 0) or not np.isfinite([v.value for v in values]).all():
                raise ValueError(f"IERS table {path} does not cover all science observations")
    iers.conf.auto_download = False
    iers.earth_orientation_table.set(table)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    print("Local IERS-A", path, digest, "predictions from MJD", table.meta.get("predictive_mjd"))
    return digest
