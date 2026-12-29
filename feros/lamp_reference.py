"""Select one FEROS wavelength reference for a night, before processing science."""
from pathlib import Path
import warnings

import numpy as np

DIRECT_SOLVER = "direct-chebyshev-v1"
CONSTRAINED_FIT = "bounded-gaussian-v1"


def check_wavelength_solver(product, direct, path, constrained=False):
    """Legacy lamp solutions and rankings predate the solver field."""
    if product.get("wavelength_solver", "legacy") != (DIRECT_SOLVER if direct else "legacy"):
        raise ValueError(f"Incompatible wavelength solver in {path}. Use a separate calibration directory.")
    if product.get("line_fit", "legacy") != (CONSTRAINED_FIT if constrained else "legacy"):
        raise ValueError(f"Incompatible line fit in {path}. Use a separate calibration directory.")


def add_reference_arguments(parser):
    parser.add_argument(
        "--check-lamp-reliability", action="store_true",
        help="Experimental: report line, overlap and reference consistency without changing the reduction.",
    )
    parser.add_argument(
        "--constrained-gaussian-fit", action="store_true",
        help="Experimental: bound Gaussian line profiles in reference and simultaneous lamps.",
    )
    parser.add_argument(
        "--direct-wavelength-fit", action="store_true",
        help="Experimental: solve the global Chebyshev wavelength fit by direct least squares.",
    )
    parser.add_argument(
        "--check-lamp-quality", action="store_true",
        help="Require a global RMS below 90 m/s in both reference fibres. Stop if none qualify.",
    )
    parser.add_argument(
        "--reference-lamp", metavar="ARC_ID",
        help="Use this night's exact lamp exposure ID or FITS basename. "
             "Combine with --check-lamp-quality to require both RMS checks.",
    )


def fibre_rms(solution):
    """Use retained global residuals, since old rms_ms can describe a single order."""
    def scatter(suffix):
        try:
            residual = np.asarray(solution["G_res" + suffix], dtype=float)
            wave = np.asarray(solution["G_wav" + suffix], dtype=float)
        except (KeyError, TypeError, ValueError):
            return np.inf
        if (residual.ndim != 1 or residual.size < 2 or wave.shape != residual.shape
                or not np.isfinite(residual).all() or not np.isfinite(wave).all()
                or (wave <= 0).any()):
            return np.inf
        return float(np.std(299792458.0 * residual / wave))

    return scatter(""), scatter("_co")


def select_reference(names, rms, shifts, limit, *, check=False, requested=None):
    """Return an index into time-sorted names. Score ties retain CERES order."""
    if not len(names):
        raise ValueError("No matching wavelength lamps were found for this night.")
    eligible = [name for name in names if max(rms[name]) < limit]
    if not eligible:
        message = f"No lamp has a verified global RMS below {limit} m/s in both fibres."
        if check:
            raise ValueError(message)
        warnings.warn(message + " Continuing without a quality cut.", RuntimeWarning)

    if requested is not None:
        matches = [i for i, name in enumerate(names)
                   if requested in (Path(name).name, Path(name).stem)]
        if len(matches) != 1:
            raise ValueError(f"Expected one lamp matching {requested!r} in this night, found {len(matches)}.")
        index = matches[0]
        if names[index] not in eligible:
            message = f"Requested lamp {requested} fails the two-fibre quality check."
            if check:
                raise ValueError(message)
            warnings.warn(message, RuntimeWarning)
        return index

    # CERES has no shift ranking for six or fewer lamps.
    if len(names) <= 6:
        return names.index(eligible[0]) if check else 0
    if not check:
        return names.index(shifts["names"][np.argmin(shifts["vals"])])

    # Restrict the original scores, without recomputing them on a smaller set
    # or changing shifts.pkl for subsequent unfiltered reductions.
    scores = dict(zip(shifts["names"], shifts["vals"]))
    ranked = [name for name in eligible if np.isfinite(scores.get(name, np.nan))]
    if not ranked:
        raise ValueError("No eligible reference lamp has a finite CERES ranking score.")
    return names.index(min(ranked, key=scores.get))
