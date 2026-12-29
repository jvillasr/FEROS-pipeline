"""Keep experimental Marsh profiles separate from existing FEROS products."""
from pathlib import Path

MARKER = "marsh_profile_mode.txt"
SCALED = "scaled-columns-v1"


def add_profile_argument(parser):
    parser.add_argument("--scale-profile-columns", action="store_true",
                        help="Experimental: fit Marsh profiles on columns scaled to [-1, 1]. "
                             "Use separate reduction directories.")


def prepare_profile_mode(output, calibration, scaled):
    """Unmarked existing extractions use the original detector-column basis."""
    output, calibration = Path(output), Path(calibration)
    if calibration.resolve() != output.resolve():
        _check_directory(calibration, scaled, external=True)
    _check_directory(output, scaled, external=False)


def _check_directory(directory, scaled, *, external):
    marker = directory / MARKER
    if marker.is_file():
        if not scaled or marker.read_text().strip() != SCALED:
            raise ValueError(f"Incompatible Marsh profile mode in {directory}. Use a separate directory.")
    elif scaled:
        products = ("P*.fits", "S_flat*.fits", "*.spec.*.fits.S", "*.wavsolpars.pkl",
                    "shifts.pkl", "proc/*_sp.fits")
        if external or any(next(directory.glob(pattern), None) for pattern in products):
            raise ValueError(f"Unmarked calibrations or extractions in {directory}. "
                             "Start a fresh run with --scale-profile-columns.")
        with marker.open("x") as handle:
            handle.write(SCALED + "\n")
