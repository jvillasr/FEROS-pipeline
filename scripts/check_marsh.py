"""Compare Marsh extraction on a synthetic echelle order across environments."""

import argparse
import sys
from pathlib import Path

import Marsh
import numpy as np


def extract_order(scaled=False):
    rows, columns = 32, 192
    pixel = np.arange(columns, dtype=np.float64)
    trace = 12.5 + pixel / 64 + (pixel / 256) ** 2
    distance_squared = (np.arange(rows)[:, None] - trace) ** 2
    image = (200 + pixel / 4) / (1 + distance_squared * distance_squared)
    image = image.ravel()
    background = np.full_like(image, 2.0)
    good_pixels = np.ones_like(image)
    variance = 9.0 + image / 1.5

    aperture, read_noise, gain, spacing = 4.0, 3.0, 1.5, 0.4
    column_limits = (0, 0)
    dimensions = (rows, columns, columns, aperture)
    profile_args = (*dimensions, read_noise, gain, 10.0, spacing, 4, 0, *column_limits)
    spectrum_args = (*dimensions, read_noise, gain, spacing, 10.0, *column_limits)

    fit = Marsh.ObtainPScaled if scaled else Marsh.ObtainP
    masked_fit = Marsh.SObtainPScaled if scaled else Marsh.SObtainP
    profile = np.asarray(fit(image, trace, *profile_args))
    masked_profile = np.asarray(
        masked_fit(image, good_pixels, variance, trace, *profile_args)
    )
    if scaled:
        for values in (profile, masked_profile):
            np.testing.assert_allclose(values.reshape(rows, columns).sum(axis=0), 1.0, atol=1e-12, rtol=0)
        for function, inputs in ((fit, (image, trace)), (masked_fit, (image, good_pixels, variance, trace))):
            try:
                function(*inputs, *profile_args[:-2], 10, 12)
            except ValueError as exc:
                if "Too few fitted columns" not in str(exc):
                    raise
            else:
                raise AssertionError("A one-column fit should fail before solving")
    results = {
        "SimpleExtraction": np.asarray(
            Marsh.SimpleExtraction(image, trace, *dimensions, *column_limits)
        ),
        "ObtainP": profile.reshape(rows, columns),
        "SObtainP": masked_profile.reshape(rows, columns),
    }
    spectra = (
        ("ObtainSpectrum", Marsh.ObtainSpectrum(image, trace, profile, *spectrum_args), 3),
        (
            "BObtainSpectrum",
            Marsh.BObtainSpectrum(image, trace, profile, background, *spectrum_args),
            4,
        ),
        (
            "SObtainSpectrum",
            Marsh.SObtainSpectrum(image, good_pixels, variance, trace, masked_profile, *spectrum_args),
            3,
        ),
    )
    for name, (values, size), channels in spectra:
        if size != columns:
            raise ValueError(f"{name} returned {size} columns, expected {columns}")
        spectrum = np.asarray(values).reshape(channels, columns)
        np.testing.assert_array_equal(spectrum[0], pixel, err_msg=name)
        if not np.all(spectrum[1:] > 0):
            raise ValueError(f"{name} returned non-positive flux, weight or background")
        results[name] = spectrum

    if results["SimpleExtraction"].shape != (columns,):
        raise ValueError("SimpleExtraction returned the wrong number of columns")
    for name, values in results.items():
        if not np.isfinite(values).all() or not values.any():
            raise ValueError(f"{name} returned invalid or all-zero values")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("record", "compare"))
    parser.add_argument("reference", type=Path, help="NumPy archive of reference extractions")
    parser.add_argument("--scale-profile-columns", action="store_true", help="Test the experimental scaled basis.")
    args = parser.parse_args()

    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}, Marsh {Marsh.__file__}", flush=True)
    results = extract_order(args.scale_profile_columns)
    if args.mode == "record":
        with args.reference.open("xb") as reference:
            np.savez(reference, **results)
        print(f"Recorded {len(results)} extraction outputs in {args.reference}")
        return

    with np.load(args.reference, allow_pickle=False) as reference:
        for name, values in results.items():
            expected = reference[name]
            np.testing.assert_array_equal(values.shape, expected.shape, err_msg=name)
            np.testing.assert_allclose(values, expected, rtol=1e-12, atol=1e-12, err_msg=name)
            max_difference = np.max(np.abs(values - expected))
            print(f"{name}: {values.size} values, maximum absolute difference {max_difference:.3g}")


if __name__ == "__main__":
    main()
