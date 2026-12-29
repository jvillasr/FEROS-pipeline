"""Experimental FEROS flat combination and aperture coverage.

The detector plane has dispersion along rows, before the pipeline transpose.
Keep the flat finite for tracing even where no linear measurement survives.
The count map, not the numerical placeholder, determines calibration support.
"""
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.signal import medfilt


# A conservative experimental guard below 16-bit clipping. This is not a
# measured detector non-linearity limit.
RAW_LIMIT = 60000.


def combine(flats, bias, preprocess):
    """Match illumination on common pixels and take a median of usable values."""
    if not len(flats):
        raise ValueError("No flat frames")
    if len(flats) > 65535:
        raise ValueError("Too many flats for support map")
    stack = np.empty((len(flats), *bias.shape), dtype=np.float32)
    counts = np.zeros(bias.shape, dtype=np.uint16)
    metadata = []
    # Retain the lowest measured signal where every frame is above the
    # guard. This finite placeholder supports tracing and profile estimation,
    # but must not be used to divide or weight the science spectrum.
    fallback = np.full(bias.shape, np.inf, dtype=np.float32)
    for i, path in enumerate(flats):
        raw, header = fits.getdata(path, header=True)
        seconds = float(header["EXPTIME"])
        if not np.isfinite(seconds) or seconds <= 0:
            raise ValueError(f"Invalid flat exposure time in {path}")
        trim = (raw.shape[1]-bias.shape[1])//2
        if trim <= 0 or raw[:, trim:-trim].shape != bias.shape:
            raise ValueError(f"Incompatible bias and flat geometry in {path}")
        active = raw[:, trim:-trim]
        if not np.isfinite(raw).all():
            raise ValueError(f"Non-finite raw flat in {path}")
        # Test before overscan, bad-column interpolation and bias subtraction.
        rejected = active >= RAW_LIMIT
        signal = preprocess(raw, rejected)
        signal = signal - bias
        if signal.shape != bias.shape or not np.isfinite(signal).all():
            raise ValueError(f"Invalid corrected flat in {path}")
        np.minimum(fallback, signal, out=fallback)
        stack[i] = signal
        stack[i, rejected] = np.nan
        counts += ~rejected
        metadata.append((Path(path).name, seconds, int((active >= 65535).sum()),
                         int(rejected.sum())))

    # Compare medians of ratios, not exposure times alone. The delivered
    # illumination can vary even at fixed exposure time. Use the brightest
    # common reference and keep its signal scale for Marsh.
    sample = stack[:, ::8, ::8].reshape(len(flats), -1)
    common = np.all(np.isfinite(sample) & (sample > 1000), axis=0)
    if common.sum() < 100:
        raise ValueError("Too few common illuminated, unsaturated pixels to scale flats")
    good = sample[:, common]
    ref = int(np.argmax(np.median(good, axis=1)))
    ratios = good[ref] / good
    scales = np.median(ratios, axis=1)
    scatter = 1.4826*np.median(np.abs(ratios/scales[:, None]-1), axis=1)
    master = np.empty_like(bias, dtype=float)
    for start in range(0, bias.shape[0], 64):
        block = slice(start, start+64)
        values = stack[:, block]
        values *= scales[:, None, None]
        missing = counts[block] == 0
        values[0, missing] = fallback[block][missing]
        master[block] = np.nanmedian(values, axis=0, overwrite_input=True)
    records = [(*row, float(scale), float(mad)) for row, scale, mad in zip(metadata, scales, scatter)]
    return master, counts, records


def flat_product(master, counts, records):
    primary = fits.PrimaryHDU(master)
    primary.header["FLATMAX"] = (RAW_LIMIT, "Reject raw counts at or above this ADU")
    primary.header["NFLATS"] = len(records)
    primary.header["FLATBAD"] = (int((counts == 0).sum()), "Pixels without valid flats")
    info = fits.BinTableHDU.from_columns([
        fits.Column(name=key, format=fmt, array=col)
        for key, fmt, col in zip(("FILE", "EXPTIME", "CLIPPED", "REJECTED", "SCALE", "REL_MAD"),
                                 ("128A", "D", "J", "J", "D", "D"), zip(*records))
    ], name="FLAT_INPUTS")
    return fits.HDUList([primary, fits.ImageHDU(counts, name="FLAT_N"), info])


def aperture_mask(counts, traces, radius):
    """Flag any extraction aperture touching an unsupported detector pixel."""
    pixels = np.arange(counts.shape[0])
    mask = np.zeros((len(traces), len(pixels)), dtype=bool)
    for i, trace in enumerate(traces):
        centre = np.polyval(trace, pixels)
        # Include both fractional boundaries of Marsh's aperture.
        lo = np.floor(centre-radius).astype(int)
        hi = np.ceil(centre+radius).astype(int)
        mask[i] = (lo < 0) | (hi >= counts.shape[1])
        for offset in range(2*radius+2):
            col = np.minimum(lo+offset, hi).clip(0, counts.shape[1]-1)
            mask[i] |= counts[pixels, col] == 0
    return mask


def normalise(extracted, bad):
    """Keep placeholders out of the blaze scale, including at the order centre."""
    out = np.zeros_like(extracted, dtype=float)
    mid = extracted.shape[-1] // 2
    for i, (_, flux, weight) in enumerate(extracted):
        usable = ~bad[i] & np.isfinite(flux) & (flux > 0)
        smooth = medfilt(np.where(usable, flux, 0.), 21)
        scale = smooth[max(0, mid-500):mid+501].max()
        if scale <= 0:
            scale = smooth.max()
        if scale > 0:
            out[i, 1, usable] = flux[usable] / scale
            out[i, 2, usable] = weight[usable] * scale**2
        bad[i] |= out[i, 1] == 0
    return out
