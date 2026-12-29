"""Show how a flat-field mask affects wavelength coverage across FEROS orders."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from astropy.io import fits


def spans(wave, mask):
    """Return left and right bin edges of contiguous selected runs."""
    middle = (wave[1:] + wave[:-1])/2
    edges = np.r_[2*wave[0]-middle[0], middle, 2*wave[-1]-middle[-1]]
    changes = np.flatnonzero(np.diff(np.r_[False, mask, False]))
    return edges[changes].reshape(-1, 2)


def plot_coverage(wave, extracted, bad, title, output):
    if wave.shape != extracted.shape or bad.shape != wave.shape or not np.all(np.diff(wave) > 0):
        raise ValueError("Expected matching, increasing FEROS wavelength orders and masks")
    style = {"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix",
             "axes.linewidth": 2, "axes.labelsize": 20, "axes.titlesize": 20,
             "xtick.labelsize": 16, "ytick.labelsize": 16, "legend.fontsize": 15,
             "legend.edgecolor": "black", "legend.framealpha": .4, "text.usetex": False}
    for axis in ("xtick", "ytick"):
        style.update({axis+".direction": "in", axis+".major.size": 7, axis+".minor.size": 3.5,
                      axis+".major.width": 2, axis+".minor.width": 2})
    with plt.rc_context({**style, "xtick.top": True, "ytick.right": True}):
        fig, axes = plt.subplots(2, 1, figsize=(11, 7.8), height_ratios=(2.3, 1), layout="constrained")
        colours = ("#267285", "#cf572f")
        for ax, n, limits in zip(axes, (len(wave), 2), ((3900, 6770), (6510, 6770))):
            for i in range(n):
                available = np.isfinite(extracted[i]) & (extracted[i] != 0)
                for selected, colour in zip((available, available & bad[i]), colours):
                    for left, right in spans(wave[i], selected):
                        ax.plot([left, right], [8+i]*2, lw=5, solid_capstyle="butt", color=colour)
            ax.set(xlim=limits, ylim=(7.1, 7.9+n), ylabel="Trace")
            ax.set_yticks(np.arange(8, 8+n, 4 if n > 2 else 1))
            ax.minorticks_on()
        axes[0].set_title(title, loc="left")
        axes[0].legend(handles=[Patch(color=c, label=l) for c, l in zip(
            colours, ("Flat available", "No usable flat in part of aperture"))], loc="upper right")
        for x, name in [(6562.8, "Hα"), (6678.15, "He I 6678")]:
            axes[1].axvline(x, color="0.25", ls="--", lw=1.2)
            axes[1].text(x+3, 9.35, name, fontsize=15)
        axes[1].set_xlabel("Wavelength (Å)")
        with Path(output).open("xb") as stream:
            fig.savefig(stream, format="png", dpi=300)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spectrum", type=Path)
    parser.add_argument("output_png", type=Path)
    args = parser.parse_args()
    with fits.open(args.spectrum) as hd:
        plot_coverage(hd["WAVELENGTH"].data, hd["EXTRACTED FLUX"].data,
                      hd["FLAT_BAD"].data.astype(bool), hd[0].header["TARGET NAME"], args.output_png)
