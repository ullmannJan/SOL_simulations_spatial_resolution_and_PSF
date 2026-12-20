"""Figure 4: flux and PSF of the SOL at different heights.

SOL with d_SQ = 50 nm and a tilt angle of 0 deg above a z-oriented dipole (one
Bohr magneton). Rows: flux map, flux linecuts, PSF. Columns: heights.
"""
import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np

from evalsquid import khapaev as kh
from evalsquid import spatial_resolution as sr
from evalsquid.constants import BOHR_MAGNETON, PHI_0
from evalsquid.plotting import plot_env, special_orange, special_purple
from evalsquid.strings import pnvu

# The helpers shared by all figures are in the parent folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import label_panels, load_structure, plot_map, zero_white_cmap

DATA_DIR = Path(__file__).parent / "data"

HEIGHTS = (5, 20, 50, 100)  # nm
FOV = 250                   # half width of the displayed area (nm)

# ---------------------------------------------------------------- layout
fig, axs = plt.subplots(3, 4, figsize=(7.3, 5), sharex=True, sharey="row",
                        gridspec_kw=dict(wspace=0.05, hspace=0.05,
                                         height_ratios=[1.7, 1.05, 1.4],
                                         width_ratios=[1, 1, 1, 1.2]))
fig.subplots_adjust(left=0.06, right=0.985, top=0.97, bottom=0.07)


def annotate_map(ax, structure, x, linecut):
    """Draw the outline of the cantilever and print the FWHM of the x-linecut."""
    kh.plot_structures(*structure, ax=ax, unit=1e-3,
                       edgecolor="grey", alpha=0.2, linestyle="--")
    fwhm = sr.get_fwhm(x, linecut)
    ax.text(0.5, 0.07, rf"$\mathrm{{FWHM}}_x = \qty{{{fwhm:.0f}}}{{\nano\meter}}$",
            ha="center", va="bottom", transform=ax.transAxes)


def plot_height(column, height, data, structure):
    """Fill one column of the figure with the results for one height."""
    ax_flux, ax_line, ax_psf = axs[:, column]
    is_last = column == len(HEIGHTS) - 1

    x, y = data["x [m]"][:], data["y [m]"][:]
    # Flux of one Bohr magneton in nPhi_0
    flux = data["coupling factor z [T per A]"][:] * BOHR_MAGNETON / (1e-9 * PHI_0)
    psf = data["PSF z"][:]

    # Coordinates (nm) of the linecuts through the center of the maps
    middle = len(x) // 2
    x_line, y_line = x[middle] * 1e9, y[:, middle] * 1e9

    # Row 1: flux map, each height with its own color range
    vmax = flux.max()
    vmin = -vmax / 4
    cbar = plot_map(ax_flux, x, y, flux, colorbar_loc="top",
                    zlabel=pnvu(r"\Phi", unit=r"\nano\Phi_0"),
                    vmin=vmin, vmax=vmax, cmap=zero_white_cmap(vmin, vmax))
    cbar.ax.tick_params(pad=2)
    cbar.ax.xaxis.labelpad = 6
    if height == 5:
        cbar.ax.set_xticks([0, 10, 20, 30])
    elif height == 50:
        cbar.ax.set_xticks([0, 3, 6, 9])
    ax_flux.text(0.93, 0.92, rf"$h = \qty{{{height}}}{{\nano\meter}}$",
                 ha="right", va="top", transform=ax_flux.transAxes)
    annotate_map(ax_flux, structure, x_line, flux[middle])

    # Row 2: flux linecuts
    ax_line.plot(x_line, flux[middle], label=r"$\Phi(x,y\!=\!0)$", color=special_purple)
    ax_line.plot(y_line, flux[:, middle], label=r"$\Phi(y,x\!=\!0)$", color=special_orange)
    plot_env(ax=ax_line, close=False, grid=True)

    # The last column is wider: use the extra space for the legend and the colorbar
    if is_last:
        for ax in (ax_flux, cbar.ax, ax_line):
            plot_env(ax=ax, transform_axis=(0, 0, 0.8, 1), close=False)
        ax_line.legend(loc="center left", bbox_to_anchor=(0.6, 0.75), fancybox=False,
                       framealpha=1, handlelength=1, handletextpad=0.3)

    # Row 3: PSF, only the last column has a colorbar
    vmax = psf.max()
    vmin = -vmax / 10
    cbar = plot_map(ax_psf, x, y, psf, cbar=is_last,
                    vmin=vmin, vmax=vmax, cmap=zero_white_cmap(vmin, vmax))
    if is_last:
        cbar.ax.set_title("PSF", x=2, pad=3)
        cbar.ax.set_yticks(np.linspace(0, 0.5, 6))
    annotate_map(ax_psf, structure, x_line, psf[middle])
    ax_psf.set_xlabel(r"$x$ (\si{\nano\meter})", labelpad=2)


# ---------------------------------------------------------------- plot
with h5py.File(DATA_DIR / "figure_04.h5", "r") as file:
    for column, height in enumerate(HEIGHTS):
        plot_height(column, height, file[f"h={height}nm"], load_structure(file))

# ---------------------------------------------------------------- axes and labels
axs[0, 0].set_xlim(-FOV, FOV)
for ax in (axs[0, 0], axs[2, 0]):
    ax.set_ylim(-FOV, FOV)
    ax.set_ylabel(pnvu("y", unit=r"\nano\meter"), labelpad=-5)
axs[1, 0].set_ylabel(pnvu(r"\Phi", unit=r"\nano\Phi_0"), labelpad=5)
axs[1, 0].set_yticks([0, 10, 20, 30])
label_panels(axs.flat, offset=(.8, -.8))

fig.savefig(Path(__file__).with_suffix(".pdf"))
