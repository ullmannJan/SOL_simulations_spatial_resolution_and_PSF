"""Figure 5: flux, field and PSF for dipoles along x, y and z.

SOL with d_SQ = 50 nm at a height of 50 nm and a tilt angle of 0 deg.
Rows: flux of one Bohr magneton, z-component of the dipole field, PSF.
Columns: orientation of the dipole.
"""
import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt

from evalsquid import khapaev as kh
from evalsquid.constants import BOHR_MAGNETON, PHI_0
from evalsquid.plotting import plot_env
from evalsquid.strings import pnvu

# The helpers shared by all figures are in the parent folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import label_panels, load_structure, plot_map, zero_white_cmap

DATA_DIR = Path(__file__).parent / "data"

FOV = 249  # half width of the displayed area (nm)

# Larger fonts than in the other figures
plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 12,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
})

# ---------------------------------------------------------------- data
with h5py.File(DATA_DIR / "figure_05.h5", "r") as file:
    structure = load_structure(file)
    x, y = file["x [m]"][:], file["y [m]"][:]
    # Flux of one Bohr magneton in nPhi_0
    flux = [file[f"coupling factor {d} [T per A]"][:] * BOHR_MAGNETON / (1e-9 * PHI_0)
            for d in "xyz"]
    b_field = [file[f"B dipole {d}, normal to SQUID [T]"][:] / 1e15 for d in "xyz"]
    psf = [file[f"PSF {d}"][:] for d in "xyz"]


def value_range(maps):
    """Common minimum and maximum of all maps in one row."""
    return min(m.min() for m in maps), max(m.max() for m in maps)


# ---------------------------------------------------------------- layout
fig = plt.figure(figsize=(4.3, 3.95))
fig.subplots_adjust(left=0.09, right=0.945, top=0.99, bottom=0.095)
axs = fig.subplots(3, 3, sharex=True, sharey=True,
                   gridspec_kw=dict(wspace=0.04, hspace=0.05, width_ratios=[1, 1, 1.2]))


def plot_row(row_axs, maps, vmin, vmax, label, labelpad, ticks):
    """Plot the three dipole orientations with one colorbar next to the last map."""
    cmap = zero_white_cmap(vmin, vmax)
    for i, (ax, data) in enumerate(zip(row_axs, maps)):
        cbar = plot_map(ax, x, y, data, cbar=(i == 2), vmin=vmin, vmax=vmax, cmap=cmap)
    cbar.set_label(label, labelpad=labelpad)
    cbar.set_ticks(ticks)
    cbar.ax.tick_params(axis="y", labelsize=8, pad=2)
    return cbar


# ---------------------------------------------------------------- plot
plot_row(axs[0], flux, *value_range(flux), ticks=[-4, 0, 4, 8],
         label=pnvu(r"\Phi", unit=r"\nano\Phi_0"), labelpad=2)

cbar = plot_row(axs[1], b_field, *value_range(b_field), ticks=[-0.5, 0, 0.5, 1, 1.5],
                label=pnvu("B", unit=r"\femto\tesla"), labelpad=-4.2)
cbar.ax.yaxis.set_major_formatter(lambda value, _: f"${value:.1f}$" if value else "0")

# Extend the negative range of the PSF, so that its weak negative parts stay pale
psf_min, psf_max = value_range(psf)
cbar = plot_row(axs[2], psf, 10 * psf_min, psf_max, ticks=[0, 0.2, 0.4, 0.6],
                label="PSF", labelpad=5)
cbar.ax.yaxis.set_major_formatter(lambda value, _: f"{value:.1f}" if value else "0")

# Outline of the cantilever on top of the flux and the PSF
for ax in axs[[0, 2]].flat:
    kh.plot_structures(*structure, ax=ax, unit=1e-3, mirror_x=True,
                       edgecolor="black", alpha=.1, linestyle="--")

# ---------------------------------------------------------------- axes and labels
axs[0, 0].set_xlim(-FOV, FOV)
axs[0, 0].set_ylim(-FOV, FOV)
for ax in axs[:, 0]:
    ax.set_ylabel(pnvu("y", unit=r"\nano\meter"), labelpad=-9)
for ax in axs[2]:
    ax.set_xlabel(pnvu("x", unit=r"\nano\meter"), labelpad=3)
label_panels(axs.flat, offset=(.5, -.7), fontsize=12)

fig.savefig(Path(__file__).with_suffix(".pdf"))
