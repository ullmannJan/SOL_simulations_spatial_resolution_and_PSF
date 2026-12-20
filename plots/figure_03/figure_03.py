"""Figure 3: comparison of criteria for the spatial resolution.

Flux of two z-oriented dipoles (one Bohr magneton each) in an SOL with
d_SQ = 50 nm at a height of 30 nm and a tilt angle of 0 deg. Each column shows
the dipole distance dx given by one criterion: maps (top), linecuts (bottom).
"""
import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np

from evalsquid import spatial_resolution as sr
from evalsquid.constants import BOHR_MAGNETON, PHI_0
from evalsquid.plotting import plot_env, special_orange, special_purple
from evalsquid.strings import pnvu

# The helpers shared by all figures are in the parent folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import label_panels, zero_white_cmap

DATA_DIR = Path(__file__).parent / "data"

FOV = 199              # half width of the displayed area (nm)
VMIN, VMAX = -2.5, 25  # color range of the maps (nPhi_0)

# ---------------------------------------------------------------- data
# The stored x-axis is descending; flip it so that x increases
with h5py.File(DATA_DIR / "figure_03.h5", "r") as file:
    x_map = file["x [m]"][:][:, ::-1] * 1e9  # nm
    y_map = file["y [m]"][:][:, ::-1] * 1e9  # nm
    flux = file["coupling factor z [T per A]"][:][:, ::-1]
flux = flux * BOHR_MAGNETON / (1e-9 * PHI_0)  # flux of one Bohr magneton in nPhi_0

# Linecut through the center of the map
x = x_map[len(x_map)//2]
flux_x = flux[len(flux)//2]
pixel = x[1] - x[0]

# ---------------------------------------------------------------- criteria
# Each criterion gives the distance dx, the same distance in pixels, and the
# amplitude modulation M of the summed signal
sparrow_mod = 1e-4  # smallest modulation that counts as a visible dip
sparrow_dx, sparrow_shift = sr.get_distance_from_amplitude_modulation(
    x, flux_x, sparrow_mod, return_index=True)

sigma_dx = 2 * sr.get_sigma(x, flux_x)  # sigma of a fitted Gaussian
fwhm_dx = sr.get_fwhm(x, flux_x)

rayleigh_mod = sr.rayleigh_criterion()
rayleigh_dx, rayleigh_shift = sr.get_distance_rayleigh_criterion(
    x, flux_x, return_index=True)

# (title, symbol in front of the value, dx, shift in pixels, modulation)
criteria = [
    ("Sparrow Limit", "", sparrow_dx, sparrow_shift, sparrow_mod),
    ("Standard Deviation", r"2\sigma = ", sigma_dx, int(sigma_dx // pixel),
     sr.get_amplitude_modulation(x, flux_x, sigma_dx)),
    ("FWHM", "", fwhm_dx, int(fwhm_dx // pixel),
     sr.get_amplitude_modulation(x, flux_x, fwhm_dx)),
    ("Rayleigh Criterion", "", rayleigh_dx, rayleigh_shift, rayleigh_mod),
]

# ---------------------------------------------------------------- layout
fig, axs = plt.subplots(2, 4, figsize=(7.5, 3.8), sharey="row", sharex=True,
                        gridspec_kw=dict(hspace=0, wspace=0.05,
                                         width_ratios=[1, 1, 1, 1.25]))
fig.subplots_adjust(left=0.08, right=.96, top=0.92, bottom=0.1)
for ax in axs.flat:
    # Shrink all axes to 95% of their height to separate the two rows
    plot_env(ax=ax, transform_axis=(0, 0, 1, 0.95), close=False)

# ---------------------------------------------------------------- plot
cmap = zero_white_cmap(VMIN, VMAX)
for (ax_map, ax_line), (title, symbol, dx, shift, modulation) in zip(axs.T, criteria):
    # Map of both dipoles, centered between them
    mesh = ax_map.pcolormesh(x_map - dx/2, y_map, flux + np.roll(flux, shift, axis=1),
                             cmap=cmap, vmin=VMIN, vmax=VMAX, rasterized=True)
    ax_map.set_title(f"{title}\n$M=\\qty{{{modulation*100:.1f}}}{{\\percent}}$",
                     fontsize=11)
    ax_map.text(0, -150, rf"$\Delta x = {symbol}\qty{{{dx:.0f}}}{{\nm}}$",
                va="center", ha="center")

    # Linecuts of the single dipoles and of their sum
    ax_line.plot(x - dx/2, flux_x, c=special_purple, label="dipole 1")
    ax_line.plot(x + dx/2, flux_x, c=special_orange, label="dipole 2")
    ax_line.plot(x - dx/2, sr.shifted_sum(flux_x, shift), "--", c="black", label="sum")
    ax_line.set_xlabel(pnvu("x", unit="nm"))

# ---------------------------------------------------------------- axes and labels
axs[0, 0].set_xlim(-FOV, FOV)
axs[0, 0].set_ylim(-FOV, FOV)
axs[0, 0].set_ylabel(pnvu("y", unit="nm"), labelpad=-5)
axs[1, 0].set_ylabel(pnvu(r"\Phi", unit=r"\nano\Phi_0"), labelpad=5)

# The last column is wider: use the extra space for the legend and the colorbar
plot_env(ax=axs[1, 3], transform_axis=(0, 0, .8, 1), close=False)
axs[1, 3].legend(loc="center left", bbox_to_anchor=(0.85, 0.65), fancybox=False,
                 framealpha=1, handlelength=1, handletextpad=0.3)

cbar = fig.colorbar(mesh, ax=axs[0, 3])
cbar.set_label(pnvu(r"\Phi", unit=r"\nano\Phi_0"))
for ax in (axs[0, 3], cbar.ax):
    # Creating the colorbar has reset the height of the map; shrink it again
    plot_env(ax=ax, transform_axis=(0, 0, 1, .95), close=False)

label_panels(axs.T.flat, offset=(.5, -.7), fontsize=11)

fig.savefig(Path(__file__).with_suffix(".pdf"))
