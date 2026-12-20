"""Figure 2: from the simulated flux and the dipole field to the PSF.

SOL with d_SQ = 50 nm at a height of 30 nm and a tilt angle of 10 deg.
(a) geometry, (b) magnetic flux, (c) dipole field, (d) PSF.
"""
import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np

from evalsquid import khapaev as kh

# The helpers shared by all figures are in the parent folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import label_panels, load_structure, plot_map, zero_white_cmap

DATA_DIR = Path(__file__).parent / "data"

ANGLE = 10     # tilt angle of the cantilever (deg)
DIAMETER = 50  # diameter of the SQUID hole (nm)
FOV = 199      # half width of the displayed area (nm)

# ---------------------------------------------------------------- data
with h5py.File(DATA_DIR / "figure_02.h5", "r") as file:
    structure = load_structure(file)
    x, y = file["x [m]"][:], file["y [m]"][:]
    # z-oriented dipole: coupling factor, field component normal to the SQUID, PSF
    maps = [file[key][:] for key in ("coupling factor z [T per A]",
                                     "B dipole z, normal to SQUID [T]",
                                     "PSF z")]

# Normalize to the maxima, so that all maps share one color scale
flux, b_field, psf = (data / data.max() for data in maps)
vmin = min(2 * flux.min(), b_field.min(), psf.min())
color_scale = dict(vmin=vmin, vmax=1, cmap=zero_white_cmap(vmin, 1))

# ---------------------------------------------------------------- layout
# All lengths in inches: four square panels and a colorbar next to panel d
fig_width, left, bottom, top_margin = 8.3, 0.40, 0.36, 0.05
panel_gap, cbar_pad, cbar_width, cbar_labels = 0.08, 0.05, 0.10, 0.29
panel_size = (fig_width - left - 3*panel_gap - cbar_pad - cbar_width - cbar_labels) / 4
fig_height = bottom + panel_size + top_margin


def inch_rect(x_pos, width):
    """Axes rectangle (figure coordinates) with the height of the panels."""
    return (x_pos/fig_width, bottom/fig_height, width/fig_width, panel_size/fig_height)


fig, axs = plt.subplots(1, 4, figsize=(fig_width, fig_height), sharex=True, sharey=True)

# ---------------------------------------------------------------- panel a: geometry
kh.plot_structures(*structure, ax=axs[0], unit=1e-3, angle=ANGLE,
                   edgecolor=(.1, .1, .1), facecolor="#7fa4d6")

# The tilt shortens the y-direction in the projection onto the sample plane
tilt = np.cos(np.deg2rad(ANGLE))
arrow = dict(arrowstyle="<->", color="black", mutation_scale=8, linewidth=0.8)

# Distance m between the SQUID hole and the cantilever edge (along the diagonal)
diagonal = DIAMETER / np.sqrt(2)
axs[0].annotate("", xy=(-0.4*diagonal, 0.4*diagonal*tilt),
                xytext=(-2.6*diagonal, 2.6*diagonal*tilt), arrowprops=arrow)
axs[0].annotate("$m$", xy=(-1.6*diagonal, 1.6*diagonal*tilt), va="top", ha="right")

# Width w of the Josephson junction
axs[0].annotate("", xy=(0, 0.38*DIAMETER*tilt),
                xytext=(0, 1.42*DIAMETER*tilt), arrowprops=arrow)
axs[0].annotate("$w$", xy=(10, 0.9*DIAMETER*tilt), va="center", ha="left")

# ---------------------------------------------------------------- panels b-d: maps
plot_map(axs[1], x, y, flux, cbar=False, **color_scale)
plot_map(axs[2], x, y, b_field, cbar=False, **color_scale)
cbar = plot_map(axs[3], x, y, psf, **color_scale)

# Outline of the cantilever on top of the flux and the PSF
for ax in (axs[1], axs[3]):
    kh.plot_structures(*structure, ax=ax, unit=1e-3, angle=ANGLE,
                       edgecolor="black", alpha=.1, linestyle="--")

# ---------------------------------------------------------------- axes and labels
axs[0].set_xlim(-FOV, FOV)
axs[0].set_ylim(-FOV, FOV)
axs[0].set_yticks([-100, 0, 100])
axs[0].set_ylabel("$y$ (nm)", labelpad=-5)

titles = ("geometry", r"magn. flux $\Phi$", r"magn. field $B_\mathrm{SQ}$", "PSF")
for ax, title in zip(axs, titles):
    ax.set_aspect("equal", adjustable="box", share=True)
    ax.set_xlabel("$x$ (nm)")
    ax.annotate(title, xy=(.95, 1), xycoords="axes fraction",
                xytext=(0, -0.7), textcoords="offset fontsize", va="top", ha="right")
label_panels(axs, offset=(.7, -.7))

# Place the panels last: creating the colorbar has shrunk panel d
for i, ax in enumerate(axs):
    ax.set_position(inch_rect(left + i*(panel_size + panel_gap), panel_size))
cbar.ax.set_box_aspect(None)
cbar.ax.set_position(inch_rect(left + 4*panel_size + 3*panel_gap + cbar_pad, cbar_width))

fig.savefig(Path(__file__).with_suffix(".pdf"))
