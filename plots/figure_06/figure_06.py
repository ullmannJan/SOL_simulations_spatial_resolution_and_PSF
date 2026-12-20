"""Figure 6: width of the PSF as a function of the height.

SOL with d_SQ = 50 nm at tilt angles of 0 deg (solid) and 10 deg (dashed).
Insets: maximum of the PSF (left) and effective diameter (right).
"""
import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

from evalsquid.plotting import plot_env, special_orange, special_purple
from evalsquid.spatial_resolution import get_fwhm
from evalsquid.strings import pnvu

# The helpers shared by all figures are in the parent folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: F401  (applies the paper style)

DATA_DIR = Path(__file__).parent / "data"

HEIGHT_LIMITS = (0, 155)  # nm
D_EFF_SIM = 118           # simulated effective diameter, shown for reference (nm)

# ---------------------------------------------------------------- layout
fig, ax = plt.subplots(figsize=(3.4, 2.5))
fig.subplots_adjust(left=0.13, right=.995, top=0.97, bottom=0.12)
ax_diameter = inset_axes(ax, width="38%", height="33%", loc="lower right",
                         bbox_to_anchor=(-0.01, 0.115, 1, 1), bbox_transform=ax.transAxes)
ax_max = inset_axes(ax, width="30%", height="33%", loc="lower left",
                    bbox_to_anchor=(0.12, 0.115, 1, 1), bbox_transform=ax.transAxes)

# ---------------------------------------------------------------- plot
with h5py.File(DATA_DIR / "figure_06.h5", "r") as file:
    for angle, linestyle, inset_color in ((0, "-", "black"), (10, "--", "grey")):
        data = file[f"angle={angle}deg"]
        height = data["height [m]"][:] * 1e9  # nm

        # FWHM (nm) of the linecuts through the center of the PSF, for each height
        fwhm_x = [get_fwhm(x, psf) * 1e9
                  for x, psf in zip(data["x [m]"][:], data["PSF(x, y=0)"][:])]
        fwhm_y = [get_fwhm(y, psf) * 1e9
                  for y, psf in zip(data["y [m]"][:], data["PSF(y, x=0)"][:])]
        ax.plot(height, fwhm_x, linestyle, color=special_purple,
                label=r"$\Phi(x,y\!=\!0)$" if angle == 0 else None)
        ax.plot(height, fwhm_y, linestyle, color=special_orange,
                label=r"$\Phi(y,x\!=\!0)$" if angle == 0 else None)

        # Diameter (nm) of a circle with the effective area, i.e. the integral of the PSF
        d_eff = 2 * np.sqrt(data["effective area [m^2]"][:] / np.pi) * 1e9
        ax_max.plot(height, data["PSF maximum"][:], linestyle, color=inset_color)
        ax_diameter.plot(height, d_eff, linestyle, color=inset_color)

# ---------------------------------------------------------------- main axes
# Empty lines that explain the line styles in the legend
ax.plot([], [], "-", color="black", label="0°")
ax.plot([], [], "--", color="black", label="10°")
ax.legend(ncols=2, handlelength=1.5, handletextpad=0.5, columnspacing=0.5,
          loc="upper left", framealpha=1, bbox_to_anchor=(0.01, 0.99))

ax.set_xlabel(r"height $h$ (\si{\nano\meter})")
ax.set_ylabel(r"FWHM of PSF (\si{\nano\meter})", labelpad=4)
ax.set_xlim(*HEIGHT_LIMITS)
ax.set_ylim(40, 145)
# Mark the diameter of the SQUID hole (50 nm) on the y-axis
ax.text(-0.015, 0.095, r"$d_\mathrm{SQ}$", ha="right", va="center",
        fontsize=8, transform=ax.transAxes)
plot_env(ax=ax, transform_axis=(0, 0.02, 1, 1), close=False,
         grid=True, grid_opacity=(0.2, 0.05))

# ---------------------------------------------------------------- insets
for inset in (ax_max, ax_diameter):
    inset.set_xlim(*HEIGHT_LIMITS)
    inset.set_xticks([0, 50, 100, 150])
    inset.set_xlabel(r"$h$ (\si{\nano\meter})", fontsize=7, labelpad=0)
    inset.tick_params(which="minor", labelsize=6, length=1.5)
    inset.tick_params(which="major", labelsize=6, length=2.5, pad=2)
    inset.grid(True, alpha=0.15)

ax_max.set_ylim(0.45, .65)
ax_max.set_ylabel(r"$\mathrm{PSF}_\mathrm{max}$", fontsize=7, labelpad=2)

ax_diameter.set_ylim(85, 130)
ax_diameter.set_ylabel(pnvu("d", "eff", unit=r"\nano\meter"), fontsize=7, labelpad=1)
ax_diameter.axhline(D_EFF_SIM, color="#683a3a", linewidth=0.5)
ax_diameter.text(0.1, 0.71, r"$d_{\mathrm{eff,sim}}$", color="#683a3a",
                 fontsize=6, ha="left", va="top", transform=ax_diameter.transAxes)
ax_diameter.text(0.95, 0.13, r"$$A_\mathrm{eff}\!=\!\!\iint\! \mathrm{PSF} dx dy$$",
                 fontsize=6, ha="right", va="bottom", transform=ax_diameter.transAxes)

fig.savefig(Path(__file__).with_suffix(".pdf"))
