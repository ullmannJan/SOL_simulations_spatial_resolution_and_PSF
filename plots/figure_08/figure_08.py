"""Figure 8: width of the coupling factor for different SQUID diameters.

FWHM of the simulated coupling factor phi_mu(x, y=0) of the SOL as a function of
the height above a z-oriented dipole, at a tilt angle of 0 deg.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from evalsquid.plotting import plot_env

# The helpers shared by all figures are in the parent folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: F401  (applies the paper style)

DATA_DIR = Path(__file__).parent / "data"

# ---------------------------------------------------------------- data
diameters = np.loadtxt(DATA_DIR / "diameters.txt")  # m
heights = np.loadtxt(DATA_DIR / "heights2d.txt")    # m, one row per diameter
# The last axis holds the widths (m) along x and y; only the FWHM along x is shown
fwhm_x = np.load(DATA_DIR / "spatial_res.npy")[:, :, 0]

# ---------------------------------------------------------------- plot
fig, ax = plt.subplots(figsize=(3.4, 2.4))
fig.subplots_adjust(left=0.13, right=.93, top=0.96, bottom=0.12)

for diameter, height, fwhm in zip(diameters, heights, fwhm_x):
    order = np.argsort(height)  # the heights are not stored in ascending order
    ax.plot(height[order] * 1e9, fwhm[order] * 1e9, zorder=10,
            label=rf"\qty{{{diameter*1e9:.0f}}}{{\nano\meter}}")

# ---------------------------------------------------------------- axes and labels
ax.set_xlabel(r"height $h$ (\si{\nano\meter})", labelpad=3)
ax.set_ylabel(r"FWHM of $\phi_\mu$($x$, $y = 0$) (\si{\nano\meter})")
ax.set_xlim(0, 520)
ax.set_ylim(0, 700)
ax.legend(ncol=2, title=r"diameter $d_\mathrm{SQ}$", loc="lower right",
          handlelength=1, columnspacing=0.5)
plot_env(ax=ax, grid=True, transform_axis=(0, 0.02, 1, 1), close=False)

fig.savefig(Path(__file__).with_suffix(".pdf"))
