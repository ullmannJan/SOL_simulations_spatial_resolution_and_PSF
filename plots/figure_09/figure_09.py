"""Figure 9: width of the coupling factor for different London penetration depths.

FWHM of the simulated coupling factor phi_mu(x, y=0) of the SOL (d_SQ = 50 nm) as a
function of the height above a z-oriented dipole, at a tilt angle of 0 deg.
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
lambdas = np.loadtxt(DATA_DIR / "lmbds.txt")      # m
heights = np.loadtxt(DATA_DIR / "heights2d.txt")  # m, one row per penetration depth
# The last axis holds the FWHM (m) along x and y; only x is shown
fwhm_x = np.load(DATA_DIR / "spatial_res.npy")[:, :, 0]

# ---------------------------------------------------------------- plot
fig, ax = plt.subplots(figsize=(3.4, 2.4))
fig.subplots_adjust(left=0.13, right=0.93, top=0.96, bottom=0.12)

for lambda_l, height, fwhm in zip(lambdas, heights, fwhm_x):
    order = np.argsort(height)  # the heights are not stored in ascending order
    ax.plot(height[order] * 1e9, fwhm[order] * 1e9,
            label=rf"\qty{{{lambda_l*1e9:.0f}}}{{\nano\meter}}")

# ---------------------------------------------------------------- axes and labels
ax.set_xlabel(r"height $h$ (\si{\nano\meter})", labelpad=3)
ax.set_ylabel(r"FWHM of $\phi_\mu$($x$, $y = 0$) (\si{\nano\meter})")
ax.set_xlim(0, 350)
ax.set_ylim(0, 400)
ax.legend(ncol=2, title=r"$\lambda_\mathrm{L}$", loc="lower right",
          handlelength=1.2, handletextpad=0.5, columnspacing=0.5)
plot_env(ax=ax, grid=True, transform_axis=(0, 0.02, 1, 1), close=False)

fig.savefig(Path(__file__).with_suffix(".pdf"))
