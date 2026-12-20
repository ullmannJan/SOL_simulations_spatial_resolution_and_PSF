"""Style and small helpers shared by all figure scripts."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from evalsquid import khapaev as kh

# Apply the paper style as soon as a figure script imports this module
plt.style.use(Path(__file__).with_name("paper.mplstyle"))


def zero_white_cmap(vmin, vmax):
    """Colormap for the range vmin < 0 < vmax that is white exactly at zero.

    Negative values are blue, positive values run from orange to violet.
    """
    zero = abs(vmin) / (abs(vmin) + abs(vmax))  # position of zero in [0, 1]
    return LinearSegmentedColormap.from_list("zero_white", [
        (0, "royalblue"),
        (0.5 * zero, "deepskyblue"),
        (zero, "white"),
        (0.85 * zero + 0.15, "orange"),
        (1, "darkviolet"),
    ], N=2048)


def load_structure(h5_file):
    """Return (polygons, holes) of the SQUID layout stored in the file attributes."""
    return kh.extract_structure(kh.load_setup(h5_file.attrs["setup"])["ell"])


def plot_map(ax, x, y, z, **kwargs):
    """Draw z(x, y) as a color map with x and y converted from m to nm.

    Returns the colorbar, or False if it is disabled with cbar=False.
    """
    options = dict(units=(1e-9, 1e-9, 1), xlabel=None, ylabel=None, zlabel=None,
                   rasterized=True, close=False)
    _, cbar = kh.plot_H_field(x, y, z, ax=ax, **(options | kwargs))
    return cbar


def label_panels(axs, offset, fontsize=10, start="a"):
    """Write (a), (b), ... into the upper left corner of the given axes.

    offset is the distance to the corner in units of the font size.
    """
    for i, ax in enumerate(axs):
        ax.annotate(f"({chr(ord(start) + i)})",
                    xy=(0, 1), xycoords="axes fraction",
                    xytext=offset, textcoords="offset fontsize",
                    fontsize=fontsize, va="top")
