"""Figure 7: comparison of simulation and measurement for a magnetic skyrmion.

H30 probe at a height of 35 nm and a tilt angle of 10 deg.
(a), (b) SEM images of the probe, (c) simulated spin texture,
(d) simulated field, (e) PSF, (f) linecuts of the PSF,
(g) field deconvolved from the measurement, (h) measured flux, (i) linecuts.
"""
import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from evalsquid import khapaev as kh
from evalsquid.constants import PHI_0
from evalsquid.plotting import special_green, special_orange, special_purple
from evalsquid.spatial_resolution import get_fwhm
from evalsquid.strings import pnvu

# The helpers shared by all figures are in the parent folder
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import label_panels, load_structure, plot_map, zero_white_cmap

DATA_DIR = Path(__file__).parent / "data"

ANGLE = 10                # tilt angle of the cantilever (deg)
FOV = 200                 # half width of the maps (nm)
A_EFF = 2.96e-15          # effective area of the SQUID (m^2)
B_RANGE = (-2.5, 8)       # color range of the field maps d and g (mT)
FLUX_RANGE = (-0.5, 4.1)  # color range of the flux map h (mPhi_0)
PSF_RANGE = (-0.06, 0.4)  # color range of e and y-range of f

plt.rcParams.update({
    "axes.labelsize": 9,
    "axes.titlesize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "legend.handlelength": 0.8,
    "legend.handletextpad": 0.3,
    "legend.fancybox": False,
    "legend.framealpha": 1,
})

# ================================================================ data
with h5py.File(DATA_DIR / "figure_07.h5", "r") as file:
    structure = load_structure(file)

    # Simulated field of the skyrmion and PSF, both on the simulation grid
    x, y = file["x [m]"][:], file["y [m]"][:]
    b_sim = file["simulated B [T]"][:] * 1e3  # mT
    psf = file["PSF z"][:]

    # Measured scan: flux divided by the effective area
    x_scan, y_scan = file["scan/x [m]"][:], file["scan/y [m]"][:]
    scan = file["scan/B measured [T]"][:]

    # Field deconvolved from the measured scan
    x_deconv, y_deconv = file["deconvolution/x [m]"][:], file["deconvolution/y [m]"][:]
    b_deconv = file["deconvolution/B [T]"][:]

# Remove the outermost pixels of the PSF and preserve its integral
psf_integral = psf.sum()
x_psf, y_psf, psf = (data[1:-1, 1:-1] for data in (x, y, psf))
psf = psf * psf_integral / psf.sum()

# The sample was moved instead of the SQUID: invert both scan directions
scan = scan[::-1, ::-1]
b_deconv = b_deconv[::-1, ::-1]

# Center the scan area around the origin
x_scan = x_scan - np.ptp(x_scan) / 2
y_scan = y_scan - np.ptp(y_scan) / 2

# Manually chosen background offsets of the scan (relative to the minimum of the
# linecut through its peak) and of the deconvolved field
peak_column = np.unravel_index(scan.argmax(), scan.shape)[1]
scan = scan - scan[:, peak_column].min() - 0.5e-4
flux = scan * A_EFF / PHI_0 * 1e3   # mPhi_0
b_deconv = (b_deconv + 1e-3) * 1e3  # mT

# ================================================================ layout
# All lengths in inches. The top row (a-c) spans the full width. Below is a grid of
# two rows: map + colorbar | map + colorbar | linecut.
fig_width = 7.8
left, right = 0.37, 7.36          # outer edges of the grid axes
top_left, top_right = 0.05, 7.75  # outer edges of the top row
bottom, top_margin = 0.33, 0.03

map_size = 1.55                   # side length of the square maps d, e, g, h
cbar_pad, cbar_width = 0.04, 0.09
map_gap = 0.43                    # between the maps (holds colorbar and its labels)
linecut_gap = 0.76                # between maps and linecuts (colorbar and y-label)
row_gap = 0.19                    # between the two grid rows
block_gap = 0.14                  # between the top row and the grid
top_gap = 0.07                    # between a, b and c

# Width / height of the displayed image sections a, b, c; all get the same height
top_aspects = ((0.84 * 1024) / (0.69 * 1020), 600 / 500, 2.25)
top_height = (top_right - top_left - 2 * top_gap) / sum(top_aspects)
top_bottom = bottom + 2 * map_size + row_gap + block_gap
fig_height = top_bottom + top_height + top_margin

fig = plt.figure(figsize=(fig_width, fig_height))


def inch_rect(x_pos, y_pos, width, height):
    """Convert a rectangle in inches to figure coordinates."""
    return (x_pos / fig_width, y_pos / fig_height, width / fig_width, height / fig_height)


# Top row: panels a-c
top_axs = []
x_pos = top_left
for aspect in top_aspects:
    top_axs.append(fig.add_axes(inch_rect(x_pos, top_bottom, aspect * top_height, top_height)))
    x_pos += aspect * top_height + top_gap
ax_a, ax_b, ax_c = top_axs

# Grid: panels d-i
col_x = (left, left + map_size + map_gap, left + 2 * map_size + map_gap + linecut_gap)
col_width = (map_size, map_size, right - col_x[2])
row_y = (bottom + map_size + row_gap, bottom)
axs = np.array([[fig.add_axes(inch_rect(col_x[col], row_y[row], col_width[col], map_size))
                 for col in range(3)] for row in range(2)])


# ================================================================ panels a-c: images
def scale_bar(ax, x_pos, y_pos, width, height, text_y, text):
    """Draw a white scale bar with a label above it (in data coordinates)."""
    ax.add_patch(Rectangle((x_pos, y_pos), width, height,
                           facecolor="white", edgecolor="none"))
    ax.text(x_pos + width/2, text_y, text, fontsize=8, color="white",
            ha="center", va="bottom")


# (a) SEM image of the cantilever in pixels; the info bar at the bottom is cut off
image = plt.imread(DATA_DIR / "2024-01-14-IBM-Lever-3-H30-14_2.tif")[:-100]
rows, cols = image.shape[:2]
ax_a.imshow(image)
ax_a.set(xlim=(.08 * cols, .92 * cols), ylim=(.8 * rows, .11 * rows))
# Dashed frame: section shown in panel b
ax_a.add_patch(Rectangle((430, 185), 100, 70, edgecolor=(1, 0, 0, .5),
                         facecolor="none", linestyle="--"))
scale_bar(ax_a, 150, 700, width=254, height=22.7, text_y=677, text="2 µm")  # 127 px/µm

# (b) SEM image of the tip in nm, corrected for the viewing angle and shifted to
# the coordinate system of the extracted structure
image = plt.imread(DATA_DIR / "2024-01-14-IBM-Lever-3-H30-13_2.tif")
half_width = image.shape[1] / 1.06 / 2                               # 1.06 px/nm
half_height = image.shape[0] / 1.08 / 2 / np.cos(np.deg2rad(ANGLE))  # 1.08 px/nm
x_center, y_center = 2 / 1.06, 89 / 1.06
ax_b.imshow(image, extent=(x_center - half_width, x_center + half_width,
                           y_center - half_height, y_center + half_height))
# Extracted shape of the Nb film
kh.plot_structures(*structure, ax=ax_b, unit=1e-3, angle=ANGLE,
                   edgecolor="black", facecolor="royalblue", alpha=.2)
ax_b.set(xlim=(-300, 300), ylim=(-230, 270))
scale_bar(ax_b, -250, -205, width=159, height=15.9, text_y=-173.2, text="150 nm")

# (c) simulated spin texture; both sides of the image are cropped equally
image = plt.imread(DATA_DIR / "Skyrmion_V52.jpg")
rows, cols = image.shape[:2]
ax_c.imshow(image, extent=(-cols/2, cols/2, -rows/2, rows/2))
ax_c.set_xlim(-top_aspects[2] * rows/2, top_aspects[2] * rows/2)

for ax in top_axs:
    ax.tick_params(which="both", left=False, right=False, top=False, bottom=False,
                   labelleft=False, labelbottom=False)


# ================================================================ panels d, e, g, h: maps
def plot_panel(row, col, x, y, data, value_range, cmap, name, unit=None):
    """Plot a map with its colorbar, its name and the FWHM of its peak."""
    ax = axs[row, col]
    vmin, vmax = value_range
    cbar = plot_map(ax, x, y, data, cmap=cmap, vmin=vmin, vmax=vmax)

    # Creating the colorbar has resized the map: restore it and align the colorbar
    ax.set_position(inch_rect(col_x[col], row_y[row], map_size, map_size))
    cbar.ax.set_box_aspect(None)
    cbar.ax.set_position(inch_rect(col_x[col] + map_size + cbar_pad, row_y[row],
                                   cbar_width, map_size))
    if unit is not None:
        cbar.ax.set_title(pnvu(unit=unit, add_brackets=False), x=1, pad=3)

    # FWHM of the linecut along the first array axis (y) through the maximum
    peak_column = np.unravel_index(data.argmax(), data.shape)[1]
    fwhm = get_fwhm(y[:, 0], data[:, peak_column]) * 1e9
    ax.text(0.5, 0.1, pnvu(r"\mathrm{FWHM}_x", value=fwhm, unit=r"\nano\meter",
                           round_digits=0),
            transform=ax.transAxes, ha="center", va="bottom", fontsize=8)
    ax.annotate(name, xy=(1, 1), xycoords="axes fraction",
                xytext=(-0.6, -0.9), textcoords="offset fontsize", ha="right", va="top")
    return cbar


plot_panel(0, 0, x, y, b_sim, B_RANGE, "magma",
           name=pnvu("B", "sim"), unit=r"\milli\tesla")
plot_panel(0, 1, x_psf, y_psf, psf, PSF_RANGE, zero_white_cmap(*PSF_RANGE), name="PSF")
plot_panel(1, 0, *np.meshgrid(x_deconv, y_deconv), b_deconv, B_RANGE, "magma",
           name=pnvu("B", "deconv"), unit=r"\milli\tesla")
cbar = plot_panel(1, 1, *np.meshgrid(x_scan, y_scan), flux, FLUX_RANGE, "magma",
                  name=pnvu(r"\Delta\Phi", "meas"), unit=r"\milli\Phi_0")
cbar.ax.set_yticks([0, 1, 2, 3, 4])

# Outline of the cantilever on top of the PSF
kh.plot_structures(*structure, ax=axs[0, 1], unit=1e-3, angle=ANGLE, mirror_x=True,
                   edgecolor="black", alpha=.15, linestyle="--")

# ================================================================ panel f: PSF linecuts
ax_f = axs[0, 2]
row, col = np.unravel_index(psf.argmax(), psf.shape)
ax_f.plot(x_psf[row] * 1e9, psf[row], label=r"PSF$(x,y\!=\!0)$",
          alpha=.8, color=special_orange, zorder=3)
ax_f.plot(y_psf[:, col] * 1e9, psf[:, col], label=r"PSF$(y,x\!=\!0)$",
          alpha=.8, color=special_purple, zorder=3)
ax_f.legend(loc="upper right").set_zorder(2)
ax_f.set_ylabel("PSF", labelpad=2)
ax_f.set_ylim(*PSF_RANGE)

# ================================================================ panel i: B and flux linecuts
ax_i = axs[1, 2]


def x_linecut(data):
    """Linecut along x through the maximum of a map."""
    return data[np.unravel_index(data.argmax(), data.shape)[0]]


# Left axis: simulated and deconvolved field
lines = ax_i.plot(x[0] * 1e9, x_linecut(b_sim),
                  label=r"$B_\mathrm{sim}$", color=special_green)
lines += ax_i.plot(x_deconv * 1e9, x_linecut(b_deconv),
                   label=r"$B_\mathrm{deconv}$", color=special_orange)
ax_i.set_ylabel(pnvu("B", unit=r"\milli\tesla"))
ax_i.set_ylim(-2.5, 8.5)
ax_i.tick_params(axis="y", which="both", right=False)

# Right axis: measured flux. Its range is the left one times a constant factor, so that
# the zeros of both axes and the maxima of B_deconv and flux coincide.
ax_flux = ax_i.twinx()
lines += ax_flux.plot(x_scan * 1e9, x_linecut(flux),
                      label=pnvu(r"\Delta\Phi", "meas"), color=special_purple)
flux_per_field = flux.max() / b_deconv.max()
ax_flux.set_ylim(*(flux_per_field * limit for limit in ax_i.get_ylim()))
ax_flux.set_yticks([-1, 0, 1, 2, 3, 4])
ax_flux.set_ylabel(pnvu(r"\Delta\Phi", "meas", unit=r"\milli\Phi_0"),
                   color=special_purple, labelpad=2)
ax_flux.tick_params(axis="y", which="both", left=False, right=True, colors=special_purple)
ax_flux.legend(handles=lines, loc="upper right")

# ================================================================ axes and labels
label_panels(top_axs, offset=(.7, -.7), fontsize=11)
ax_c.texts[0].set_bbox(dict(facecolor="white", edgecolor="none", pad=2, alpha=.9))
label_panels(axs.flat, offset=(.7, -.7), fontsize=11, start="d")

for ax in axs[:, :2].flat:
    ax.set(xlim=(-FOV, FOV), ylim=(-FOV, FOV),
           xticks=range(-200, 201, 100), yticks=range(-200, 201, 100))
    ax.set_aspect("equal", adjustable="box")
    # White ticks and text on the dark maps, black on the PSF
    color = "black" if ax is axs[0, 1] else "white"
    ax.tick_params(which="both", color=color)
    for text in ax.texts:
        text.set_color(color)
for ax in axs[:, 2]:
    ax.set_xlim(-FOV, FOV)
    ax.grid(which="major", alpha=.5)
    ax.grid(which="minor", alpha=.1)

# Tick labels and axis labels only at the outside of the grid
for ax in axs[0]:
    ax.tick_params(axis="x", labelbottom=False)
for ax in axs[:, 1]:
    ax.tick_params(axis="y", labelleft=False)
for ax in axs[:, 0]:
    ax.set_ylabel(pnvu("y", unit="nm"), labelpad=-5)
for ax in axs[1]:
    ax.set_xlabel(pnvu("x", unit="nm"), labelpad=2)
# Panel f shows cuts along both directions
ax_f.set_xlabel(pnvu(r"x\,/\,y", unit="nm"), labelpad=-0.7)
fig.align_ylabels(axs[:, 2])

fig.savefig(Path(__file__).with_suffix(".pdf"), dpi=1000)
