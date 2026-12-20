# SOL spatial resolution and point spread function 

> [!WARNING]
> **Work in progress.** This repository is still under development. Scripts,
> documentation, and folder layout may be incomplete and may change without
> notice.

This repository contains scripts and supporting files for the simulations and
analysis behind the paper **[“Spatial resolution and point spread function of
high-resolution scanning SQUID microscopy probes”](https://arxiv.org/abs/2607.17414)**.
The simulations model the magnetic response of SQUID-on-lever (SOL) probes and
support the study of spatial resolution and point spread functions (PSFs).
We do not include the actual simualation files as these are several GBITEs. The included scripts are enough to regenerate everything, even though computationally expensive.

## Repository layout

The two top-level simulation folders correspond to the two simulation families
discussed in the paper:

| Folder | Purpose |
| --- | --- |
| [`generic/`](generic/) | General cantilever simulations, including a sweep of SQUID diameters and cantilever tilt/distance conditions. |
| [`H30/`](H30/) | Simulations for the specific H30 probe geometry, including the detailed geometry and associated measurement images. |
| [`point_spread_function/`](point_spread_function/) | Python and MATLAB Landweber-iteration implementations for reconstructing a response from measured and simulated signals. |
| [`plots/`](plots/) | Scripts and data that generate Figures 2–9 of the paper, with one subfolder per figure. |

Both simulation folders contain scripts for preparing solver configurations, running
3D-MLSI, and processing H-field results. Their geometries, parameters, and
expected directory layouts differ, so use the scripts in the relevant folder
as a set rather than mixing scripts between the two workflows.

Other repository files:

- `generic/configs/` contains the general cantilever setup files.
- `H30/geometry/` contains the geometry fragments used to construct the H30
  setup.
- `H30/configs/` contains an H30 configuration and associated solver output
  files.
- `H30/images/` contains TIFF images and `.msry` measurement files associated
  with the paper. These are not inputs to the simulation scripts.
- `point_spread_function/` contains the Python and MATLAB implementations
  discussed below.
- `.gitattributes` configures Git LFS for the TIFF and `.msry` files under
  `H30/images/` and for the HDF5 and image files under `plots/`.

## Workflow

The intended pipeline follows the paper's two simulation families:

1. **Create 3D-MLSI configuration files** using the folder-specific
   configuration-generation script.
2. **Run the simulations** using `khapaev_runner` and the proprietary
   3D-MLSI executable.
3. **Calculate H fields** at the distances and angles specified by each
   folder's `run_calcH.py`.
4. **Convert the generated H-field files to HDF5** using the folder-specific
   `create_h5.py`.
5. **Perform downstream PSF and spatial-resolution analysis.** The simulation
   conversion and spatial-resolution helpers are primarily in
   [`evalsquid`](https://github.com/ullmannJan/evalsquid). The
   `point_spread_function/` folder contains Landweber-iteration scripts for
   estimating a response from measured and simulated signals.

Many inputs and output paths are set directly in the scripts. Review these
settings before running them. In particular, some current paths do not line up
with the checked-in folder layout; details are noted in the relevant sections
below.

## Software and external requirements

- Python with NumPy, `h5py`, Matplotlib, and the project utilities from
  [`evalsquid`](https://github.com/ullmannJan/evalsquid). The scripts use
  `evalsquid` for Khapaev/3D-MLSI configuration handling, geometry utilities,
  tilted-cantilever scan generation, metadata handling, and conversion of
  simulation results to HDF5. The PSF Python implementation can optionally
  use CuPy for GPU computation; it falls back to NumPy when CuPy is unavailable.
- MATLAB is required to run the `.m` implementation.
- **3D-MLSI** (`khapaev/3D-MLSI`) is proprietary software and is not included
  here. An installed, licensed copy is required to run the simulations and
  field calculations.
- **`khapaev_runner`** is an external, non-public library used to launch
  3D-MLSI. It is not included in this repository.
- [`measury`](https://github.com/ullmannJan/measury) is the companion project
  for working with the `.msry` measurement files.

This repository does not include 3D-MLSI, `khapaev_runner`, or a general
installation/bootstrap script. Check the linked project documentation and your
local access arrangements for setup details.

## General cantilever simulations — `generic/`

These are the general simulations of cantilever response, separate from the
specific H30 geometry and data.

### `generic/create_config.py`

Generates 11-layer reduced-terminal SQUID configuration files through
`evalsquid.khapaev.khapaev_matlab.create_3cjj_squid_config`. The script sweeps
SQUID diameters of 0.005, 0.01, 0.025, 0.05, 0.1, 0.2, 0.3, and 0.4 µm and
writes the resulting `.txt` files into `generic/configs/`. The directory is
created if needed.

### `generic/run_khapaev.py`

Passes `generic/configs/` to `khapaev_runner` to run the generated
configurations. It sets the 3D-MLSI installation path, configuration extension,
logging option, and worker count in the script. Change the hard-coded solver
path to your local installation before running.

### `generic/run_calcH.py`

Sweeps cantilever distances and angles for simulation result directories under
`generic/configs/results/`. For each setup it uses `evalsquid` to prepare a
tilted-cantilever H-field scan and metadata, then starts the H-field
calculation using `khapaev_runner`. The current parameter sweep uses angles of
0° and 10° and distances from approximately 0.0025 to 0.2 µm.

**Current script issue:** the script assigns `subfix = script_directory.name`,
but `script_directory` is not defined; the defined variable is `script_dir`.
Correct this name before running the script.

### `generic/create_h5.py`

Reads simulation directories under `generic/configs/results/` and collects
matching H-field result files from each directory's
`calcH_<simulation-name>/` folder. For each setup, it creates separate HDF5
files for the configured 0° and 10° angles under `generic/results/`, grouped in
folders named `h5_<simulation-name>`.

It records the setup text as an HDF5 attribute and uses
`evalsquid.spatial_resolution.simulation_file_to_h5` to load and convert each
matching result. That helper performs the common per-simulation HDF5
preparation; this script handles the parameter/angle selection and output
organization.

## H30 simulations — `H30/`

This branch of the workflow builds on the specific H30 cantilever geometry and
its measurement context.

### `H30/create_configs.py`

Uses `evalsquid.khapaev` geometry helpers to combine the fragments in
`H30/geometry/` into a layered 3D-MLSI geometry, including the SQUID hole, and
writes a configuration under `H30/configs3/`. The current parameters specify
an 11-layer cantilever, one thickness, a detailed tip geometry, and a
corresponding H30 SQUID radius. Edit the values in the script to generate a
different configuration. The `configs3/` output folder is not currently
present in the repository.

### `H30/run_khapaev.py`

Runs configurations from `H30/configs3/` with `khapaev_runner`. It sets the
3D-MLSI path, `.txt` extension, logging option, and worker count in the script.
Update the hard-coded solver path and ensure the generated configuration folder
exists before running.

### `H30/run_calcH.py`

Prepares tilted-cantilever H-field scans for selected H30 simulation results.
The script selects configurations containing `11_t_0.05_ah_0.0025`, calculates
the probe-to-plane distances at 10°, creates scan files and metadata through
`evalsquid.spatial_resolution`, and launches the field calculations through
`khapaev_runner`. Its current grid spans ±0.75 µm with 600 steps in each
direction.

### `H30/create_h5.py`

Uses `evalsquid.spatial_resolution.simulation_file_to_h5` to convert matching
10° H-field files into HDF5. It filters for the H30 configuration and scans
each selected simulation directory for files under a
`calcH_H30_2.5nm_shift/` directory. The generated HDF5 files are placed in
`H30/h5_H30_2.5nm_shift/`.

**Path note:** the current H30 H-field and HDF5 scripts search
`../configs/` relative to `H30/`, which means a `configs/` directory at the
repository root. The checked-in H30 configuration and result files are under
`H30/configs/`. Align these script paths with the actual simulation output
location before running the H30 field-calculation or HDF5 stages.

## Point-spread-function reconstruction — `point_spread_function/`

This folder contains two Landweber-iteration implementations intended to
estimate `G` from the relation `F = R * G`:

- `landweber_iteration_optimized.py` defines `landweber_iteration(...)`. It
  uses NumPy and optionally CuPy, and returns a dictionary with the estimated
  Fourier-space result (`G`), the final iterate (`G_final`), the spatial
  result (`Gshape`), the reconstructed signal, frequency grids, and deviation
  information. Its arguments include the coordinate grids `X` and `Y`, the
  input and response arrays `F_in` and `R_in`, iteration controls, and GPU and
  normalization options.
- `landweber_iteration_v4.m` declares a MATLAB function named
  `landweber_iteration_v2(X,Y,F_in,R_in,opt)`. It accepts options in `opt`
  and returns the analogous results in a structure.

Matlab was used for identifying the PSF.

## Figures of the paper — `plots/`

Each subfolder `plots/figure_0X/` contains the script of one figure and a
`data/` folder with everything that the script needs. Run a script from any
location; it writes `figure_0X.pdf` next to itself:

```
python plots/figure_02/figure_02.py
```

| Folder | Content of the figure |
| --- | --- |
| [`figure_02/`](plots/figure_02/) | Geometry, magnetic flux, dipole field, and PSF of the generic SOL. |
| [`figure_03/`](plots/figure_03/) | Comparison of criteria for the spatial resolution. |
| [`figure_04/`](plots/figure_04/) | Flux and PSF at different heights. |
| [`figure_05/`](plots/figure_05/) | Flux, field, and PSF for dipoles along x, y, and z. |
| [`figure_06/`](plots/figure_06/) | Width of the PSF as a function of the height. |
| [`figure_07/`](plots/figure_07/) | Simulated and measured response of the H30 probe to a skyrmion. |
| [`figure_08/`](plots/figure_08/) | Width of the coupling factor for different SQUID diameters. |
| [`figure_09/`](plots/figure_09/) | Width of the coupling factor for different London penetration depths. |

Figure 1 is a drawing and has no script. `common.py` and `paper.mplstyle`
contain the helpers and the Matplotlib style shared by all figures.

The scripts require NumPy, Matplotlib, `h5py`, Pillow, `evalsquid`, and a LaTeX
installation with `siunitx`, because Matplotlib typesets all text with LaTeX.

The data files are reduced versions of the full simulation results:

- **Figures 2–5 and 7:** only the displayed maps, at full resolution and
  precision. All PSFs are divided by the pixel area and are dimensionless.
- **Figure 6:** for each height, the linecuts through the center of the PSF, its
  maximum, and its integral (the effective area).
- **Figures 8 and 9:** the widths that were already extracted from the simulated
  coupling factors.

## Images and measurement data

The files in `H30/images/` are related to the H30 probe and the paper's
measurement context. The TIFF files are image assets; the `.msry` files are
measurement data intended for use with [`measury`](https://github.com/ullmannJan/measury).
They are separate from the solver configuration and H-field processing
pipeline.

The image files are tracked with Git LFS. A local Git LFS installation is
required to check out their full contents.

## Reproducibility notes

- Run the configuration, simulation, H-field, and HDF5 stages in sequence,
  using the scripts from either `generic/` or `H30/` as appropriate.
- The scripts are research workflow scripts, not command-line tools with
  configurable arguments. Paths, parameter lists, solver settings, and output
  naming are currently defined in the source files.
- The `khapaev_runner` output directory layout must agree with the paths
  expected by the H-field and HDF5 scripts.
- Check the path notes and the `generic/run_calcH.py` variable-name issue above
  before attempting a full rerun.
- Because 3D-MLSI is proprietary and `khapaev_runner` is not included, this
  repository alone does not provide a complete end-to-end rerun environment.
