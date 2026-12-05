# SOL spatial resolution and point spread function

This repository contains scripts and supporting files for the simulations and
analysis behind the paper **[“Spatial resolution and point spread function of
high-resolution scanning SQUID microscopy probes”](https://arxiv.org/abs/2607.17414)**.
The workflow models the magnetic response of SQUID-on-lever (SOL) probes and
prepares simulation results for spatial-resolution and point-spread-function
(PSF) analysis.

The scripts here orchestrate the workflow; much of the reusable geometry,
Khapaev-format, and spatial-resolution functionality is provided by
[`evalsquid`](https://github.com/ullmannJan/evalsquid). The scripts call that
package rather than reimplementing those operations locally.

## Workflow at a glance

1. **Build 3D-MLSI configuration files** with `scripts/create_configs.py`.
2. **Run the simulations** with `scripts/run_khapaev.py` and the external
   `khapaev_runner` library.
3. **Calculate magnetic fields (H fields)** with `scripts/run_calcH.py`.
4. **Collect and transform simulation outputs** into an HDF5 file with
   `scripts/create_h5.py`.
5. **Analyze or reorganize the HDF5 data** with scripts such as
   `scripts/evaluate_h5.py`; calculate effective areas with
   `scripts/get_effective_areas.py`.

The scripts contain project-specific input and output paths and simulation
parameters. Update those values to match your local setup and generated files
before running a stage.

## Software and external requirements

- Python with NumPy and the project utilities from
  [`evalsquid`](https://github.com/ullmannJan/evalsquid). The `create_h5.py`
  and `evaluate_h5.py` scripts also use `h5py`; `evaluate_h5.py` imports
  Matplotlib.
- **3D-MLSI** (`khapaev/3D-MLSI`) is proprietary software and is not included
  here. Access to an installed, licensed copy is required to run the
  simulations.
- **`khapaev_runner`** is an external, non-public library used to launch
  3D-MLSI and its H-field calculations. It is not included in this repository.
  Its installation and API are not documented here; the runner calls shown in
  the scripts reflect the original workflow.
- [`measury`](https://github.com/ullmannJan/measury) is the companion project
  for working with measurement images/data. The `scripts/images/` directory
  contains image and `.msry` files associated with the paper.

This repository does not include 3D-MLSI, `khapaev_runner`, or a general
installation/bootstrap script. Check the linked project documentation and your
local access arrangements for setup details.

## Scripts and inputs

### 1. Create solver configurations — `scripts/create_configs.py`

Creates 3D-MLSI configuration text files for the parameter combinations
specified in the script. It uses `evalsquid.khapaev` to:

- read and combine the geometry files matching `scripts/geometry/0*.txt`;
- construct the layered polygon and elliptical hole geometry; and
- write the solver configuration via `create_config_file`.

The current script uses the three geometry fragments in `scripts/geometry/`,
flips the geometry's y coordinates, and sets parameters such as layer count,
thickness, hole radius, London penetration depth, and height. These values,
the parameter lists, and the output folder (`scripts/configs2/`) are defined in
the script itself. The output folder is not included in this repository.

### 2. Run the 3D-MLSI simulations — `scripts/run_khapaev.py`

Uses `khapaev_runner` to run the configurations in `scripts/configs2/`.
The script configures the solver executable location, the `.txt` configuration
extension, result logging, and the number of workers before calling
`kr.run(...)`.

Set `kr.setup.khapaev_path` to the location of your 3D-MLSI installation. The
file currently contains two assignments to that setting; the second assignment
is the effective one in Python. `khapaev_runner` and 3D-MLSI must both be
available in your environment for this stage to run. The runner's output
directory is used as input by the next stage.

### 3. Calculate H fields — `scripts/run_calcH.py`

Finds simulation result directories matching `scripts/results/sim_*`, writes a
`heights2.Hpl` sampling file in each directory with `evalsquid.khapaev`'s
`create_hpl_file`, then launches `khapaev_runner`'s H-field calculation for
each simulation. It waits for all launched processes to finish.

The scan bounds, grid spacing, and list of heights are specified in the script.
It also sets the 3D-MLSI installation path; update that path and the expected
`results` directory if they differ on your machine.

### 4. Build an HDF5 summary — `scripts/create_h5.py`

Reads `*.hpt.dat` files from the `calcH/` subdirectory of the configured
simulation directory and writes one HDF5 file containing a group per input
result. The script currently expects
`scripts/sim_3cjj_pb_3_Imod_um_0.1/` and writes an HDF5 file with the same
directory name there.

For each H-field result, it uses `evalsquid.spatial_resolution` and
`evalsquid.khapaev` to load metadata and format the field data. It then derives
the scan coordinates relative to the tilted SQUID plane and calculates the
coupling factors for x, y, and z directions, a dipole field, and its component
along the cantilever angle.

Each result group contains datasets for `x' [m]`, `y' [m]`, the coupling factor,
the dipole field, and the dipole field projected along the cantilever angle.
Metadata read from the corresponding result file is stored as group
attributes. Dataset names and units are included in the HDF5 keys. This script
does not create a PSF dataset; later analysis can add or consume PSF data.

### 5. Analyze or reshape HDF5 results

#### `scripts/evaluate_h5.py`

An example of a downstream analysis/collection step rather than a general
command-line tool. It selects groups whose names contain `10°` from the
configured input HDF5 file, reads the angle-dependent field, coupling, and
`PSF` datasets, and writes those arrays into a separate HDF5 file. It expects
the input groups to already contain those datasets and the selected arrays to
have shape `400 × 400`. Adjust the input/output paths and selection to match
your data.

The calculation and analysis building blocks, including spatial-resolution
helpers, belong primarily to [`evalsquid`](https://github.com/ullmannJan/evalsquid);
this script shows one project-specific way to use results stored in HDF5.

#### `scripts/get_effective_areas.py`

Reads solver configuration files under `scripts/configs/results/`, obtains the
applied field `bn` with `evalsquid.khapaev.load_setup_file`, and extracts the
reported fluxoids from each solver log. It prints the mean effective area
(`A_eff`, in µm²) and its equivalent circular diameter (`d_eff`, in nm).
The expected configuration and log files must already exist in the layout
assumed by the script.

## Geometry and image files

- `scripts/geometry/` contains the text geometry fragments combined by
  `create_configs.py`.
- `scripts/images/` contains TIFF images and `.msry` measurement files
  associated with the paper. `.msry` files are intended for use with
  [`measury`](https://github.com/ullmannJan/measury); they are not inputs to the
  simulation scripts described above.

## Reproducibility notes

- Run the stages in order, and check each stage's output before proceeding.
- The scripts are research workflow examples, not parameterized command-line
  applications. Paths, parameter values, and expected directory structures are
  currently set in the source files.
- The configuration generator, simulation runner, H-field calculation, HDF5
  conversion, and analysis stages have distinct inputs and outputs. In
  particular, the `results` and HDF5 directory names expected by the scripts
  may need to be aligned with the output produced by your runner.
- The scripts and files in this repository do not by themselves guarantee a
  complete end-to-end rerun: proprietary 3D-MLSI and the non-public
  `khapaev_runner` are external dependencies.

