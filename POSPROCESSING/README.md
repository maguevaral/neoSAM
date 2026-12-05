# Post-Processing Tools for SAM Model

*Part of the modernized SAM version edited by Marco Guevara (original
model: Alain Clappier — formerly EPFL, now LIVE, UMR 7362
CNRS/Université de Strasbourg) — see the root `README.md`.*

This directory contains Python scripts for visualizing and analyzing the output of the SAM Chemical Transport Model simulations.

## Available Scripts

### `ContoursMeanTimeSurfacelevel.py`

Generates a **single** time-averaged contour plot of the **surface level** of a specified variable over the simulation domain.

**Usage:**
```bash
python ContoursMeanTimeSurfacelevel.py <inputfile> <outputfile> <variable>
```

**Arguments:**
- `inputfile` — Path to the input SAM NetCDF (`.cdf`/`.nc`) file.
- `outputfile` — Full path (including filename) of the output PNG, e.g. `/path/to/mean_contour.png`. Parent directories are created automatically if missing.
- `variable` — Name of the variable to plot (e.g. `pt`, `hum`, `topo`).

**Behavior:**
- Calculates the mean of the variable over the entire simulation time period.
- Draws exactly **one** figure: a filled contour of the time-averaged **surface level** field over a geographic map.
- The surface level is identified as the vertical level with the lowest mean altitude (from the `alt` variable); if `alt` is absent, the first vertical level is used as a fallback.
- The map is zoomed to the simulation domain (with a small margin) and includes borders and a satellite background.
- Saves the result to the exact path given in `outputfile` (e.g. `my_plot.png`).

**Examples (with `uv run`):**

Bogotá:
```bash
uv run ContoursMeanTimeSurfacelevel.py \
  /home/marco/neoSAM/Studies/Bogota5x5/RESULTS/Bogota.plain.01.cdf \
  /home/marco/neoSAM/Studies/Bogota5x5/POSPROCESSING/mean_contour_surface_pt.png \
  pt
```

París:
```bash
uv run ContoursMeanTimeSurfacelevel.py \
  /home/marco/neoSAM/Studies/Paris5x5/RESULTS/paris5x5.01.cdf \
  /home/marco/neoSAM/Studies/Paris5x5/POSPROCESSING/mean_contour_surface_pt.png \
  pt
```

### `VariablesList.py`

Lists, in the terminal, the variables available in a specified SAM NetCDF output file. For each variable it shows its **name**, its **dimensions** (time / z / y / x), its **shape** and its **number of dimensions**, in a neatly aligned table. Useful to discover which variable names can be passed to the plotting scripts.

**Usage:**
```bash
python VariablesList.py <inputfile>
```

**Arguments:**
- `inputfile` — Path to the input SAM NetCDF (`.cdf`/`.nc`) file.

**Behavior:**
- Opens the NetCDF file and prints one row per variable with its name, dimensions, shape and rank.
- Prints a summary line with the total number of variables found.

**Examples (with `uv run`):**

Bogotá:
```bash
uv run VariablesList.py \
  /home/marco/neoSAM/Studies/Bogota5x5/RESULTS/Bogota.plain.01.cdf
```

París:
```bash
uv run VariablesList.py \
  /home/marco/neoSAM/Studies/Paris5x5/RESULTS/paris5x5.01.cdf
```

## Requirements

To run these scripts, you need the following Python libraries:
- `netcdf4`: For reading SAM output files.
- `numpy`: For numerical computations.
- `matplotlib`: For plotting.
- `cartopy`: For geographic mapping and borders.

Install them with your preferred Python environment manager (pip, conda, uv, etc.):
```bash
pip install netcdf4 numpy matplotlib cartopy
```
