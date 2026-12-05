# neoSAM: System of Atmospheric Models - Analysis

## 1. Project Overview
neoSAM is a curated version of the SAM codebase, a coupled Meteorological (FVM) and Chemical Transport Model (TAPOM).

### Architecture
- **FVM (Finite Volume Model)**: Mesoscale meteorological model. Solves for wind, temperature, and pressure.
- **TAPOM**: Air quality model. Uses FVM meteorology to simulate the transport, chemistry, and deposition of pollutants.
- **Preprocessors**: Transform raw data (GTOPO30, GLC2000, NCEP) into model-ready inputs.

## 2. Logic Trace

### FVM Logic (`MAIN.f90`)
The FVM main program is `code/MAIN.f90` (compiled to `opt/MAIN.o`).
Note: `code/MAINNB.f90` also exists in the tree but is **not** referenced
by the `Makefile` and is never built — apply any main-program fix to
`MAIN.f90`, not `MAINNB.f90`.

The model follows a typical fluid dynamics time-stepping loop:
1. **Forcing**: Interpolates large-scale meteorological data (NCEP or coarser-grid FVM results).
2. **Advection**: Moves the air mass using a numerical scheme.
3. **Dynamic**: Solves for momentum and energy (Potential Temperature).
4. **Radiation**: Computes heating/cooling rates.
5. **Turbulence**: Solves for TKE and calculates vertical diffusion coefficients (`cdz`).
6. **Surface Flux**: Computes ground-atmosphere exchange (Sensible/Latent heat).
7. **BCColumn**: Applies boundary conditions (Fixed, Wall, Open, or Column).
8. **Diffusion**: Final smoothing/mixing step.
9. **Output**: Dumps 4D fields to netCDF (`.cdf`) files.

### TAPOM Logic (`t_main.f`)
The air quality model is "passive" (it doesn't change the wind), solving for species concentrations:
1. **Meteo**: Reads the FVM output fields.
2. **Emissions**: Adds pollutant sources to the grid.
3. **Bboundary**: Sets concentrations at the edges of the domain.
4. **Core Solver (`trpchem`)**:
    - **Transport**: Advection and Diffusion of species.
    - **Chemistry**: Solves stiff ODEs for gas-phase reactions (RACM/EMEP lineage).
    - **Aerosols**: Handles inorganic partitioning.
    - **Deposition**: Removes species via dry deposition.
5. **Output**: Dumps concentration fields to netCDF.

## 3. Case Study Analysis: Bogotá 5x5
- **Grid**: 40 x 40 cells, 5 km resolution ($\approx 200 \times 200$ km).
- **Vertical**: 30 layers (stretched, from ~40 m at the surface up to
  ~1000 m). The `dim.h` array capacity is 40x40x30 for both FVM and
  TAPOM; the actual runtime grid is taken from the `.par`.
- **Inputs**: the Bogotá case is the *plain* (self-contained) test case —
  no landuse file, no detailed boundary conditions, flat topography
  (`topo5x5-bogota.cdf` = 40x40 zeros). It does **not** require the older
  `Bogota25x25` coarse nesting run; everything missing falls back to a
  clean physical default.
- **Scenario**: June 19, 2005. 3-day simulation.
- **Physics**: Full physics active (Anelastic, Radiation, Turbulence, Surface Flux).
- **Pipeline**: driven end-to-end by `run_bogota.sh` (FVM smoke → FVM 72 h
  → TAPOM smoke → TAPOM 72 h). See `README.md`.

## 3b. Case Study Analysis: Paris 5x5
- **Grid**: 30 x 30 cells (TAPOM interior), the *full* input case with
  real topography and detailed inputs where available.
- **Scenario**: driven end-to-end by `run_paris.sh` (same four phases).
- **Forcing**: both TAPOM pars read the 72-h FVM forcing
  (`RESULTS/paris5x5.01.cdf`), so the FVM full run precedes TAPOM.

## 4. Modernization Roadmap
- [x] **Build System**: Port Makefiles from `ifort` $\rightarrow$ `gfortran` (both FVM and TAPOM build with `gfortran`; header-dependency and `$(filter %.f,$^)` fixes applied to the Makefiles).
- [ ] **Paths**: Replace hardcoded `/home/clappier/...` with relative paths or config files. (Study dirs now use symlinks for `DATA`/`DATAE1`/`INPUT`/`DATAJ1`; TAPOM radiation still opens these relative to the CWD.)
- [ ] **I/O**: Modernize `m_cdf.f90` for latest netCDF-Fortran standards.
- [ ] **Viz**: Replace Ferret `.jnl` scripts with a Python (xarray/matplotlib/cartopy) pipeline.
- [ ] **Forcing**: Update NCEP 2005 data to modern ERA5 reanalysis.
