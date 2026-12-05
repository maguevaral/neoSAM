# SAM Chemical Transport Model

The SAM model is a 3D Chemical Transport Model (CTM) using a Finite
Volume Method (FVM). It is split into two coupled programs:

- **FVM** (`FVM/`) – the host meteorological model. It integrates the
  flow (wind, temperature, humidity, pressure, turbulence) on a
  stretched vertical grid and writes a netCDF forcing file.
- **TAPOM** (`TAPOM/`) – the chemistry/transport module. It reads the
  FVM forcing and adds gas-phase chemistry (RACM), radiation, transport
  and diffusion, with optional aerosols and dry deposition. It writes a
  netCDF results file with the chemical species on the same grid.

The two run over the same domain: TAPOM strips the ghost cells from the
FVM forcing and uses the interior grid, so the meshes match.

## Authors and credits

The original SAM model (the FVM host meteorology and the TAPOM
chemistry/transport module; upstream versions AC.56 and BH.02) was
written by **Alain Clappier** — formerly at EPFL (Lausanne), now at the
Laboratoire Image Ville Environnement (LIVE), Université de Strasbourg.
(The source-file headers and the `read.me` files in `FVM/` and `TAPOM/`
still carry his EPFL-era contact details.)

This repository is an **edited and modernized version** of that model,
edited by **Marco Guevara** (LIVE, Université de Strasbourg): port to
`gfortran` (plus `chemc` with bison), unified build system, end-to-end
FVM → TAPOM coupling with verified test cases (Bogotá and Paris),
pipeline scripts, parameter files, documentation and post-processing
tools. Porting details are in `ModenizationReport.md`.

Both authors are at:

> Laboratoire Image Ville Environnement (LIVE) — UMR 7362
> CNRS / Université de Strasbourg
> 3, rue de l'Argonne — F-67000 Strasbourg, France
> http://imaville.u-strasbg.fr

## Table of contents

- [Authors and credits](#authors-and-credits)
1. [Architecture at a glance](#1-architecture-at-a-glance)
2. [Compilation](#2-compilation)
3. [Repository map](#3-repository-map)
4. [Test cases: Bogotá (plain) vs Paris (full)](#4-test-cases-bogotá-plain-vs-paris-full)
5. [Smoke runs vs 72 h full runs](#5-smoke-runs-vs-72-h-full-runs)
6. [Running the pipeline](#6-running-the-pipeline)
7. [Programs in detail](#7-programs-in-detail)
8. [Inspecting the results](#8-inspecting-the-results)
9. [Runtime notes and troubleshooting](#9-runtime-notes-and-troubleshooting)
10. [Limitations and roadmap](#10-limitations-and-roadmap)

## 1. Architecture at a glance

```
   NCEP / host meteorological data            (optional, via PREPROC/METEO)
            |
            v
   forcing .cdf (FVM format)  +  topography .cdf  +  landuse file
            |                        (all optional; "nothing" = idealized)
            v
  +-----------------------------------------------+
  | FVM  (host meteorology, serial)               |
  |   <case>.par -> fvm.opt                       |
  |   -> RESULTS/<run>.01.cdf                     |
  |   wind, potential temperature, humidity,      |
  |   pressure, turbulence, radiation,            |
  |   surface fluxes                              |
  +------------------------+----------------------+
                           |  "Forcing file name" (meteo)
                           v
  +-----------------------------------------------+
  | TAPOM  (chemistry + tracer transport, serial)|
  |   tapom_<case>.par -> TAPOM.opt              |
  |   -> RESULTS/tapom_<case>.cdf                |
  |   RACM gas-phase chemistry, photolysis,      |
  |   advection + diffusion,                     |
  |   (aerosols / dry deposition: optional)      |
  +------------------------+----------------------+
                           v
                POSPROCESSING (Python scripts)
```

Key coupling facts:

- TAPOM reads the FVM output file as its *forcing* (meteo) file: hourly
  `v1,v2,v3` (wind), `rho`, `hum`, `pt`, `prhyd`/`dp`, `tke`/`cdz`
  (turbulence), `ust`/`tst` (surface-layer scales), `rs` (solar
  radiation), plus the static `x,y,z` coordinates and `topo`.
- Both models size their arrays from a compile-time capacity header
  (`dim.h`: 40×40×30 in both trees); the *actual* grid comes from each
  `.par` at run time.
- FVM writes two ghost-cell layers around the interior domain (a 40×40×30
  interior grid produces 42×42×32 arrays); TAPOM strips them, so the
  chemical grid equals the FVM interior grid.

## 2. Compilation

### 2.1 Prerequisites

- `gcc`, `gcc-fortran` (gfortran), `bison` (only for `chemc`),
- `netcdf` + `netcdf-fortran` (C library and Fortran interface; headers
  in `/usr/include`, linked with `-lnetcdf -lnetcdff`).

On Arch Linux:
`sudo pacman -S --needed gcc gcc-fortran bison netcdf netcdf-fortran`
(this is what `install_sam.sh` / `build_all.sh` run).

### 2.2 Build files

**`FVM/Makefile`** — builds `fvm.opt` (optimized) or `fvm.dbx` (debug):

- `make opt` → `FVM/fvm.opt` with `FFLAGS = -O2 -fdefault-real-8`.
  The `-fdefault-real-8` flag is **mandatory**: the code is compiled in
  double precision; single precision produces numerical failures.
- `make debug` → `FVM/fvm.dbx` with `-g -O0 -fdefault-real-8 -Wall
  -fcheck=all` (objects in `dbx/`).
- `VPATH = code`; the object list `FOBJS` uses a `?` prefix that the
  rules expand to `opt/` or `dbx/`.
- Header-dependency safety net: `$(ALL_OBJS): $(ALL_HEADERS)` makes every
  object depend on every `.h`/`.inc` found in the tree, so editing
  `dim.h` forces a correct full rebuild (the pattern rules alone do not
  track headers, and a stale object silently breaks the array ABI).
- `make clean_opt` / `make clean_dbx` remove binary + objects.

**`TAPOM/GNUmakefile`** — same pattern, builds `TAPOM.opt` / `TAPOM.dbx`:

- Default target is `opt`: `make` → `TAPOM/TAPOM.opt` with
  `FFLAGS = -O2 -fallow-argument-mismatch` (the legacy code passes
  mismatched argument types in places; the flag downgrades those errors).
- `make debug` → `TAPOM.dbx` with `-g -O0`.
- `VPATH` spans eleven source sub-directories: `aerosols`,
  `aerosols/private`, `gaschem`, `gaschem/private`, `main`, `meteo`,
  `radiation`, `radiation/private`, `drydep`, `drydep/private`, `mesh`,
  `transport`, `transport/private`.
- `INCLUDE = -I. -I/usr/include`: the `-I.` makes `TAPOM/dim.h` (at the
  TAPOM root) the header that is actually compiled against.
- Same header safety net and same netCDF links as FVM.

**`TAPOM/gaschem/private/chemc/Makefile`** — builds the `chemc` code
generator (see [§7.3](#73-chemc--gas-mechanism-code-generator)):
`make` compiles the C sources with the bison-generated parser
(`mchemsyntax.y` → `mchemsyntax.c/h`), `CFLAGS=-O -DWITHWAT -std=gnu89
-fcommon`. Only needed when you change the gas-phase mechanism; TAPOM
itself compiles the checked-in generated `gaschem/private/racm.f`.

**PREPROC Makefiles** — each `PREPROC/<tool>/version*/` directory has
its own `Makefile`; `make opt` drops the binary (e.g. `premeteo.opt`,
`pretopo.opt`, `preland.opt`) in that directory. Create the object
directory first if missing: `mkdir -p opt`.

### 2.3 `dim.h` — the array-capacity header

`TAPOM/dim.h` and `FVM/code/dim.h` both declare
`parameter (nxm=40, nym=40, nzm=30)`: the **maximum grid capacity**, not
the run-time grid. Bogotá (40×40×30) uses the full capacity; Paris
(30×30×30) fits inside it.

To run a larger domain you must enlarge `nxm`/`nym`/`nzm` in **both**
headers and then rebuild **both** programs completely. Never trust an
incremental build after a header edit — the safety net above catches
most cases, but when in doubt:

```bash
cd TAPOM && find . -name "*.o" -delete && rm -f TAPOM.opt && make
cd FVM   && make clean_opt && mkdir -p opt && make opt
```

### 2.4 Build commands

One-shot scripts at the repository root:

- `./build_all.sh` — installs dependencies (pacman), then builds chemc →
  TAPOM → FVM (`make clean_opt; make opt`) → the four PREPROC tools
  (`make opt` each; it warns and continues if a preprocessor fails).
  **Note:** the script contains absolute `/home/marco/neoSAM/...` paths —
  adjust them if you clone the repository elsewhere.
- `./install_sam.sh` — dependencies + chemc + TAPOM (`make`) + FVM
  (`make opt`). Does not build the preprocessors.

Manual build (chemc only if you regenerate mechanism code):

```bash
cd TAPOM/gaschem/private/chemc && make    # optional: mechanism changes
cd TAPOM   && make                        # -> TAPOM/TAPOM.opt
cd FVM     && make opt                    # -> FVM/fvm.opt
```

### 2.5 The `MAIN.f90` trap

> **Note – `MAIN.f90` vs `MAINNB.f90`:** the FVM `Makefile` compiles
> `code/MAIN.f90` into `opt/MAIN.o`. The file `code/MAINNB.f90` exists in
> the tree but is **not** referenced by the Makefile and is never built.
> Any fix to the FVM main program must be applied to `MAIN.f90`.
> (A past `ERANGE` crash in the Bogotá case was fixed by initializing
> `zr = 0.` — the solar zenith angle used at night — in `MAIN.f90`;
> the same edit in `MAINNB.f90` has no effect.)

## 3. Repository map

```
neoSAM/
├── build_all.sh              # one-shot build: deps → chemc → TAPOM → FVM → PREPROC×4
├── install_sam.sh            # deps (pacman) + chemc + TAPOM + FVM
├── run_bogota.sh             # Bogotá pipeline: FVM smoke → FVM 72h → TAPOM smoke → TAPOM 72h
├── run_paris.sh              # Paris pipeline (same four phases)
├── NOTES.md                  # original codebase-analysis notes
├── FVM/                      # ── host meteorological model ─────────────────
│   ├── Makefile              #   opt/debug targets, -fdefault-real-8, header safety net
│   ├── code/                 #   Fortran sources. MAIN.f90 is the real main program
│   │                         #   (MAINNB.f90 is dead code — never built; see §2.5).
│   │                         #   MESH.f90 (grid/topo), FORCING.f90 (host forcing),
│   │                         #   DYNAMIC/ADVECTION/DIFFUSION (solver), RADIATION,
│   │                         #   TURBULENCE, SURF_FLU, BCCOLUMN (boundaries),
│   │                         #   TRACER, PRINTRES (netCDF output), m_cdf (CDF helper)
│   ├── DATA/                 #   radiation & surface lookup tables (symlinked into
│   │                         #   every study dir as DATA)
│   └── read.me               #   upstream version notes (versionAC.56)
├── TAPOM/                    # ── chemistry / transport module ──────────────
│   ├── GNUmakefile           #   same build pattern as FVM/Makefile
│   ├── dim.h                 #   array-capacity header (40×40×30) — rebuild after edits
│   ├── main/                 #   t_main.f (driver), t_trpchem.f (coupled transport+
│   │                         #   chemistry), t_printcdf.f (netCDF output), t_meteo.f &
│   │                         #   remetfile_new.f90 (forcing reader), t_emis.f
│   │                         #   (emissions), t_toolbox.f (incl. checkfilename),
│   │                         #   t_icchem (initial chemistry), t_landuse
│   ├── meteo/                #   interpolation of the FVM forcing onto the TAPOM grid
│   ├── mesh/ transport/      #   grid setup; advection (trpX/trpY/trpZ, ppm, delt3D…)
│   ├── gaschem/              #   gas-phase chemistry driver (t_chem.f)
│   │   └── private/          #   RACM mechanism (racm.f — generated by chemc),
│   │                         #   photolysis rates (phorat), gongcho solver, chemc/
│   ├── radiation/            #   photolysis rates, solar geometry, cloud transmission
│   ├── aerosols/             #   ISORROPIA aerosol module (switched OFF in the tests)
│   ├── drydep/               #   dry deposition (switched OFF in the tests)
│   ├── includes/             #   additional include files
│   ├── INPUT/                #   per-species photolysis data files (.dat, ~25 species)
│   ├── DATAE1/               #   radiation data: ATM, GRIDS, NO2, O2, O3, SO2, SUN, wmo85
│   ├── DATAJ1/               #   absorption (ABS) and quantum-yield (YLD) tables
│   ├── DATAS1/               #   dry-deposition resistance sets (unused while OFF)
│   └── read.me               #   upstream version notes (versionBH.02)
├── PREPROC/                  # ── input-file generators (optional tools) ────
│   ├── METEO/versionNB.02/   #   NCEP/MM5/FVM data → FVM-format forcing .cdf
│   │                         #   (binary premeteo.opt; example test.par)
│   ├── TOPO/versionNB.01/    #   → topography .cdf (binary pretopo.opt; examples
│   │                         #   bogota.par, alsace.par; CITIES_LIST)
│   ├── LANDUSE/versionTM.02/ #   GLC2000 land-cover → landuse/control file
│   │                         #   (binary preland.opt; example basel.par)
│   ├── TOPOLAND/versionAC.01/#   combined topo+landuse generator (pretopo.opt)
│   └── Preprocs.doc          #   binary Word document — not readable in this env
├── Studies/
│   ├── Bogota5x5/            #   plain test case: pars, topo, RESULTS/
│   └── Paris5x5/             #   full test case: pars, topo, NCEP forcing, RESULTS/
├── POSPROCESSING/            #   Python post-processing (run with `uv run`; see its README)
└── src/neosam/               #   placeholder (hello-world; unused)
```

Study-directory layout (both cases):

```
Studies/<case>/
├── *.par                     # parameter files (see §4 and §7)
├── topo5x5-<case>.cdf        # topography (Bogotá: 40×40 zeros; Paris: real terrain)
├── 20050619.nc               # Paris only: preprocessed NCEP forcing (77 MB)
├── DATA DATAE1 INPUT DATAJ1  # symlinks → FVM/DATA and TAPOM data dirs (run scripts)
├── RESULTS/                  # all model outputs: .cdf files, .mes logs, .par copies
└── tapom.mes                 # TAPOM run log (contains binary bytes — use grep -a)
```

## 4. Test cases: Bogotá (plain) vs Paris (full)

Two 5×5 km test cases are provided under `Studies/`, both driven through
the whole FVM → TAPOM pipeline:

| Case | Directory | FVM grid | TAPOM grid | Character |
|------|-----------|----------|------------|-----------|
| **Bogotá** | `Studies/Bogota5x5` | 40×40×30 @ 5 km | 40×40×30 | **plain** — self-contained, idealized inputs |
| **Paris** | `Studies/Paris5x5` | 30×30×30 @ 5 km | 30×30×30 | **full** — real terrain + NCEP forcing |

### Bogotá — the *plain* case

Runs with zero external data dependencies; every "not provided" input
falls back to a clean, physically neutral default:

- **Topography:** the FVM par sets `Name of the topography file … =
  nothing` → flat domain. (The TAPOM par instead reads
  `topo5x5-bogota.cdf`, a 40×40 file of zeros — the two agree.)
- **Landuse:** `nothing` in both models (dry deposition stays OFF).
- **Host forcing:** `Forcing file name = nothing` → the FVM domain is
  *self-driven*: it evolves from the initial wind/temperature/humidity
  profiles in the par, forced only by the diurnal solar-radiation cycle
  (radiation switch ON, 30-min radiation time step).
- **Initial state:** uniform 3 m/s westerly wind (270°), 293 K potential
  temperature, 50 % RH at the surface.
- **Chemistry:** RACM gas-phase mechanism (76 species) with radiation ON,
  aerosols and dry deposition OFF; manual NO/CO/HC₃ emissions at cell
  (1,1,1) (see [§7.2](#72-tapom--chemistry--transport-module)).

### Paris — the *full* case

- **Topography:** `topo5x5-paris.cdf` (real terrain) used by both FVM
  and TAPOM.
- **Host forcing:** `Forcing file name = 20050619.nc` — a preprocessed
  NCEP file (32×32×32 grid, 73 hourly records for 19 June 2005, same
  variable set as FVM output). FVM relaxes toward it using the per-face,
  per-level weights of the `Forcing boundary conditions` block.
- **Latitude/longitude:** 48.1 N / 1.1 E; TAPOM time zone `+02 00`
  (summer, Paris).
- Same chemistry setup as Bogotá (RACM ON, radiation ON, aerosols and
  deposition OFF, manual emissions).

> **Legacy par blocks (both cases):** the `Host topo files`, `Host
> landuse files` and `Host model files` directory blocks, and the
> `Name of the control file` entry (Paris: `control5x5-paris.cdf`), are
> **not read by the current FVM code** — no source matches those
> keywords. Only the single-file entries (`Name of the topography file`,
> `Name of the landuse file`, `Forcing file name`) are parsed. They are
> kept for historical compatibility; do not rely on them.

Both cases keep the "runnable without detailed inputs" philosophy: the
plain mode of each program (TAPOM `meteo = nothing`, FVM
`topo = nothing` / `forcing = nothing`) is enough to produce a
physically sensible run.

## 5. Smoke runs vs 72 h full runs

Every case is run at two durations, in four pipeline phases:

**Smoke = 6-hour validation run** (`Duration of the simulation` =
`0 06 00`):

- Purpose: catch setup errors — par syntax, missing files, wrong paths,
  crashes, NaN blow-ups — in minutes instead of hours, before spending
  time on the long run.
- The FVM smoke par is *generated* from the full par by the run script,
  changing **only the duration line**:
  ```bash
  cp Bogota.plain.par Bogota.smoke.par
  sed -i 's/03 00 00/00 06 00/' Bogota.smoke.par
  ```
- The TAPOM smoke pars are standalone files (`tapom_<case>_smoke.par`)
  with the same physics switches as the 72-h par and a 6-h clock.
- Outputs: FVM `RESULTS/<case>.smoke.01.cdf` (Bogotá 30 MB, Paris 18 MB);
  TAPOM `RESULTS/tapom_<case>_smoke.cdf` (Bogotá 11 MB, Paris 6 MB).
- A clean smoke run with physically sane fields is the gate for the 72-h
  run.

**72 h full = 3-day production run** (`Duration of the simulation` =
`03 00 00` in the FVM pars, `3 00 00` in the TAPOM pars):

- Captures three full diurnal cycles: photochemical ozone build-up and
  decay, boundary-layer evolution, and plume advection across the whole
  domain. 73 hourly records (print time step 60 min), 19–22 June 2005.
- Outputs: FVM `RESULTS/Bogota.plain.01.cdf` (302 MB) /
  `RESULTS/paris5x5.01.cdf` (173 MB); TAPOM
  `RESULTS/tapom_bogota_72h.cdf` (108 MB) /
  `RESULTS/tapom_paris_72h.cdf` (61 MB).
- Wall-clock on this machine (one core per run): FVM smoke ≈ 1 min, FVM
  72 h ≈ 25 min, TAPOM smoke ≈ 5 min, TAPOM 72 h ≈ 40 min.

| | smoke | 72 h full |
|---|---|---|
| Duration (par) | `0 06 00` | `03 00 00` / `3 00 00` |
| netCDF records | 7 | 73 |
| Purpose | validation gate | production / science |
| Diurnal cycles | none | 3 |

**Verified science in the 72-h runs** (reference values):

- Bogotá TAPOM: O₃ rises 20.6 → 54.5 ppb with the correct diurnal phase
  (minimum pre-dawn 04–06 local, peak 16–18 local); the emitted CO is
  advected from the source (x = 1) to the downwind edge (x = 40, +17.3
  ppb) while the reactive HC₃ stays localized near the source — the
  inert-vs-reactive contrast proves chemistry and transport are coupled.
- Paris TAPOM: O₃ daily maxima 52–59 ppb.
- Both FVM forcings: zero NaN/inf values over the full record.

**Which forcing each TAPOM par reads:**

- Bogotá: smoke par ← `RESULTS/Bogota.smoke.01.cdf`; 72-h par ←
  `RESULTS/Bogota.plain.01.cdf`.
- Paris: **both** TAPOM pars ← `RESULTS/paris5x5.01.cdf` (the 72-h
  forcing), so the FVM full run must happen before the TAPOM phases; the
  smoke run simply integrates its first 6 hours.
- `tapom_paris_norad.par` is a diagnostic variant with radiation **OFF**
  (6-h clock). It is not referenced by `run_paris.sh`; it exists to
  isolate radiation-related failures. Because its results-file name is
  the same as the smoke par's, running it after a smoke run produces
  `tapom_paris_smoke.01.cdf` (suffix auto-increment, see §6.4).

## 6. Running the pipeline

### 6.1 Pipeline scripts

The easiest way to run a whole case end-to-end is the provided script:

```bash
./run_bogota.sh    # Bogotá: FVM smoke -> FVM 72h -> TAPOM smoke -> TAPOM 72h
./run_paris.sh     # Paris:  FVM smoke -> FVM 72h -> TAPOM smoke -> TAPOM 72h
```

Each script runs four phases in order and stops on the first error
(`set -e`). It also creates the required symlinks (§6.3) and the smoke
par from the full par (§5). Results are written to `<case>/RESULTS/`.

| Phase | Bogotá command (from `Studies/Bogota5x5`) | Output |
|-------|-------------------------------------------|--------|
| 1. FVM smoke | `fvm.opt Bogota.smoke.par` | `RESULTS/Bogota.smoke.01.cdf` |
| 2. FVM full | `fvm.opt Bogota.plain.par` | `RESULTS/Bogota.plain.01.cdf` |
| 3. TAPOM smoke | `TAPOM.opt tapom_bogota_smoke.par` | `RESULTS/tapom_bogota_smoke.cdf` |
| 4. TAPOM full | `TAPOM.opt tapom_bogota_72h.par` | `RESULTS/tapom_bogota_72h.cdf` |

(Paris equivalents: `paris5x5.smoke.par` / `paris5x5.par`,
`tapom_paris_smoke.par` / `tapom_paris_72h.par`.)

### 6.2 Running the pieces by hand

The model always takes its parameter file (`.par`) as a **required
argument**, and the path inside the par is resolved relative to the
**current working directory**, so always run from the study directory.

```bash
cd Studies/Bogota5x5

# --- FVM (meteorology) ---
/home/marco/neoSAM/FVM/fvm.opt Bogota.smoke.par    # 6-h smoke forcing
/home/marco/neoSAM/FVM/fvm.opt Bogota.plain.par    # 72-h forcing

# --- TAPOM (chemistry) ---
# TAPOM recurses deeply in the chemistry solver: give it a large stack.
ulimit -s unlimited
/home/marco/neoSAM/TAPOM/TAPOM.opt tapom_bogota_smoke.par   # 6-h chemistry
/home/marco/neoSAM/TAPOM/TAPOM.opt tapom_bogota_72h.par     # 72-h chemistry
```

> `fvm.opt` derives the run name from the par file name, so pass the par
> as a bare file name (not an absolute path) and run from the study dir.

There is no MPI or OpenMP anywhere in the repository: one run = one core,
all components serial. To use multiple cores, run different *cases*
(e.g. the Bogotá and Paris pipelines) concurrently.

### 6.3 Required symlinks in every study directory

TAPOM's radiation routine opens its data files **relative to the current
working directory**, so any study directory that runs TAPOM with radiation
ON needs these symlinks (the run scripts create them automatically):

```bash
ln -sfn /home/marco/neoSAM/FVM/DATA    Studies/<case>/DATA
ln -sfn /home/marco/neoSAM/TAPOM/DATAE1 Studies/<case>/DATAE1
ln -sfn /home/marco/neoSAM/TAPOM/INPUT  Studies/<case>/INPUT
ln -sfn /home/marco/neoSAM/TAPOM/DATAJ1 Studies/<case>/DATAJ1
```

### 6.4 Output-file naming (auto-increment)

Neither model overwrites an existing output:

- FVM (`GENEPAR.f90`): the run name is the par basename with `.01`
  appended (`Bogota.plain.par` → `Bogota.plain.01.cdf/.par/.mes`); if
  that file already exists, the next free number is used (`.02`, …).
- TAPOM (`t_toolbox.f:checkfilename`): same idea for the results file —
  if `RESULTS/tapom_x.cdf` exists, it writes `tapom_x.01.cdf`, and aborts
  after 100 collisions.

So re-running a par never destroys previous results; it just shifts the
suffix. The FVM also copies its par into `RESULTS/` with the same suffix.

### 6.5 Parameter-file gotchas

- A section **keyword line is always immediately followed by its value
  line** (no comment or blank line in between).
- Grid blocks are terminated by a line of `=` characters; species lists
  are terminated by a blank line (emissions/initial conditions) or by a
  line containing `*` (printed species).
- Lines beginning with `!` are comments for the `ckisub`-based parsers,
  but to be safe keep all comments outside the value blocks.
- Fixed-form `.f` sources have a 72-column limit.
- TAPOM par comment lines must **never** contain a parser keyword
  substring (e.g. `Grid cell dimensions in X/Y/Z`, `Name of the
  topography file`, `Emissions maximum and minimum`, `Local time
  correction`, the exact `X time step` phrases). Hyphenated variants such
  as `Dry-deposition time step` are safe.
- Some par files contain non-UTF-8 bytes (ISO-8859 `°` symbols): use
  `grep -a` when searching them.

## 7. Programs in detail

### 7.1 FVM — host meteorological model

Solves the non-hydrostatic anelastic mesoscale flow equations on a
stretched z-grid, with optional radiation, turbulence and surface-flux
calculations. Writes the hourly netCDF forcing read by TAPOM.

**Invocation:** `fvm.opt <case>.par` (bare par name, run from the study
directory). Binary: `FVM/fvm.opt` (built with `-fdefault-real-8`).

**Inputs**

- The `.par` file (everything below is driven from it).
- Topography file (optional): `Name of the topography file or mesh file
  (input)` — `nothing` (flat), or a `.topo` / `.mesh` / `.cdf` file
  (the extension selects the reader in `MESH.f90`).
- Forcing file (optional): `Forcing file name` — `nothing` (self-driven
  domain) or an FVM-format netCDF (e.g. Paris `20050619.nc`, or output
  of `PREPROC/METEO`). The `Forcing boundary conditions` block (6 faces
  × 5 levels of ratios) weights the relaxation toward it.
- Landuse file (optional): `Name of the landuse file` — parsed by
  `SURF_FLU.f90`; `nothing` disables surface-type dependence.
- `DATA/` symlink (radiation and surface lookup tables).
- Initial profiles (in the par): wind speed/direction/altitude,
  potential temperature, relative humidity.

**Outputs** (into the par's `Directory name for the output files`,
here `RESULTS/`)

- `<runname>.<NN>.cdf` — the forcing/results file (NN = `.01` first).
- `<runname>.<NN>.par` — copy of the parameter file actually used.
- `<runname>.<NN>.mes` — run log.
- Variables (34): coordinates and statics `x y z lon lat alt topo dzc`;
  time stamps `time date0 hour0`; dynamics `v1 v2 v3` (wind components),
  `pt` (potential temperature), `hum` (absolute humidity), `rho`,
  `pr prhyd pthyd` (pressure), `dp`; turbulence `tke cdz`; surface
  sources `srex_tot srex_sens srex_bui` (W/m²); surface-layer scales
  `ust tst` (read by TAPOM as ustar/tstar), `wdir`; radiation `rs`
  (solar radiation, W/m²) and `zr` (solar zenith angle, rad);
  diagnostics `diva divb` (divergence after/before pressure correction);
  passive-tracer slots `c1`… (named in `PRINTRES.f90`, zero in these
  test runs).

**Main par parameters** (keyword → Bogotá plain → Paris full)

- `Grid cell dimensions in X/Y direction [km]`: `40 5.` / `30 5.` —
  number of cells and cell size; block ends with an `=` line.
- `Grid cell dimensions in Z direction [m]`: pairs `n dz` (n layers of
  dz metres); Bogotá: 27 stretched layers 40→960 m plus `3 1000`
  (30 layers total).
- `Latitude and longitude of the grid [deg]`: `3.8 -75.` / `48.1 1.1`.
- `Boundary conditions (1 Fixed pressure, 2 Zero gradient pressure,
  3 Wall, 4 Open, 5 Column)`: both cases `2 2 2 2 3 1` (W E S N
  bottom top) — zero-gradient lateral, wall bottom, fixed-pressure top.
- `Forcing boundary conditions`: 5 rows × 6 faces of nudging ratios
  (laterals `1./0.2/0./0./0.`, top `1./0.8/0.6/0.4/0.2`, bottom all 0).
- `Date of start (UTC) [day month year hour]`: `19 06 2005 00` (both).
- `Duration of the simulation [day hour mn]`: `03 00 00` (full) /
  `00 06 00` (smoke).
- `Print time step [min]`: `60` — one record per hour.
- `Radiation time step [min]`: `30`.
- `Maximum/Minimum possible time step [s]`: `30` / `.1` — the dynamic
  integrator's dt is clamped between these.
- `Wind` / `Hydrostatic temperature` / `Humidity` profile blocks:
  initial atmosphere (Bogotá: 3 m/s @ 270°, θ = 293 K, RH 50 %).
- `Directory name for the output files`: `RESULTS/`.
- `Calculation switches` (all `1` in both cases): Radiation
  calculation; Anelastic calculation (1 = anelastic, 0 = incompressible);
  Turbulence calculation; Surface flux calculation.

**Plain vs full alternatives:** plain = `topo nothing` + `forcing
nothing` + `landuse nothing` + uniform initial profiles (self-driven,
reproducible anywhere); full = real `topo5x5-paris.cdf` + NCEP forcing
`20050619.nc`. The physics switches and numerics are identical.

### 7.2 TAPOM — chemistry / transport module

Advects and diffuses chemical species on the FVM grid and computes
gas-phase chemistry with the RACM mechanism (76 species; names in
`gaschem/private/racm.f`, `subsname`), driven by photolysis rates from
solar geometry and cloud-free transmission. Optionally runs ISORROPIA
aerosol chemistry and dry deposition (both OFF in the test cases).

**Invocation:** `ulimit -s unlimited; TAPOM.opt <case>.par` from the
study directory (deep recursion in the chemistry solver; relative par
paths and data symlinks require the study dir as CWD). Log: `tapom.mes`
in the CWD.

**Inputs**

- The `.par` file (sections below).
- **Host meteorology** (required for coupled runs): `Forcing file name
  (forcing file = meteo file, 'nothing' if none)` → an FVM output `.cdf`.
  TAPOM reads wind, density, humidity, potential temperature, pressure,
  TKE/`cdz`, `ust`/`tst`, `rs`, coordinates and topo from it, and strips
  the ghost cells (`meteo/remetfile_new.f90`, `main/t_meteo.f`).
  `nothing` selects the idealized *plain mode* (internally generated
  meteo) — the fallback that keeps the model runnable without detailed
  inputs.
- **Topography:** `Name of the topography file or mesh file (input)
  [.topo, .mesh or .cdf]` → `topo5x5-<case>.cdf` (both test cases).
- **Landuse:** `Name of the landuse netcdf file` → `nothing` in both
  test cases (needed only for dry deposition).
- **Radiation data** (symlinked dirs, opened relative to CWD): `INPUT/`
  (per-species photolysis `.dat`), `DATAE1/` (ATM, GRIDS, NO2, O2, O3,
  SO2, SUN, wmo85), `DATAJ1/` (ABS/YLD tables). `DATAS1/` holds
  deposition resistance sets (unused while deposition is OFF).
- **Emissions:** either gridded `xxx.cdf` files (`Names of the emissions
  files`) or the manual in-par mechanism `defemi` (`nothing` selects it).

**Outputs**

- `RESULTS/tapom_<case>[_smoke|_72h].cdf` (auto-suffix on collision).
- Variables: `time X Y Z` (interior grid), statics `xpos ypos zpos topo`,
  `rs` (solar radiation) and `zr` (solar zenith angle, rad), plus every
  species listed under `Species to be printed` in **ppb**. Test pars
  print: `O3 NO NO2 HNO3 HCHO CO HC3 PAN`.
- `tapom.mes` run log.

**Main par sections and parameters**

- *Mesh characteristics:* `Grid cell dimensions in X/Y direction [km]`
  (`40 5.0` / `30 5.0`, `=`-terminated); `Emissions and meteorological
  time step [mn]` = `60.` (must match the host file's hourly records).
- *Calculation control parameters:* `Date of start (UTC)` = `19 06 2005
  00`; `Duration of the simulation [day hour mn]` = `3 00 00` (full) /
  `0 06 00` (smoke); `Time zone (Local time - UTC)` = `-05 00` Bogotá /
  `02 00` Paris; `Print time step [mn]` = `60.`.
- *Initial and boundary conditions:* `Name of the input restart file` /
  `Name of the output restart file` (`nothing` = start from / don't
  write IC); initial species profiles (generic urban: O₃ ≈ 30 ppb,
  NOx ≈ 1 ppb, CO ≈ 2 ppm, biogenic/anthropogenic VOC mix); no lateral
  BC file (zero-gradient closure).
- *Host meteorology:* `Forcing file name` (see Inputs).
- *Emissions (manual `defemi`):*
  - `Names of the emissions files (xxx.cdf), factor (x.x)` → `nothing
    1.00` (the factor token is required by the parser).
  - `Emissions time repartition`: 24 hourly coefficients per species
    (flat `1` for NO, CO, HC₃ so the whole 00–03 June UTC window is
    emitted); blank-line terminated.
  - `Emissions maximum and minimum`: one source cell
    `(1,1,1) = x y z` with (min max) pairs per species in the same
    order: `1 1 1 0. 300. 0. 1500. 0. 600.` → NO 300, CO 1500, HC₃ 600
    (arbitrary units; rate = (max−min)·coef+min, converted to ppm/s by
    face-area/volume/3600/1000; the par comment derives ≈ 7.5 / 37.5 /
    15.0 ppb/h). Blank-line terminated.
  - `Local time correction [hour mn]` = `00 00` (**mandatory** — an
    uninitialized correction would make the hourly lookup garbage).
- *Dry Deposition:* `Name of the landuse netcdf file` (`nothing`).
- *Results files:* `Name of the results file`; `Species to be printed`
  (`*`-terminated list).
- *Calculation switches* (yes/no): gas chemistry **yes** (RACM — the
  core of the test); aerosol chemistry **no** (ISORROPIA); optical
  thickness **no** (needs aerosols); dry deposition **no** (needs
  landuse + resistances); radiation **yes** (required for any
  photochemistry); transport **yes**; diffusion **yes**.

**Plain vs full alternatives:** emissions (manual in-par `defemi` vs
gridded `xxx.cdf` inventories), meteo (idealized `nothing` vs FVM
forcing file), topography/landuse (`nothing` vs real files), and
deposition/aerosols (OFF vs ON once landuse is provided). The shipped
test cases use: FVM forcing + zero-topography Bogotá terrain / real
Paris terrain, manual emissions, gas chemistry only.

### 7.3 chemc — gas-mechanism code generator

`TAPOM/gaschem/private/chemc/` holds a small C program (with a bison
parser) that reads a gas-phase mechanism description and generates the
Fortran routines computing reaction constants, reaction rates, and
production/loss terms for every species:

```bash
cd TAPOM/gaschem/private/chemc
make                                        # build the chemc binary
./chemc -gongcho racm.inp racm.f gongcho.inc  # generate the mechanism unit
```

Mechanism inputs shipped: `racm.inp`, `racm76n.inp` (the 76-species RACM
used by the tests), `racm76n_martin.inp`, plus photolysis variants
(`racm_phorat.f`, `gongcho_phorat.inc`). The generated unit checked into
the tree is `TAPOM/gaschem/private/racm.f` (compiled as `racm.o` by
TAPOM's Makefile). **You only need to run chemc when changing the
mechanism**; the default build uses the checked-in `racm.f` as-is.
`output_subroutine.f` and `mcheminp.c`/`mchemparse.c`/`mchemsyntax.*`
are the generator's own sources.

### 7.4 PREPROC — input-file generators (optional)

Four standalone Fortran tools, each in its own `version*/` directory
with a `Makefile` (`make opt` → binary in that directory) and example
pars. They are **only needed to create inputs for a new domain** — the
two shipped test cases come with ready-made pars and `.cdf` inputs.
(The historical documentation `PREPROC/Preprocs.doc` is a binary Word
file and cannot be read in this environment.)

- **METEO** (`versionNB.02` → `premeteo.opt`): converts NCEP reanalysis,
  MM5 or existing FVM output into the FVM-format forcing `.cdf`
  (readers `preinpNCEP.f90`, `preinpMM5.f`, `preinpFVM.f90`;
  interpolation in `INTERP.f90`). Example: `test.par` (HCMC domain,
  30×30 @ 1.5 km). This is how Paris' `20050619.nc` was produced.
- **TOPO** (`versionNB.01` → `pretopo.opt`): builds topography `.cdf`
  files for a FVM/TAPOM grid from a host elevation dataset; par defines
  the same grid blocks as the FVM par (example `bogota.par`: 55×55 @ 1 km
  with a stretched Z list; also `alsace.par`, `CITIES_LIST`).
- **LANDUSE** (`versionTM.02` → `preland.opt`): maps GLC2000 land-cover
  (`m_glc2000.f90`) onto the model grid and writes the landuse/control
  file (example `basel.par`, 30×30 @ 3.5 km).
- **TOPOLAND** (`versionAC.01` → `pretopo.opt`): combined
  topography + landuse generator (example `basel.par`; includes a
  `ferret.jnl` plotting helper).

Note: TOPO and TOPOLAND produce binaries with the same name
(`pretopo.opt`) in different directories.

### 7.5 POSPROCESSING — post-processing

Python scripts (`ContoursMeanTimeSurfacelevel.py`, `VariablesList.py`)
that plot/average the netCDF results (e.g. time-mean surface-level
contours). Run them with `uv run`; see `POSPROCESSING/README.md`.

## 8. Inspecting the results

The results are netCDF files; use `ncdump` / `ncgen` (both in `/usr/bin`)
to inspect them:

```bash
ncdump -h Studies/Bogota5x5/RESULTS/tapom_bogota_72h.cdf   # header only
ncdump -v O3 Studies/Bogota5x5/RESULTS/tapom_bogota_72h.cdf
```

Conventions: dimensions are `(time, Z, Y, X)` in FVM output and
`(time, X, Y, Z)` in TAPOM output, with `time` UNLIMITED; `time` is
seconds since the start of the run (FVM) / the same convention in TAPOM;
species are in ppb; `zr` is the solar zenith angle in radians; `ust`/`tst`
in the FVM file are the surface-layer scales ustar/tstar that TAPOM reads.
The FVM file carries two ghost-cell layers (42×42×32 for a 40×40×30
domain); the TAPOM file carries the interior grid only.

## 9. Runtime notes and troubleshooting

- **Stack:** always `ulimit -s unlimited` before TAPOM (deep recursion in
  the chemistry solver); FVM does not need it.
- **Binary-ish logs:** TAPOM/FVM `.mes` files can contain stray binary
  bytes — search them with `grep -a` or `strings`.
- **Benign warnings:** leading `IEEE_INVALID_FLAG/UNDERFLOW/DENORMAL`
  notes and `divergence not equal to zero` warnings (values ≤ ~1e-3) are
  float rounding artifacts and also appear in the verified reference
  runs.
- **`ERANGE`/crash at startup in FVM:** historically caused by an
  uninitialized night-time solar zenith angle; fixed by `zr = 0.` in
  `FVM/code/MAIN.f90` — make sure your tree has that fix (§2.5).
- **Phantom NaNs / zero cell volumes after a grid change:** almost always
  stale objects compiled against an old `dim.h` — do the full clean
  rebuild of §2.3.
- **`File ... exists.` messages:** normal — the auto-increment suffix of
  §6.4 at work.
- **Wrong output location / missing data files:** you are not running
  from the study directory, or the symlinks of §6.3 are missing.

## 10. Limitations and roadmap

Current state of the shipped test cases:

- **Serial only** — no MPI/OpenMP anywhere; parallelize by running
  several cases concurrently (a WRF-style MPI port would be a major
  effort).
- **Gas-phase chemistry only** (RACM): aerosol chemistry (ISORROPIA) and
  dry deposition are implemented in the code but switched OFF; enabling
  them needs landuse files and the `DATAS1` resistance sets.
- **Manual emissions:** flat-diurnal NO/CO/HC₃ at a single cell; real
  gridded inventories (`xxx.cdf` emissions files) are the next step, and
  hourly traffic-type profiles would replace the flat coefficients.
- **Paris upgrades pending:** landuse/deposition/aerosol activation once
  a Paris landuse file is built (PREPROC/LANDUSE).
- `tapom_paris_norad.par` (radiation OFF) is a diagnostic leftover, not
  part of the pipeline.
