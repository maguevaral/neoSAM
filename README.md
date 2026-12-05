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

## Modernization
The codebase has been modernized to be compatible with `gfortran`.

### Compilation
To compile the project, ensure you have `gfortran`, `bison`, and `netcdf`
(including the Fortran interface `netcdff`) installed.

#### Compile TAPOM
```bash
cd TAPOM
make
```
A clean rebuild (recommended after editing `dim.h` or any header) is:
```bash
cd TAPOM
find . -name "*.o" -delete; rm -f TAPOM.opt; make
```
This produces `TAPOM/TAPOM.opt`.

#### Compile FVM
```bash
cd FVM
make opt
```
This produces `FVM/fvm.opt`.

> **Note – `MAIN.f90` vs `MAINNB.f90`:** the FVM `Makefile` compiles
> `code/MAIN.f90` into `opt/MAIN.o`. The file `code/MAINNB.f90` exists in
> the tree but is **not** referenced by the Makefile and is never built.
> Any fix to the FVM main program must be applied to `MAIN.f90`.

#### Compile chemc
```bash
cd TAPOM/gaschem/private/chemc
make
```

## Test cases

Two 5x5 km test cases are provided under `Studies/`, both driven through
the whole FVM → TAPOM pipeline:

| Case | Directory | Inputs | FVM grid | TAPOM grid |
|------|-----------|--------|----------|------------|
| **Bogotá** (plain) | `Studies/Bogota5x5` | self-contained / plain | 40x40x30 | 40x40x30 |
| **Paris** (full)    | `Studies/Paris5x5`  | full inputs  | 30x30x30 | 30x30x30 |

- **Bogotá** is the *plain* case: no landuse file, no detailed boundary
  conditions, flat topography (`topo5x5-bogota.cdf` = 40x40 zeros). Every
  input that is not provided falls back to a clean, physically neutral
  default, so the run needs no external data beyond the repo.
- **Paris** is the *full* case: real topography and the detailed input
  files are used wherever available.

Both cases keep the "runnable without detailed inputs" philosophy: the
plain mode of each program (`meteo = nothing` for TAPOM, zero topography
for FVM) is enough to produce a physically sensible run.

## Execution

The easiest way to run a whole case end-to-end is the provided script:

```bash
./run_bogota.sh    # Bogotá: FVM smoke -> FVM 72h -> TAPOM smoke -> TAPOM 72h
./run_paris.sh     # Paris:  FVM smoke -> FVM 72h -> TAPOM smoke -> TAPOM 72h
```

Each script runs four phases in order and stops on the first error
(`set -e`). Results are written to `<case>/RESULTS/`.

### Running the pieces by hand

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

### Required symlinks in every study directory

TAPOM's radiation routine opens its data files **relative to the current
working directory**, so any study directory that runs TAPOM with radiation
ON needs these symlinks (the run scripts create them automatically):

```bash
ln -sfn /home/marco/neoSAM/FVM/DATA    Studies/<case>/DATA
ln -sfn /home/marco/neoSAM/TAPOM/DATAE1 Studies/<case>/DATAE1
ln -sfn /home/marco/neoSAM/TAPOM/INPUT  Studies/<case>/INPUT
ln -sfn /home/marco/neoSAM/TAPOM/DATAJ1 Studies/<case>/DATAJ1
```

### Parameter-file gotchas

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

## Inspecting the results

The results are netCDF files; use `ncdump` / `ncgen` (both in `/usr/bin`)
to inspect them:

```bash
ncdump -h Studies/Bogota5x5/RESULTS/tapom_bogota_72h.cdf   # header only
ncdump -v O3 Studies/Bogota5x5/RESULTS/tapom_bogota_72h.cdf
```

Conventions: dimensions are `(time, Z, Y, X)` with `time` UNLIMITED;
`time` is seconds since the start of the run; species are in ppb; the
TAPOM output `zr` variable is the solar zenith angle in radians.

Note: TAPOM logs can contain binary bytes — use `grep -a` / `strings` to
search them. The leading `IEEE_INVALID_FLAG/UNDERFLOW/DENORMAL` note and
the `divergence not equal to zero` warnings (values ≤ ~1e-3) are benign
float32 rounding and also appear in the verified reference runs.

## Processed output

See `POSPROCESSING/README.md` for the post-processing utilities.