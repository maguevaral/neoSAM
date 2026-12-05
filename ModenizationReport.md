# Modernization Report: SAM Chemical Transport Model Port to gfortran

*This modernized version of the original SAM model (Alain Clappier —
formerly EPFL, now LIVE, UMR 7362 CNRS/Université de Strasbourg) was
edited by Marco Guevara (LIVE, Université de Strasbourg).*

## Objective
The goal was to modernize the SAM Chemical Transport Model by porting the codebase from the Intel Fortran compiler (`ifort`) to the GNU Fortran compiler (`gfortran`).

## Compiler Configuration
The following compiler flags were used to ensure compatibility and performance:

- **gfortran flags**: 
    - `-fdefault-real-8`: Replaces `ifort -r8` to ensure double precision for real variables.
    - `-O2`: Replaces `-fast` for optimization.
    - `-fallow-argument-mismatch`: Added to `TAPOM`'s `GNUmakefile` to allow rank mismatches in NetCDF calls and other legacy Fortran code, which `gfortran` is stricter about than `ifort`.
- **chemc C-parser flags**:
    - `-std=gnu89`: Ensures compatibility with the C89 standard with GNU extensions.
    - `-fcommon`: Resolves multiple definitions of common symbols.

## Changes and Fixes

### 1. TAPOM (Topography and Mesh Generation)
... (rest of TAPOM section)

### 2. FVM (Finite Volume Model)
... (rest of FVM section)

### 3. chemc (C-Parser)
... (rest of chemc section)

### 4. Preprocessors
The preprocessors were ported to `gfortran` with the following general changes:
- **Compiler and Flags**: Updated `Makefile`s to use `gfortran` with `-O2 -fdefault-real-8 -fallow-argument-mismatch`.
- **Precision**: Updated `m_constants.f90` to set `ireals=8` and `iintegers=4` where necessary.
- **String Handling**: Replaced legacy `lnblnk()` calls with the intrinsic `len_trim()` function across multiple files.
- **Fixed-Form Syntax**: Fixed several syntax errors in fixed-form Fortran files (e.g., `GENEPAR.f`) caused by lines exceeding 72 columns.
- **Ported Versions**:
    - `METEO/versionNB.02` -> Built successfully (`premeteo.opt`).
    - `TOPO/versionNB.01` -> Built successfully (`pretopo.opt`).
    - `LANDUSE/versionTM.02` -> Built successfully (`preland.opt`).
    - `TOPOLAND/versionAC.01` -> Built successfully (`pretopo.opt`).

## Test Execution
...

## Conclusion
The porting of the SAM model from `ifort` to `gfortran` is complete. All components (`TAPOM`, `FVM`, and `chemc`) compile successfully on the target environment.
