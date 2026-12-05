# SAM Chemical Transport Model

The SAM model is a 3D Chemical Transport Model (CTM) using a Finite Volume Method (FVM).

## Modernization
The codebase has been modernized to be compatible with `gfortran`.

### Compilation
To compile the project, ensure you have `gfortran`, `bison`, and `netcdf` (including the Fortran interface `netcdff`) installed.

#### Compile TAPOM
```bash
cd TAPOM
make
```

#### Compile FVM
```bash
cd FVM
make opt
```

#### Compile chemc
```bash
cd TAPOM/gaschem/private/chemc
make
```

## Execution
The model typically requires a parameter file (`.par`) to run.
Example:
```bash
cd Studies/Bogota5x5
/home/marco/neoSAM/FVM/fvm.opt Bogota.par
```
Note: Ensure that all required input files (topography, forcing, etc.) are present in the paths specified in the `.par` file.
