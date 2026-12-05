#!/bin/bash
set -e

echo "Starting SAM Build Workflow..."
echo "============================"

# 1. Install dependencies
echo "Step 1: Installing dependencies..."
sudo pacman -S --needed gcc gcc-fortran bison netcdf netcdf-fortran
echo "Dependencies installed."

# 2. Compile chemc
echo "Step 2: Compiling chemc..."
cd /home/marco/neoSAM/TAPOM/gaschem/private/chemc
make
echo "chemc built."

# 3. Compile TAPOM
echo "Step 3: Compiling TAPOM..."
cd /home/marco/neoSAM/TAPOM
make
echo "TAPOM built."

# 4. Compile FVM
echo "Step 4: Compiling FVM..."
cd /home/marco/neoSAM/FVM
# Note: FVM must be compiled with the target grid size. 
# This script assumes the current dim.h is correct for the desired test case.
make clean_opt 2>/dev/null || true
mkdir -p opt
make opt
echo "FVM built."

# 5. Compile Preprocessors (Phase 4 of the plan)
# These are ported to gfortran in the porting phase.
PREPROCS=("PREPROC/METEO/versionNB.02" "PREPROC/TOPO/versionNB.01" "PREPROC/LANDUSE/versionTM.02" "PREPROC/TOPOLAND/versionAC.01")

for p in "${PREPROCS[@]}"; do
    echo "Compiling $p..."
    cd "/home/marco/neoSAM/$p"
    mkdir -p opt
    make opt || echo "Warning: $p build failed. (This is expected until Phase 4 is complete)"
done

echo "============================"
echo "Build process completed."
echo "Binaries: /home/marco/neoSAM/TAPOM/TAPOM.opt, /home/marco/neoSAM/FVM/fvm.opt, etc."
