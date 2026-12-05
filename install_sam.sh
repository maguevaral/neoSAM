#!/bin/bash
set -e

echo "Installing dependencies..."
sudo pacman -S --needed gcc gcc-fortran bison netcdf netcdf-fortran

echo "Compiling chemc..."
cd /home/marco/neoSAM/TAPOM/gaschem/private/chemc
make

echo "Compiling TAPOM..."
cd /home/marco/neoSAM/TAPOM
make

echo "Compiling FVM..."
cd /home/marco/neoSAM/FVM
make opt

echo "Done. All components compiled successfully."
