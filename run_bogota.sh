#!/bin/bash
set -e

STUDIES_DIR="/home/marco/neoSAM/Studies/Bogota5x5"
BIN="/home/marco/neoSAM/FVM/fvm.opt"
PAR_PLAIN="$STUDIES_DIR/Bogota.plain.par"
PAR_SMOKE="$STUDIES_DIR/Bogota.smoke.par"

mkdir -p "$STUDIES_DIR/RESULTS"

echo "--- Starting Bogotá Plain-Mode Smoke Test (6 hours) ---"
# Create smoke par: copy plain par and change duration to 0 days, 6 hours, 0 mins
cp "$PAR_PLAIN" "$PAR_SMOKE"
sed -i 's/03 00 00/00 06 00/' "$PAR_SMOKE"

# Run FVM
# Note: fvm.opt expects the parameter file as a relative path (just the filename)
# because it uses the filename to construct the output run name.
cd "$STUDIES_DIR"
$BIN "$(basename "$PAR_SMOKE")"

echo "--- Smoke Test Completed ---"
echo "Checking for output files in RESULTS/..."
ls -lh "$STUDIES_DIR/RESULTS"

echo "--- Starting Bogotá Plain-Mode Full Run (72 hours) ---"
# Run the full 3-day version
$BIN "$(basename "$PAR_PLAIN")"

echo "--- Full Run Completed ---"
ls -lh "$STUDIES_DIR/RESULTS"
