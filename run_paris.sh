#!/bin/bash
set -e

STUDIES_DIR="/home/marco/neoSAM/Studies/Paris5x5"
BIN="/home/marco/neoSAM/FVM/fvm.opt"
PAR="$STUDIES_DIR/paris5x5.par"

mkdir -p "$STUDIES_DIR/RESULTS"

echo "--- Starting Paris 5x5 Smoke Test (6 hours) ---"
# Create smoke par
PAR_SMOKE="$STUDIES_DIR/paris5x5.smoke.par"
cp "$PAR" "$PAR_SMOKE"
# The Paris par has 'Duration of the simulation [day hour mn]\n 3 00 00'
# Let's change it to 0 6 0. 
# Note: the par format is specific, so we must be careful.
sed -i 's/3 00 00/0 06 00/' "$PAR_SMOKE"

cd "$STUDIES_DIR"
$BIN "$(basename "$PAR_SMOKE")"

echo "--- Smoke Test Completed ---"
ls -lh "$STUDIES_DIR/RESULTS"

echo "--- Starting Paris 5x5 Full Run (72 hours) ---"
$BIN "$(basename "$PAR")"

echo "--- Full Run Completed ---"
ls -lh "$STUDIES_DIR/RESULTS"
