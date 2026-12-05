#!/bin/bash
# =============================================================================
# run_paris.sh - full neoSAM pipeline for the Paris 5x5 km test case
#
# Phases (each one must finish before the next starts):
#   1. FVM smoke run  : 6 h  meteorology -> RESULTS/paris5x5.smoke.01.cdf
#   2. FVM full run   : 72 h meteorology -> RESULTS/paris5x5.01.cdf
#   3. TAPOM smoke    : 6 h  chemistry   -> RESULTS/tapom_paris_smoke.cdf
#   4. TAPOM full     : 72 h chemistry   -> RESULTS/tapom_paris_72h.cdf
#
# Paris is the FULL input case: real topography, landuse and detailed
# inputs are used wherever they are available.
#
# NOTE on ordering: both TAPOM pars read the 72-h FVM forcing
# (RESULTS/paris5x5.01.cdf), so the FVM full run (phase 2) must happen
# before the TAPOM phases.
#
# Prerequisites (already built in this repository):
#   /home/marco/neoSAM/FVM/fvm.opt    (host meteorological model)
#   /home/marco/neoSAM/TAPOM/TAPOM.opt (chemistry/transport module)
# =============================================================================
set -e

ROOT="/home/marco/neoSAM"
STUDIES_DIR="$ROOT/Studies/Paris5x5"
FVM_BIN="$ROOT/FVM/fvm.opt"
TAPOM_BIN="$ROOT/TAPOM/TAPOM.opt"

PAR_FVM="$STUDIES_DIR/paris5x5.par"               # 72-h FVM par
PAR_FVM_SMOKE="$STUDIES_DIR/paris5x5.smoke.par"   # 6-h FVM par (generated below)
PAR_TAPOM_SMOKE="$STUDIES_DIR/tapom_paris_smoke.par" # 6-h TAPOM par
PAR_TAPOM_FULL="$STUDIES_DIR/tapom_paris_72h.par"    # 72-h TAPOM par

mkdir -p "$STUDIES_DIR/RESULTS"

# --- Symlinks required by the models when run from the study directory ------
# DATA    : FVM input data (shared with the repo)
# DATAE1 / INPUT / DATAJ1 : TAPOM radiation and chemistry data files.  The
# TAPOM radiation routine opens them relative to the CURRENT WORKING DIR, so
# every study directory that runs TAPOM with radiation ON needs these links.
ln -sfn "$ROOT/FVM/DATA"   "$STUDIES_DIR/DATA"
ln -sfn "$ROOT/TAPOM/DATAE1" "$STUDIES_DIR/DATAE1"
ln -sfn "$ROOT/TAPOM/INPUT"  "$STUDIES_DIR/INPUT"
ln -sfn "$ROOT/TAPOM/DATAJ1" "$STUDIES_DIR/DATAJ1"

# --- Phase 1: FVM smoke test (6 hours) ---------------------------------------
echo "--- [1/4] Paris FVM smoke test (6 hours) ---"
# Build the smoke par from the full par: same domain/setup, shorter clock.
cp "$PAR_FVM" "$PAR_FVM_SMOKE"
# The par stores the duration as "3 00 00" (day hour mn); shorten to 6 h.
sed -i 's/3 00 00/0 06 00/' "$PAR_FVM_SMOKE"

# fvm.opt derives the run name from the par file name, so it must be
# passed as a bare file name and the command run from the study dir.
cd "$STUDIES_DIR"
"$FVM_BIN" "$(basename "$PAR_FVM_SMOKE")"
echo "--- FVM smoke test completed ---"

# --- Phase 2: FVM full run (72 hours) ----------------------------------------
echo "--- [2/4] Paris FVM full run (72 hours) ---"
"$FVM_BIN" "$(basename "$PAR_FVM")"
echo "--- FVM full run completed ---"

# --- Phase 3: TAPOM smoke test (6 hours) -------------------------------------
# Uses the 72-h FVM forcing but only integrates the first 6 hours.
# Verified configuration: 30x30x30 interior grid, RACM gas chemistry ON,
# radiation ON, aerosols/deposition OFF, manual NO/CO/HC3 emissions.
echo "--- [3/4] Paris TAPOM smoke test (6 hours) ---"
# TAPOM needs a large stack (deep recursion in the chemistry solver) and
# must run from the study directory (relative par paths + symlinks).
ulimit -s unlimited
"$TAPOM_BIN" "$(basename "$PAR_TAPOM_SMOKE")"
echo "--- TAPOM smoke test completed ---"

# --- Phase 4: TAPOM full run (72 hours) --------------------------------------
echo "--- [4/4] Paris TAPOM full run (72 hours) ---"
"$TAPOM_BIN" "$(basename "$PAR_TAPOM_FULL")"
echo "--- TAPOM full run completed ---"

echo "--- Full Paris pipeline done ---"
ls -lh "$STUDIES_DIR/RESULTS"