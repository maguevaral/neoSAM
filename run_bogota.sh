#!/bin/bash
# =============================================================================
# run_bogota.sh - full neoSAM pipeline for the Bogota 5x5 km test case
#
# Phases (each one must finish before the next starts):
#   1. FVM smoke run  : 6 h  meteorology  -> RESULTS/Bogota.smoke.01.cdf
#   2. FVM full run   : 72 h meteorology  -> RESULTS/Bogota.plain.01.cdf
#   3. TAPOM smoke    : 6 h  chemistry on top of the 6-h FVM forcing
#   4. TAPOM full     : 72 h chemistry on top of the 72-h FVM forcing
#
# Bogota is the PLAIN input case: no landuse file, no detailed boundary
# conditions, flat topography (topo5x5-bogota.cdf = 40x40 zeros).  All
# "not provided" inputs fall back to clean, physically neutral defaults.
#
# Prerequisites (already built in this repository):
#   /home/marco/neoSAM/FVM/fvm.opt    (host meteorological model)
#   /home/marco/neoSAM/TAPOM/TAPOM.opt (chemistry/transport module)
# =============================================================================
set -e

ROOT="/home/marco/neoSAM"
STUDIES_DIR="$ROOT/Studies/Bogota5x5"
FVM_BIN="$ROOT/FVM/fvm.opt"
TAPOM_BIN="$ROOT/TAPOM/TAPOM.opt"

PAR_FVM_PLAIN="$STUDIES_DIR/Bogota.plain.par"   # 72-h FVM par
PAR_FVM_SMOKE="$STUDIES_DIR/Bogota.smoke.par"   # 6-h FVM par (generated below)
PAR_TAPOM_SMOKE="$STUDIES_DIR/tapom_bogota_smoke.par" # 6-h TAPOM par
PAR_TAPOM_FULL="$STUDIES_DIR/tapom_bogota_72h.par"    # 72-h TAPOM par

mkdir -p "$STUDIES_DIR/RESULTS"

# --- Symlinks required by the models when run from the study directory ------
# DATA    : FVM input data (landuse tables etc., shared with the repo)
# DATAE1 / INPUT / DATAJ1 : TAPOM radiation and chemistry data files.  The
# TAPOM radiation routine opens them relative to the CURRENT WORKING DIR, so
# every study directory that runs TAPOM with radiation ON needs these links.
ln -sfn "$ROOT/FVM/DATA"   "$STUDIES_DIR/DATA"
ln -sfn "$ROOT/TAPOM/DATAE1" "$STUDIES_DIR/DATAE1"
ln -sfn "$ROOT/TAPOM/INPUT"  "$STUDIES_DIR/INPUT"
ln -sfn "$ROOT/TAPOM/DATAJ1" "$STUDIES_DIR/DATAJ1"

# --- Phase 1: FVM smoke test (6 hours) ---------------------------------------
echo "--- [1/4] Bogota FVM smoke test (6 hours) ---"
# Build the smoke par from the plain par: same domain/setup, shorter clock.
cp "$PAR_FVM_PLAIN" "$PAR_FVM_SMOKE"
sed -i 's/03 00 00/00 06 00/' "$PAR_FVM_SMOKE"

# fvm.opt derives the run name from the par file name, so it must be
# passed as a bare file name and the command run from the study dir.
cd "$STUDIES_DIR"
"$FVM_BIN" "$(basename "$PAR_FVM_SMOKE")"
echo "--- FVM smoke test completed ---"

# --- Phase 2: FVM full run (72 hours) ----------------------------------------
echo "--- [2/4] Bogota FVM full run (72 hours) ---"
"$FVM_BIN" "$(basename "$PAR_FVM_PLAIN")"
echo "--- FVM full run completed ---"

# --- Phase 3: TAPOM smoke test (6 hours) -------------------------------------
# Uses the 6-h FVM forcing (RESULTS/Bogota.smoke.01.cdf) and the
# verified tapom_bogota_smoke.par (RACM gas chemistry ON, radiation ON,
# aerosols/deposition OFF, manual NO/CO/HC3 emissions at cell (1,1,1)).
echo "--- [3/4] Bogota TAPOM smoke test (6 hours) ---"
# TAPOM needs a large stack (deep recursion in the chemistry solver) and
# must run from the study directory (relative par paths + symlinks).
ulimit -s unlimited
"$TAPOM_BIN" "$(basename "$PAR_TAPOM_SMOKE")"
echo "--- TAPOM smoke test completed ---"

# --- Phase 4: TAPOM full run (72 hours) --------------------------------------
# Uses the 72-h FVM forcing (RESULTS/Bogota.plain.01.cdf) and
# tapom_bogota_72h.par (same physics as the smoke par, 3-day clock).
echo "--- [4/4] Bogota TAPOM full run (72 hours) ---"
"$TAPOM_BIN" "$(basename "$PAR_TAPOM_FULL")"
echo "--- TAPOM full run completed ---"

echo "--- Full Bogota pipeline done ---"
ls -lh "$STUDIES_DIR/RESULTS"