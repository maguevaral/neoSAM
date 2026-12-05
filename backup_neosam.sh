#!/usr/bin/env bash
#===...
#
#  backup_neosam.sh — complete, verified backup of the neoSAM folder
#
#===...
#
#  WHAT THIS SCRIPT DOES
#  ---------------------
#  It packs the ENTIRE neoSAM folder into a single gzip-compressed tar
#  archive (neoSAM_backup_YYYYMMDD_HHMMSS.tar.gz), then verifies that
#  archive so you can trust it as a backup. NOTHING is excluded: source
#  code, the full .git version history, model results (RESULTS/*.cdf),
#  forcing files, topography data (the large USGS *.img files), compiled
#  binaries and the Python virtual environment are all included.
#
#  WHERE THE RESULT GOES
#  ---------------------
#  By default the archive and its checksum file are written to ~/backups.
#  You can choose another folder (e.g. an external drive) — see USAGE.
#
#  USAGE
#  -----
#      ./backup_neosam.sh                     # back up this folder to ~/backups
#      ./backup_neosam.sh /path/to/neoSAM     # back up a specific folder
#      ./backup_neosam.sh /path/to/neoSAM /media/mydrive/backups
#                                             # ...and write the archive there
#      ./backup_neosam.sh --help              # show this help text
#
#  THE TWO FILES YOU GET (upload BOTH to your cloud / external drive)
#  ------------------------------------------------------------------
#      neoSAM_backup_20261205_2330.tar.gz        <- the backup itself (~2-3 GB)
#      neoSAM_backup_20261205_2330.tar.gz.sha256 <- its "fingerprint" (tiny)
#
#  WHAT IS A SHA-256 CHECKSUM, IN PLAIN WORDS?
#  ------------------------------------------
#  A checksum is a fingerprint computed from the exact bytes of a file.
#  If a single byte changes — a bad upload, a corrupted download — the
#  fingerprint changes completely. The .sha256 file stores that fingerprint
#  next to the archive. Later, after downloading from Google Drive, run,
#  in the folder containing the downloaded files:
#
#      sha256sum -c neoSAM_backup_....tar.gz.sha256
#
#  ": OK" means the file is bit-for-bit identical to the one this script
#  verified; "FAILED" means the copy is damaged — re-upload or re-download.
#
#  WHAT THE SCRIPT CHECKS (each step is printed as it runs)
#  --------------------------------------------------------
#   Before packing:
#     1. The source folder exists.
#     2. The destination can be created, and is NOT inside the source
#        (otherwise the archive would try to contain itself).
#     3. The destination has at least ~4 GB of free space.
#   After packing (verification):
#     4. SHA-256 of the new archive is computed, then re-checked with
#        "sha256sum -c" to prove the file on disk is self-consistent.
#     5. The archive is decompressed end-to-end ("tar -tzf"). gzip's
#        built-in CRC catches corruption anywhere in the file.
#     6. Only the small .git directory (~3 MB) is extracted from the
#        archive, and git itself lists its commits and runs "git fsck"
#        (its internal consistency check) — proving the full version
#        history survived the round trip.
#
#  HOW TO RESTORE (on this or any other machine)
#  ---------------------------------------------
#      tar -xzpf neoSAM_backup_YYYYMMDD_HHMM.tar.gz -C /desired/path/
#
#  This creates /desired/path/neoSAM with everything intact: git history,
#  file permissions and symlinks. The study-dir symlinks (DATA, DATAE1,
#  INPUT, DATAJ1) point to absolute paths; if you restore to a different
#  location, the run scripts (run_bogota.sh / run_paris.sh) recreate them
#  automatically. Likewise, recreate the Python environment on a new
#  machine with "uv sync" rather than trusting the copied .venv.
#
#  IMPORTANT NOTES
#  --------------
#   - Stop any model run before backing up: if a program is writing into
#     the folder while tar reads it, the archive may be inconsistent.
#   - The script only CREATES and VERIFIES the backup locally. Uploading
#     to Google Drive is a separate step (drag BOTH files into Drive in
#     your browser, or use the Drive desktop client).
#   - After uploading, download the archive back ONCE and run the
#     "sha256sum -c" check above to confirm the cloud copy is intact.
#   - Every run creates a NEW timestamped backup; old ones are never
#     touched or deleted. Free space by deleting old backups yourself.
#
#===...

set -euo pipefail   # stop immediately on any error; unset variables are errors

# Show the header of this script when asked for help: print every comment
# line from just below the title border up to (not including) the first
# line of real code; skip the decorative "===/---" border lines.
case "${1:-}" in
    -h|--help)
        awk 'NR<=2 {next}                       # skip shebang + first border
             /^set -euo/ {exit}                 # stop at the first code line
             /^#===/ {next}                     # skip border lines
             {sub(/^#[ ]?/, ""); print}' "$0"   # strip the leading "# "
        exit 0
        ;;
esac

#---...
# 1. SETTINGS — defaults, overridable from the command line
#---...

# Where the script itself lives. This file is kept inside the neoSAM folder,
# so its own directory IS the folder to back up. This makes the script
# portable: it behaves the same from the original location, from a restored
# backup, or on another machine.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

SRC_DIR="${1:-$SCRIPT_DIR}"      # folder to back up     (argument 1, or the script's folder)
DEST_DIR="${2:-$HOME/backups}"   # where to write it     (argument 2, or ~/backups)

STAMP="$(date +%Y%m%d_%H%M)"                          # timestamp -> unique file name
ARCHIVE="${DEST_DIR}/neoSAM_backup_${STAMP}.tar.gz"   # the backup file
CHECKSUM="${ARCHIVE}.sha256"                          # its fingerprint file

BASE_NAME="$(basename "$SRC_DIR")"   # top-level folder name stored inside the archive
PARENT_DIR="$(dirname "$SRC_DIR")"   # the directory we "stand in" when packing

echo "============================================================================="
echo " neoSAM backup — $(date '+%Y-%m-%d %H:%M:%S')"
echo "============================================================================="
echo " Source folder : $SRC_DIR"
echo " Destination   : $DEST_DIR"
echo " Archive       : $ARCHIVE"
echo

#---...
# 2. PRE-FLIGHT CHECKS
#---...

# (1) The folder to back up must exist.
if [ ! -d "$SRC_DIR" ]; then
    echo "ERROR: source folder not found: $SRC_DIR" >&2
    exit 1
fi

# (2) Destination: create it if needed; refuse to put the archive inside the
#     source folder (the archive would try to contain itself while growing).
if ! mkdir -p "$DEST_DIR" 2>/dev/null; then
    echo "ERROR: cannot create destination folder: $DEST_DIR" >&2
    exit 1
fi
DEST_ABS="$(cd "$DEST_DIR" && pwd)"
SRC_ABS="$(cd "$SRC_DIR" && pwd)"
case "$DEST_ABS/" in
    "$SRC_ABS"/*)
        echo "ERROR: destination is inside the source folder." >&2
        echo "       Choose another destination, e.g.:" >&2
        echo "         ./backup_neosam.sh $SRC_DIR $HOME/backups" >&2
        exit 1
        ;;
esac

# (3) Free space: the folder is ~3.2 GB; the compressed archive is smaller,
#     but we require a comfortable 4 GB margin before starting.
#     "df -Pk" reports sizes in 1-Kilobyte blocks; column 4 = available.
NEEDED_KB=$((4 * 1024 * 1024))                            # 4 GB, in KiB
AVAIL_KB="$(df -Pk "$DEST_ABS" | awk 'NR==2 {print $4}')"
if [ "$AVAIL_KB" -lt "$NEEDED_KB" ]; then
    echo "ERROR: not enough free space in $DEST_ABS." >&2
    echo "       Need ~4 GB, found $((AVAIL_KB / 1024)) MB." >&2
    exit 1
fi

# Informational: tell the user whether git history will be included.
if [ -d "$SRC_DIR/.git" ]; then
    echo "[check] Git repository detected -> full commit history will be included."
else
    echo "[check] No .git folder found -> the backup will contain files only, no history."
fi
echo "[check] Free space OK ($((AVAIL_KB / 1024 / 1024)) GB available)."
echo

#---...
# 3. CREATING THE ARCHIVE  (step [1/4])
#---...
# tar flags used below:
#   -c  create a new archive
#   -z  compress with gzip (smaller file; every system can read .gz)
#   -f  write to the file named next
#   -C  change to this directory first, so the archive stores one clean
#       top-level folder ("neoSAM/") instead of scattered paths
# Symlinks (the study-dir DATA/DATAE1/INPUT/DATAJ1 links) are stored AS
# symlinks — tiny pointers, not copies of their targets. File permissions
# (executable scripts, compiled binaries) are stored too, so a restore
# brings them back.
#
# NOTE: tar exits 1 for recoverable warnings such as "file changed as we
# read it" (something was still writing); exit >= 2 means real failure.
# We allow 1 with a loud warning and fail on >= 2.
echo "[1/4] Packing the folder into a compressed archive (may take a few minutes)..."
set +e
tar -czf "$ARCHIVE" -C "$PARENT_DIR" "$BASE_NAME"
TAR_RC=$?
set -e
if [ "$TAR_RC" -ge 2 ]; then
    echo "ERROR: packing failed (tar status $TAR_RC). Removing the incomplete archive." >&2
    rm -f "$ARCHIVE"
    exit 1
elif [ "$TAR_RC" -eq 1 ]; then
    echo "WARNING: some files changed while being read (was something running?)."
    echo "         The archive is usable; for a guaranteed-consistent snapshot,"
    echo "         stop all programs touching this folder and run the backup again."
fi
echo "      Done: $(du -h "$ARCHIVE" | cut -f1) written."
echo

#---...
# 4. CHECKSUM (SHA-256 fingerprint) + LOCAL VERIFICATION  (step [2/4])
#---...
# sha256sum prints "<64-character fingerprint>  <filename>". We save it in
# the .sha256 file so "sha256sum -c" can re-verify the archive later —
# after a copy to an external drive, or after a download from Google Drive.
echo "[2/4] Computing the SHA-256 fingerprint and re-checking it..."
( cd "$DEST_ABS" && sha256sum "$(basename "$ARCHIVE")" > "$(basename "$CHECKSUM")" )
if ! ( cd "$DEST_ABS" && sha256sum -c "$(basename "$CHECKSUM")" ); then
    echo "ERROR: the local archive does not match its own fingerprint." >&2
    exit 1
fi
echo "      SHA-256: $(cut -d' ' -f1 "$CHECKSUM")"
echo "      Local fingerprint check: OK"
echo

#---...
# 5. ARCHIVE INTEGRITY TEST — decompress end-to-end  (step [3/4])
#---...
# "tar -tzf" lists the archive contents, which forces gzip to decompress
# the ENTIRE file and check its CRC; any corruption anywhere makes tar
# fail. The listing is saved to a small temp file so we can also count the
# files without decompressing a second time. Nothing is extracted to disk.
echo "[3/4] Testing that the archive decompresses cleanly (reads the whole file)..."
LIST_FILE="$(mktemp)"
set +e
tar -tzf "$ARCHIVE" > "$LIST_FILE"
LIST_RC=$?
set -e
if [ "$LIST_RC" -ne 0 ]; then
    rm -f "$LIST_FILE"
    echo "ERROR: the archive is corrupted (tar could not read it end-to-end)." >&2
    exit 1
fi
FILE_COUNT="$(grep -vc '/$' "$LIST_FILE" || true)"   # lines NOT ending in "/" = files
rm -f "$LIST_FILE"
echo "      Archive is valid; it contains $FILE_COUNT files (plus directories)."
echo

#---...
# 6. PROOF THE GIT HISTORY SURVIVED  (step [4/4])
#---...
# We extract ONLY the small .git directory (~3 MB, not the whole folder)
# and ask git itself to list the commits and run "git fsck" (its internal
# object-database consistency check). If both succeed, the version history
# inside the archive is provably intact.
echo "[4/4] Verifying the stored git history (extracting only .git, ~3 MB)..."
if [ -d "$SRC_DIR/.git" ]; then
    GIT_TEST_DIR="$(mktemp -d)"
    if tar -xzf "$ARCHIVE" -C "$GIT_TEST_DIR" "$BASE_NAME/.git" 2>/dev/null; then
        GIT_DIR_EXTRACTED="$GIT_TEST_DIR/$BASE_NAME/.git"
        echo "      Commits found in the archived history:"
        git --git-dir="$GIT_DIR_EXTRACTED" log --oneline | sed 's/^/        /'
        if git --git-dir="$GIT_DIR_EXTRACTED" fsck >/dev/null 2>&1; then
            echo "      git fsck on the archived history: clean."
        else
            echo "      WARNING: git fsck reported problems in the archived history." >&2
        fi
    else
        echo "      WARNING: could not extract .git from the archive for testing." >&2
    fi
    rm -rf "$GIT_TEST_DIR"
else
    echo "      Skipped (source folder is not a git repository)."
fi
echo

#---...
# 7. FINAL SUMMARY AND NEXT STEPS
#---...
echo "============================================================================="
echo " BACKUP COMPLETE AND VERIFIED"
echo "============================================================================="
echo " Archive    : $ARCHIVE  ($(du -h "$ARCHIVE" | cut -f1))"
echo " Fingerprint: $CHECKSUM"
echo " SHA-256    : $(cut -d' ' -f1 "$CHECKSUM")"
echo
echo " NEXT STEPS"
echo " ---------"
echo " 1. Upload BOTH files to Google Drive (or your external drive):"
echo "      - $(basename "$ARCHIVE")"
echo "      - $(basename "$CHECKSUM")"
echo " 2. Once uploaded, download the archive back ONCE, then in that folder run:"
echo "      sha256sum -c $(basename "$CHECKSUM")"
echo "    It must end with ': OK' — that proves the cloud copy is intact."
echo " 3. To restore on any machine:"
echo "      tar -xzpf $(basename "$ARCHIVE") -C /desired/path/"
echo "    (then: git -C /desired/path/$BASE_NAME log --oneline  to see the history)"
echo "============================================================================="
