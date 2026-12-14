#!/bin/bash
# =============================================================================
#  Run a namelist from vega3/namelists with Smilei and store everything in
#  vega3/results/results-smilei/<namelist_name>/ (or another folder, with -d)
#
#  Usage (from the Smilei repository folder):
#     vega3/executables/namelist.sh <namelist> [-n NP] [-o "options"] [-s suffix] [-d folder] [-f]
#
#     <namelist>   file name in vega3/namelists (with or without .py)
#     -n NP        number of MPI processes (default: physical cores of this machine)
#     -o "..."     Python statements executed before the namelist,
#                  e.g. -o "MODE='test'" or -o "A0=7.8; POL='s'"
#     -s suffix    append _suffix to the results folder name
#     -d folder    folder inside vega3/results (default: results-smilei)
#     -f           overwrite the results folder if it already exists
#
#  Examples:
#     vega3/executables/namelist.sh tst1d_00_em_propagation -n 2
#     vega3/executables/namelist.sh vega3_sensitivity -o "A0=7.8" -s a0_7.8
#
#  Namelists receive VEGA3_DIR (absolute path of vega3/) to find data/ and results/.
#
#  If the results folder already exists (and -f is not given), <name>_2,
#  <name>_3, ... is created instead. Smilei's output goes to smilei.log
#  inside the results folder.
# =============================================================================
set -u

# --- Paths: everything relative to this script's location --------------------
EXE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VEGA3="$(dirname "$EXE_DIR")"
SMILEI_DIR="$(dirname "$VEGA3")"
SMILEI="$SMILEI_DIR/smilei"
NAMELISTS="$VEGA3/namelists"
RESULTS="$VEGA3/results/results-smilei"

usage() { sed -n '3,26p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 1; }

# --- Arguments -----------------------------------------------------------------
[ $# -ge 1 ] || usage
{ [ "$1" = "-h" ] || [ "$1" = "--help" ]; } && usage
NAME="${1%.py}"; shift
NP=$(lscpu -p=Core,Socket 2>/dev/null | grep -v '^#' | sort -u | wc -l)
[ "$NP" -ge 1 ] 2>/dev/null || NP=4
OPTIONS=""; SUFFIX=""; FORCE=0
while getopts "n:o:s:d:f" opt; do
  case $opt in
    n) NP="$OPTARG" ;;
    o) OPTIONS="$OPTARG" ;;
    s) SUFFIX="_$OPTARG" ;;
    d) RESULTS="$VEGA3/results/$OPTARG" ;;
    f) FORCE=1 ;;
    *) usage ;;
  esac
done

NAMELIST="$NAMELISTS/$NAME.py"
[ -x "$SMILEI" ] || { echo "Smilei executable not found at: $SMILEI (did you run make?)"; exit 1; }
[ -f "$NAMELIST" ] || { echo "$NAMELIST does not exist"; echo "Available namelists:"; ls "$NAMELISTS"; exit 1; }

# --- Results folder --------------------------------------------------------------
DEST="$RESULTS/$NAME$SUFFIX"
if [ -e "$DEST" ]; then
  if [ $FORCE -eq 1 ]; then
    rm -rf "$DEST"
  else
    i=2; while [ -e "${DEST}_$i" ]; do i=$((i+1)); done
    echo "$(basename "$DEST") already exists; using $(basename "$DEST")_$i (use -f to overwrite)"
    DEST="${DEST}_$i"
  fi
fi
mkdir -p "$DEST"
cp "$NAMELIST" "$DEST/"

# --- Run -------------------------------------------------------------------------
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
echo "Namelist : $NAME.py"
echo "Options  : ${OPTIONS:-(none)}"
echo "Processes: $NP"
echo "Results  : ${DEST#$SMILEI_DIR/}"
START=$(date +%s)

# VEGA3_DIR lets namelists find data/ and results/ (e.g. the MULTI-fs pre-plasma).
# It is stored in the run's smilei.py, so happi finds the same files when analysing.
ARGS=("VEGA3_DIR='$VEGA3'")
[ -n "$OPTIONS" ] && ARGS+=("$OPTIONS")
ARGS+=("$NAME.py")
# Open MPI only allows as many processes as cores it detects (in WSL, hybrid CPUs may
# show fewer cores than they have): count hardware threads instead, and allow more
# processes than that only if explicitly requested.
if [ "$NP" -le "$(nproc)" ]; then MPI_OPTS=(--use-hwthread-cpus); else MPI_OPTS=(--oversubscribe); fi
( cd "$DEST" && mpirun -np "$NP" --bind-to none "${MPI_OPTS[@]}" "$SMILEI" "${ARGS[@]}" ) 2>&1 | tee "$DEST/smilei.log" \
  | grep --line-buffered -E "^ +[0-9]+/[0-9]+|ERROR|Error|END"
STATUS=${PIPESTATUS[0]}

MIN=$(( ($(date +%s) - START) / 60 )); SEC=$(( ($(date +%s) - START) % 60 ))
if [ "$STATUS" -eq 0 ] && grep -q "END" "$DEST/smilei.log" && \
   ! { grep -q "Code will exit after dump" "$DEST/smilei.log" && grep -q "dumped" "$DEST/smilei.log"; }; then
  echo "Finished in ${MIN} min ${SEC} s -> ${DEST#$SMILEI_DIR/}"
else
  echo "Failed (exit code $STATUS) after ${MIN} min ${SEC} s. Check ${DEST#$SMILEI_DIR/}/smilei.log"
  exit 1
fi