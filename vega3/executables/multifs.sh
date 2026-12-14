#!/bin/bash
# =============================================================================
#  Run one MULTI-fs case and extract the pre-plasma for Smilei.
#
#  Usage (from the Smilei repository folder):
#     vega3/executables/multifs.sh <case> [-t start_ps] [-p profile] [-x scale] [-s suffix] [-f]
#
#     <case>       folder in vega3/data/multifs containing fort.12
#                  (fast-test, fine-grid, extra-fine-grid, full, varnom01, ...)
#     -t start_ps  start time of the run [ps] (default: read from the case's fort.12,
#                  i.e. -50 for most cases and -200 for "full")
#     -p profile   pre-pulse profile in vega3/results/contrast, without .csv
#                  (default: pre_pulse_profile)
#     -x scale     multiply the whole pre-pulse by this factor (default 1)
#     -s suffix    append _suffix to the results folder name
#     -f           overwrite the results folder if it already exists
#
#  Examples:
#     vega3/executables/multifs.sh fast-test                 # ~5 min, checks that everything works
#     vega3/executables/multifs.sh fine-grid                 # ~45 min, the case used by Smilei
#     vega3/executables/multifs.sh fine-grid -x 10 -s x10    # pre-pulse 10 times stronger
#
#  Output in vega3/results/results-multifs/<case>[_suffix]/:
#     handoff_profile.csv, t_handoff.txt   -> inputs for Smilei
#     fort.12 (as run), pulse.tab, t0.txt, fort.10, run.log
#  Figures: vega3/plots/multifs_<case>[_suffix]_profiles.png and _evolution.png
# =============================================================================
set -u

EXE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VEGA3="$(dirname "$EXE_DIR")"
SMILEI_DIR="$(dirname "$VEGA3")"
MULTIFS_DIR="$VEGA3/multi-fs"
MULTIFS="$MULTIFS_DIR/multifs"
CASES="$VEGA3/data/multifs"
RESULTS="$VEGA3/results/results-multifs"
PLOTS="$VEGA3/plots"

usage() { sed -n '3,28p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 1; }
rel() { echo "${1#$SMILEI_DIR/}"; }
hms() { printf "%dh %02dm %02ds" $(($1/3600)) $(($1%3600/60)) $(($1%60)); }

# --- Arguments -----------------------------------------------------------------
[ $# -ge 1 ] || usage
{ [ "$1" = "-h" ] || [ "$1" = "--help" ]; } && usage
CASE="$1"; shift
START=""; PROFILE="pre_pulse_profile"; SCALE=1; SUFFIX=""; FORCE=0
while getopts "t:p:x:s:f" opt; do
  case $opt in
    t) START="$OPTARG" ;;
    p) PROFILE="${OPTARG%.csv}" ;;
    x) SCALE="$OPTARG" ;;
    s) SUFFIX="_$OPTARG" ;;
    f) FORCE=1 ;;
    *) usage ;;
  esac
done

PROFILE_CSV="$VEGA3/results/contrast/$PROFILE.csv"
[ -x "$MULTIFS" ] || { echo "MULTI-fs executable not found at $(rel "$MULTIFS")."
                       echo "Compile it with: gfortran -O2 -std=legacy vega3/multi-fs/multifs_modified.f -o vega3/multi-fs/multifs"; exit 1; }
for f in fort.13 fort.19; do
  [ -f "$MULTIFS_DIR/$f" ] || { echo "Missing $(rel "$MULTIFS_DIR/$f")"; exit 1; }
done
[ -f "$CASES/$CASE/fort.12" ] || { echo "Missing $(rel "$CASES/$CASE")/fort.12"; echo "Available cases:"; ls "$CASES"; exit 1; }
[ -f "$PROFILE_CSV" ] || { echo "Missing $(rel "$PROFILE_CSV") (run vega3/executables/pre-pulse-profile.py first)"; exit 1; }

# Default start time: the original fort.12 ends at the hand-off (-0.5 ps) after TEXIT seconds
if [ -z "$START" ]; then
  START=$(python3 -c "
import re
s = open('''$CASES/$CASE/fort.12''').read()
texit = float(re.search(r'TEXIT=([0-9.EeDd+-]+)', s).group(1).replace('D', 'E'))
print(round(-0.5 - texit*1e12))")
fi

# --- Results folder --------------------------------------------------------------
NAME="$CASE$SUFFIX"
DEST="$RESULTS/$NAME"
if [ -e "$DEST" ]; then
  if [ $FORCE -eq 1 ]; then
    rm -rf "$DEST"
  else
    i=2; while [ -e "${DEST}_$i" ]; do i=$((i+1)); done
    echo "$NAME already exists; using ${NAME}_$i (use -f to overwrite)"
    NAME="${NAME}_$i"; DEST="$RESULTS/$NAME"
  fi
fi
mkdir -p "$DEST" "$PLOTS"
cp "$CASES/$CASE/fort.12" "$MULTIFS_DIR/fort.13" "$MULTIFS_DIR/fort.19" "$DEST/"

echo "Case     : $CASE   (start $START ps, profile $PROFILE, scale x$SCALE)"
echo "Results  : $(rel "$DEST")"
python3 "$EXE_DIR/prepare-pulse.py" "$DEST" "$START" "$PROFILE_CSV" --scale "$SCALE" || exit 1

# --- Run MULTI-fs (prints its progress every 30 s) -------------------------------
TEXIT=$(grep -o "TEXIT=[^,]*" "$DEST/fort.12" | cut -d= -f2)
BEGIN=$(date +%s)
( cd "$DEST" && exec "$MULTIFS" > run.log 2>&1 ) &
PID=$!
trap 'kill $PID 2>/dev/null; echo; echo "Interrupted"; exit 130' INT TERM
while kill -0 $PID 2>/dev/null; do
  sleep 30
  T=$(tail -1 "$DEST/run.log" 2>/dev/null | awk '{print $2}')
  if [[ "$T" =~ ^[0-9.]+E[-+][0-9]+$ ]]; then
    python3 -c "t=float('$T'); T=float('$TEXIT'); print(f'  {t*1e12:7.2f} / {T*1e12:.1f} ps  ({100*t/T:5.1f}%)  elapsed $(hms $(( $(date +%s) - BEGIN )))')"
  fi
done
wait $PID; STATUS=$?
trap - INT TERM
echo "MULTI-fs finished (exit code $STATUS) in $(hms $(( $(date +%s) - BEGIN )))"
grep -A3 "ENERGY BALANCE" "$DEST/run.log" | tail -2

if [ $STATUS -ne 0 ] || [ ! -s "$DEST/fort.10" ]; then
  echo "MULTI-fs failed. Check $(rel "$DEST")/run.log"; exit 1
fi

# --- Extract the pre-plasma -------------------------------------------------------
python3 "$EXE_DIR/read-multifs.py" "$DEST" --plots "$PLOTS/multifs_$NAME" || exit 1
echo "For Smilei: $(rel "$DEST")/handoff_profile.csv and t_handoff.txt"
echo "Figures   : $(rel "$PLOTS")/multifs_${NAME}_profiles.png, _evolution.png"