#!/bin/bash
# =============================================================================
#  Whole sensitivity study, unattended, with one command (from the Smilei folder):
#
#     nohup vega3/executables/sensitivity.sh > /dev/null 2>&1 &
#
#  1. Pre-plasma: runs MULTI-fs (fine-grid) in parallel if its result is missing.
#  2. Baseline with interpolation order 2 and 4 (Emil's converged setup).
#  3. Picks the order: 2 if its energy error is below 5 %, otherwise 4.
#  4. Sensitivity runs with that order, one change each:
#       base_seed (noise), a0_7.8, pol_s, width_20, t_250, a0_7.8_preplasma
#  5. Metrics, comparison and report.
#
#  Results:  vega3/results/sensibility/REPORT.txt        <- read this first
#            vega3/results/sensibility/sensitivity.csv   (changes in %)
#            vega3/results/sensibility/summary.csv       (values of every run)
#            vega3/plots/sensitivity.png
#  Progress: vega3/results/sensibility/sensitivity.log
#
#  It can be stopped and launched again: finished runs are skipped.
#  Environment variables (optional): NP (MPI processes), PREPLASMA_CASE (default
#  fine-grid), COMMON (extra options for every run, e.g. COMMON="MODE='smoke'" to test).
# =============================================================================
set -u
EXE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VEGA3="$(dirname "$EXE_DIR")"
OUT="$VEGA3/results/sensibility"
PLOTS="$VEGA3/plots"
NAMELIST="$EXE_DIR/namelist.sh"
PREPLASMA_CASE=${PREPLASMA_CASE:-fine-grid}
PRE_DIR="$VEGA3/results/results-multifs/$PREPLASMA_CASE"
COMMON=${COMMON:-}
[ -n "$COMMON" ] && COMMON="$COMMON; "
NP_ARG=(); [ -n "${NP:-}" ] && NP_ARG=(-n "$NP")
mkdir -p "$OUT" "$PLOTS"
exec > >(tee -a "$OUT/sensitivity.log") 2>&1
START=$(date +%s)
say() { echo "[$(date '+%a %H:%M')] $*"; }

finished() {   # Smilei reached the end (not an exit after a checkpoint)
  local log="$OUT/vega3_sensitivity_$1/smilei.log"
  [ -f "$log" ] && grep -q "END" "$log" && \
    ! { grep -q "Code will exit after dump" "$log" && grep -q "dumped" "$log"; }
}

run() {        # run <name> <options>
  if finished "$1"; then say "$1: already finished"; return 0; fi
  say "$1: starting  (${COMMON}$2)"
  "$NAMELIST" vega3_sensitivity -d sensibility -s "$1" -o "${COMMON}$2" -f "${NP_ARG[@]}" > /dev/null
  if finished "$1"; then say "$1: done"; else say "$1: FAILED (see results/sensibility/vega3_sensitivity_$1/smilei.log)"; fi
}

say "Sensitivity study started"

# --- 1. Pre-plasma (MULTI-fs, one core, in parallel with Smilei) ------------------
MFS_PID=""
if [ -f "$PRE_DIR/handoff_profile.csv" ]; then
  say "Pre-plasma: using results-multifs/$PREPLASMA_CASE"
elif pgrep -f "multi-fs/multifs" > /dev/null; then
  say "Pre-plasma: MULTI-fs is already running; the pre-plasma run will wait for it"
else
  say "Pre-plasma: running MULTI-fs $PREPLASMA_CASE in the background (log: results/sensibility/multifs.log)"
  "$EXE_DIR/multifs.sh" "$PREPLASMA_CASE" -f > "$OUT/multifs.log" 2>&1 &
  MFS_PID=$!
fi

# --- 2. Baseline with order 2 and 4 ------------------------------------------------
run base        "ORDER=2"
run base_order4 "ORDER=4"
for r in base base_order4; do
  finished "$r" || { say "The baseline $r did not finish: stopping here"; exit 1; }
done
python3 "$EXE_DIR/sensitivity-metrics.py" "$OUT/vega3_sensitivity_base" "$OUT/vega3_sensitivity_base_order4" \
        --out "$OUT/summary.csv" > /dev/null || { say "Metrics of the baseline failed"; exit 1; }

# --- 3. Choose the interpolation order --------------------------------------------
read ORDER BASELINE E2 E4 <<< "$(python3 - "$OUT/summary.csv" << 'EOF'
import csv, sys
r = {x["run"]: float(x["energy_error"]) for x in csv.DictReader(open(sys.argv[1]))}
e2, e4 = r["base"], r["base_order4"]
order = 2 if e2 <= 0.05 or e2 <= e4 else 4
print(order, "base" if order == 2 else "base_order4", f"{e2:.3f}", f"{e4:.3f}")
EOF
)"
say "Energy error: order 2 = $E2, order 4 = $E4  ->  using order $ORDER (baseline: $BASELINE)"

# --- 4. Sensitivity runs -------------------------------------------------------------
run base_seed "ORDER=$ORDER; SEED=12345"
run a0_7.8    "ORDER=$ORDER; A0=7.8"
run pol_s     "ORDER=$ORDER; POL='s'"
run width_20  "ORDER=$ORDER; WIDTH_UM=20"
run t_250     "ORDER=$ORDER; T_AFTER=250"

if [ ! -f "$PRE_DIR/handoff_profile.csv" ]; then
  say "Waiting for MULTI-fs to finish..."
  while [ ! -f "$PRE_DIR/handoff_profile.csv" ] && pgrep -f "multi-fs/multifs" > /dev/null; do sleep 60; done
  [ -n "$MFS_PID" ] && wait "$MFS_PID" 2>/dev/null
  sleep 5
fi
if [ -f "$PRE_DIR/handoff_profile.csv" ]; then
  run a0_7.8_preplasma "ORDER=$ORDER; A0=7.8; PREPLASMA='$PREPLASMA_CASE'"
else
  say "No pre-plasma (MULTI-fs failed, see results/sensibility/multifs.log): skipping a0_7.8_preplasma"
fi

# --- 5. Metrics, comparison and report ----------------------------------------------
DONE=()
for r in base base_order4 base_seed a0_7.8 pol_s width_20 t_250 a0_7.8_preplasma; do
  finished "$r" && DONE+=("$OUT/vega3_sensitivity_$r")
done
say "Computing metrics of ${#DONE[@]} runs"
python3 "$EXE_DIR/sensitivity-metrics.py" "${DONE[@]}" --out "$OUT/summary.csv" > /dev/null
python3 "$EXE_DIR/sensitivity-compare.py" "$OUT/summary.csv" --baseline "$BASELINE" --order "$ORDER" \
        --table "$OUT/sensitivity.csv" --report "$OUT/REPORT.txt" --plot "$PLOTS/sensitivity.png" > /dev/null
T=$(( $(date +%s) - START ))
say "Finished in $((T/3600)) h $((T%3600/60)) min. Read vega3/results/sensibility/REPORT.txt"
