#!/usr/bin/env bash
# Start the trait-correspondence comparisons in the background under `caffeinate -i`,
# so they keep running with the Terminal closed and the Mac doesn't idle-sleep.
# No need to add caffeinate yourself; the command returns straight away.
#
#   bash run.sh pilot       # quick end-to-end check on comparison A (minutes, not hours)
#   bash run.sh             # full run of comparisons A-D
#   bash run.sh rescore     # re-score the saved comparisons (no refits): phi p-values, lookup, single-trait
#                           # labels, at the package's current phi_high (0.80)
#   bash run.sh rerun       # refit A-D at the package's current settings into results/rerun_<commit>/
#   bash run.sh gates_pilot # the membership-gate variants on comparison A at low settings (minutes)
#   bash run.sh gates       # the rerun (if not already done), then every gate variant on A-D
#   bash run.sh single_trait [folder] # add the single-trait matches (use with caution) to the saved
#                           # comparisons in a results folder (default: the newest results/rerun_*/); no refits
#   bash run.sh reupload    # refit A-C on the re-uploaded GWASes into results/reupload_<commit>/ and
#                           # compare with the old uploads' fits (results/rerun_beb0059/)
#   bash run.sh update      # refit B (depression + asthma + RA + MS) and C (now with depression) into
#                           # results/update_<commit>/; needs the MS upload. run_update.sh does the MS
#                           # download, the upload and this in one go.
#
# Only one run at a time: a second one is refused while another is going.
# Logs go to analyses/logs/. Follow one with:  tail -f analyses/logs/<file>.log
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
MODE="${1:-full}"
STAMP="$(date +%Y%m%d_%H%M%S)"

if pgrep -f "Rscript run_comparisons.R" > /dev/null; then
  echo "A comparison run is already going (see analyses/logs/). Wait for it to finish, or stop it with:" >&2
  echo "  pkill -f 'Rscript run_comparisons.R'" >&2
  exit 1
fi

nohup caffeinate -i Rscript run_comparisons.R "$MODE" "${@:2}" > "logs/run_${MODE}_${STAMP}.log" 2>&1 &
echo "Comparisons started ($MODE): analyses/logs/run_${MODE}_${STAMP}.log"
