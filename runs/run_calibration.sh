#!/usr/bin/env bash
# Start the phi_high calibration in the background under `caffeinate -i`, so it keeps running with the
# Terminal closed and the Mac doesn't idle-sleep.
#
#   bash run_calibration.sh replication  # each upload vs the GPMap's own version of its trait
#   bash run_calibration.sh simulation   # quick simulation sweep at the uploads' scale (~15-30 min)
#   bash run_calibration.sh all          # both, replication first
#   bash run_calibration.sh summary      # rewrite the replication summary tables
#
# Logs go to analyses/logs/. Follow one with:  tail -f analyses/logs/<file>.log
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
MODE="${1:-all}"
STAMP="$(date +%Y%m%d_%H%M%S)"

nohup caffeinate -i Rscript calibrate_phi.R "$MODE" > "logs/calibration_${MODE}_${STAMP}.log" 2>&1 &
echo "Calibration started ($MODE): analyses/logs/calibration_${MODE}_${STAMP}.log"
