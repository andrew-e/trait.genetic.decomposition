#!/usr/bin/env bash
# Start the ebmf_missing_se sensitivity analysis (Supplementary Note 6) in the background under
# `caffeinate -i`, so it keeps running with the Terminal closed and the Mac doesn't idle-sleep.
#
#   bash run_missing_se.sh all      # T2D upload, then BMI (body-size traits removed), then BMI (all traits)
#   bash run_missing_se.sh t2d      # the T2D upload only
#   bash run_missing_se.sh bmi      # the two BMI runs only
#   bash run_missing_se.sh summary  # rewrite the summary tables from the saved fits (a minute or two)
#
# Default grid: missing_se = 1, 2.5, 0.5, 1.5, 2, 3, 5, 10 (fitted in that order). A shorter grid:
#   MISSING_SE_GRID="1,2.5" bash run_missing_se.sh t2d
#
# A fit that is already saved is skipped, so a stopped run can be restarted with the same command.
# Outputs go to analyses/results/missing_se/; logs to analyses/logs/. Follow one with:
#   tail -f analyses/logs/<file>.log
set -euo pipefail
cd "$(dirname "$0")"
if pgrep -f "Rscript missing_se_sensitivity.R" > /dev/null; then
  echo "A missing_se run is already going (pgrep -f 'Rscript missing_se_sensitivity.R'); not starting another."
  exit 1
fi
mkdir -p logs
MODE="${1:-all}"
STAMP="$(date +%Y%m%d_%H%M%S)"
LOG="logs/missing_se_${MODE}_${STAMP}.log"

nohup caffeinate -i Rscript missing_se_sensitivity.R "$MODE" > "$LOG" 2>&1 &
echo "missing_se sensitivity started ($MODE): analyses/$LOG"
