#!/usr/bin/env bash
# Start the single_trait rescue check in the background under `caffeinate -i`, so it keeps running with the
# Terminal closed and the Mac doesn't idle-sleep.
#
#   bash run_single_trait_check.sh null     # null simulation with genome-wide trait counts (9 versions x 10 reps)
#   bash run_single_trait_check.sh real     # the same test on the real single_trait programs (a few minutes)
#   bash run_single_trait_check.sh all      # both
#   bash run_single_trait_check.sh summary  # reprint the summaries
#
# Logs go to analyses/logs/. Follow one with:  tail -f analyses/logs/<file>.log
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
MODE="${1:-all}"
STAMP="$(date +%Y%m%d_%H%M%S)"

nohup caffeinate -i Rscript single_trait_check.R "$MODE" > "logs/single_trait_${MODE}_${STAMP}.log" 2>&1 &
echo "Single-trait check started ($MODE): analyses/logs/single_trait_${MODE}_${STAMP}.log"
