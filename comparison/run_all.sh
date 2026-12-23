#!/usr/bin/env bash
# Run the whole method comparison in the background under `caffeinate -i`, so
# it keeps going with the Terminal closed and the Mac doesn't idle-sleep.
#
#   bash comparison/run_all.sh            # inputs, every arm, scores, report
#   bash comparison/run_all.sh methods    # the arms and what follows (inputs already built)
#   bash comparison/run_all.sh score      # scores and report only
#
# Set GPMAPR_PATH to use a development checkout of gpmapr. Each step skips
# work already saved, so rerun the same command after a stop.
# Log: comparison/output/logs/run_<stamp>.log (tail -f it to follow).
set -euo pipefail
cd "$(dirname "$0")/.."
MODE="${1:-all}"
STAMP="$(date +%Y%m%d_%H%M%S)"
mkdir -p comparison/output/logs
LOG="comparison/output/logs/run_${MODE}_${STAMP}.log"

steps=""
case "$MODE" in
  all)     steps="Rscript comparison/01_build_inputs.R && Rscript comparison/02_run_methods.R && Rscript comparison/03_score.R" ;;
  methods) steps="Rscript comparison/02_run_methods.R && Rscript comparison/03_score.R" ;;
  score)   steps="Rscript comparison/03_score.R" ;;
  *) echo "Unknown mode: $MODE (all, methods or score)" >&2; exit 1 ;;
esac
steps="$steps && Rscript -e 'rmarkdown::render(\"comparison/04_report.Rmd\", output_dir = \"comparison/output\")'"

CAFFEINATE=""
if command -v caffeinate > /dev/null; then CAFFEINATE="caffeinate -i"; fi
nohup $CAFFEINATE bash -c "$steps" > "$LOG" 2>&1 &
echo "Method comparison started ($MODE): $LOG"
