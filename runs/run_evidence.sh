#!/usr/bin/env bash
# Start program_evidence.R in the background under `caffeinate -i`, so it keeps running with the
# Terminal closed and the Mac doesn't idle-sleep. No need to add caffeinate yourself; the command
# returns straight away. Run it after the comparisons have finished (it reads their results).
#
#   bash run_evidence.sh            # coverage-aware phi and SNP evidence on the newest results/rerun_<commit>/
#   bash run_evidence.sh phi        # coverage-aware phi only (no downloads)
#   bash run_evidence.sh snp        # SNP evidence only (downloads the uploads' summary statistics)
#   bash run_evidence.sh all results/gates_beb0059/lfsr0.02_F0.25   # another results folder
#
# Outputs go into the results folder (evidence_*.csv); the log into analyses/logs/.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
MODE="${1:-all}"
DIR="${2:-}"
STAMP="$(date +%Y%m%d_%H%M%S)"

if pgrep -f "Rscript run_comparisons.R" > /dev/null; then
  echo "A comparison run is still going (see analyses/logs/); start the evidence once it has finished." >&2
  exit 1
fi
if pgrep -f "Rscript program_evidence.R" > /dev/null; then
  echo "An evidence run is already going (see analyses/logs/)." >&2
  exit 1
fi

nohup caffeinate -i Rscript program_evidence.R "$MODE" ${DIR:+"$DIR"} > "logs/evidence_${MODE}_${STAMP}.log" 2>&1 &
echo "Evidence started ($MODE): analyses/logs/evidence_${MODE}_${STAMP}.log"
