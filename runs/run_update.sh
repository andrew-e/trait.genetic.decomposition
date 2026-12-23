#!/usr/bin/env bash
# Update for the Dec 2026 meeting, in one go, in the background under `caffeinate -i`:
#   1. download MS (IMSGC 2019 discovery, OpenGWAS ieu-b-18) and write its upload file
#      (gwases/download_gwases.sh ms; needs OPENGWAS_JWT in the environment or ~/.Renviron);
#   2. upload MS to GP map, compared with the 7 existing uploads (gwases/reupload_gwases.R: the
#      deletions are already done and the completed uploads are skipped); waits until it completes,
#      likely a few hours;
#   3. refit B (depression + asthma + RA + MS) and C (depression + asthma + AD + psoriasis + RA)
#      into results/update_<commit>/ (run_comparisons.R update).
#
#   bash run_update.sh
#
# Rerun the same command to resume after a stop: each step skips what is already done.
# Log: analyses/logs/update_<stamp>.log   (tail -f it to follow)
set -euo pipefail
cd "$(dirname "$0")"
if pgrep -f "Rscript reupload_gwases.R" > /dev/null || pgrep -f "Rscript run_comparisons.R" > /dev/null; then
  echo "An upload or comparison run is already going; not starting another." >&2
  exit 1
fi
mkdir -p logs
STAMP="$(date +%Y%m%d_%H%M%S)"
LOG="$PWD/logs/update_${STAMP}.log"
ANALYSES="$PWD"
nohup caffeinate -i bash -c '
  set -euo pipefail
  cd "$1/../gwases"
  echo "=== 1. MS download and upload file ($(date))"
  bash download_gwases.sh ms
  echo "=== 2. MS upload to GP map ($(date))"
  Rscript reupload_gwases.R
  echo "=== 3. comparisons B and C ($(date))"
  cd "$1"
  Rscript run_comparisons.R update
  echo "=== done ($(date))"
' _ "$ANALYSES" > "$LOG" 2>&1 &
echo "Update started: analyses/logs/update_${STAMP}.log"
