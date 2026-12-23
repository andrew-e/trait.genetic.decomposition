#!/usr/bin/env bash
# Fetch the external code the comparison runs, at the commits it was written
# against:
#   - bnmf-clustering (Udler lab; Smith, Deutsch et al. 2024) into
#     comparison/external/bnmf-clustering. The repository has no licence file,
#     so it is cloned here, not copied into this repository.
#   - GFA (Morrison et al. 2026) and ieugwasr, installed into the R library.
#
#   bash comparison/setup_external.sh
set -euo pipefail
cd "$(dirname "$0")/.."

BNMF_COMMIT=107d9900819933c585ba1c6f1164a853c15f6510
GFA_COMMIT=9ca59b1645f5334ea2ea15decd1e873208efd054

mkdir -p comparison/external
if [ ! -d comparison/external/bnmf-clustering/.git ]; then
  git clone https://github.com/gwas-partitioning/bnmf-clustering.git comparison/external/bnmf-clustering
fi
git -C comparison/external/bnmf-clustering fetch --quiet origin
git -C comparison/external/bnmf-clustering checkout --quiet "$BNMF_COMMIT"
echo "bnmf-clustering at $(git -C comparison/external/bnmf-clustering rev-parse --short HEAD)"

Rscript -e "
if (!requireNamespace('remotes', quietly = TRUE)) install.packages('remotes')
if (!requireNamespace('GFA', quietly = TRUE) || !identical(packageDescription('GFA')\$RemoteSha, '$GFA_COMMIT')) {
  remotes::install_github('jean997/GFA@$GFA_COMMIT', upgrade = 'never')
}
for (p in c('ieugwasr', 'cluster', 'irlba', 'tibble', 'readr', 'yaml')) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
cat('GFA', as.character(packageVersion('GFA')), '; ieugwasr', as.character(packageVersion('ieugwasr')), '\n')
"
