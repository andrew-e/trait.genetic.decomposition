# trait.genetic.decomposition

Analyses for the Trait Decomposition and Correspondence (TDAC) paper. The
method itself lives in [gpmapr](https://github.com/MRCIEU/gpmapr)
(`decompose_trait()`, `trait_correspondence()` and their annotation and
reports); this repository holds everything that tests, applies or compares
it.

## What is where

| Folder | Contents |
|---|---|
| `R/` | Method-comparison functions (`comparison_inputs()`, `run_comparison_method()`, `score_method_fit()`), trait simulators (`simulate_trait()`, `simulate_trait_pair()`), their evaluation (`evaluate_univariate_simulation()`, `map_programs_to_planted()`), Monte Carlo standard errors (`mcse_*()`, `ademp_summarise()`) and the shared-settings helpers (`resolve_ebmf_settings()`) |
| `tests/` | Tests of the simulators and settings helpers |
| `vignettes/` | Simulation studies (null, recovery, multi-trait), the T2D, BMI and multi-trait analyses, and the shared analysis settings `_ebmf_settings.yml` |
| `scripts/` | Render grids for the simulation vignettes, noise calibration and tissue-enrichment diagnostics |
| `runs/` | Run scripts for the real-data fits whose results are in the 054 OneDrive folder (see `runs/README.md`) |
| `article/` | Manuscript and supplementary sources (R Markdown) and the overview figure |
| `inst/extdata/suzuki2024/` | Suzuki et al. (2024) T2D cluster tables used as a benchmark (`data-raw/suzuki2024.R`) |
| `data-raw/` | Scripts that build the Suzuki tables and gpmapr's simulated test fixtures |
| `comparison/` | The method comparison: TDAC against bNMF, GFA, hard clustering and truncated SVD on the same T2D loci, scored against the Suzuki and Smith clusters (see `comparison/README.md`); its functions are in `R/comparison_*.R` |

## Setup

The package depends on gpmapr, which attaches with it:

``` r
# install.packages("pak")
pak::pak("MRCIEU/gpmapr@feature/coloc-consistency")
devtools::install()          # or devtools::load_all() while working here
library(trait.genetic.decomposition)
```

To use a development checkout of gpmapr instead of the installed copy, set
`GPMAPR_PATH` before rendering a vignette or running a script:

``` sh
GPMAPR_PATH=~/Documents/Projects/gpmap/gpmapr Rscript -e 'rmarkdown::render("vignettes/univariate-analysis-suzuki-t2d.Rmd")'
```

The vignettes and scripts load this package with `devtools::load_all()` from
the repository root, so they run from a checkout without installing it.

## History

The simulators, vignettes, scripts and article sources moved here from gpmapr
(branch `feature/coloc-consistency`, commit `b52f3f9`) on 23 Dec 2026; their
earlier history is in gpmapr. The run scripts in `runs/` were copied from the
054 OneDrive folder at the same time.
