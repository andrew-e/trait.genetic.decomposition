# Run scripts for the real-data fits

These are the scripts that produced the decomposition and correspondence
results in the 054 project folder (OneDrive:
`054 - Trait Decomposition/analyses/`). They were copied here from that
folder on 23 Dec 2026 when the analysis code moved out of gpmapr; results,
reports and logs stay in OneDrive (the scripts write there by absolute path).

| Script | Wrapper | What it runs |
|---|---|---|
| `run_comparisons.R` | `run.sh`, `run_update.sh` | `trait_correspondence()` comparisons A-D (uploaded GWASes; T2D with triglycerides, HDL and HbA1c), reruns, gate variants, re-uploads and the Dec 2026 update |
| `program_evidence.R` | `run_evidence.sh` | Coverage-aware phi and SNP-level evidence for a results folder |
| `missing_se_sensitivity.R` | `run_missing_se.sh` | Sensitivity to `ebmf_missing_se` (Supplementary Note 6), with the Suzuki T2D benchmark |
| `calibrate_phi.R` | `run_calibration.sh` | Calibration of `phi_high` (replication and simulation) |
| `single_trait_check.R` | `run_single_trait_check.sh` | Whether single-trait programs can be rescued without admitting null programs |

Each wrapper starts its R script in the background under `caffeinate -i` and
writes a log to `runs/logs/`.

Changes from the OneDrive copies, so they run after the split:

- gpmapr is still loaded from its checkout with `pkgload::load_all()`; the
  branch it must be on defaults to `feature/coloc-consistency` and can be set
  with `GPMAPR_BRANCH`.
- The scripts that use the simulators or the shared settings file also load
  this repository (`TGD_REPO`, default
  `~/Documents/Projects/trait.genetic.decomposition`) and read
  `vignettes/_ebmf_settings.yml` and `inst/extdata/suzuki2024` from it.
- `calibrate_phi.R` renders `vignettes/multitrait-simulations.Rmd` from this
  repository, with `GPMAPR_PATH` pointing at the gpmapr checkout.

The older `run-1.sh` and `run_comparisons-1.R` in OneDrive are earlier
versions of `run.sh` and `run_comparisons.R` and were not copied.
