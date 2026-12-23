# Method comparison

Runs TDAC and other ways of splitting a trait's loci into groups on the same
type 2 diabetes (T2D) loci, and scores every result the same way against
published T2D clusters. It answers the AJHG requirement that a method be
evaluated against existing approaches, and separates what each of TDAC's
choices contributes: the colocalisation input, and the factorisation.

## Methods

| Arm | Method | Kind | Why it is here | Implementation |
|---|---|---|---|---|
| TDAC | EBMF on the colocalisation matrix | soft | The method | `gpmapr::decompose_trait()`; high and medium programs |
| TDAC on summary statistics | The same EBMF and settings on summary statistics | soft | Input ablation: what the colocalisation input adds | `decompose_trait()` on a trait object built from the summary-statistic grid |
| bNMF | Bayesian NMF | soft | The established soft clustering of T2D loci (Udler 2018; Smith, Deutsch 2024) | The Udler lab's own pipeline functions (`prep_z_matrix()`, `BayesNMF.L2EU`, Method M cutoff) from bnmf-clustering |
| GFA | EBMF factor analysis of GWAS summary statistics | soft | The closest model: also EBMF (flashier), with sample-overlap correction (Morrison 2026) | `GFA::gfa_fit()` with sample sizes and `R_pt()` |
| k-means, hierarchical (Ward), Louvain | Hard clustering | hard | One cluster per locus, like Suzuki et al.'s non-overlapping clusters; Louvain as in Supplementary Note 7 | `stats::kmeans()`, `stats::hclust()`, `igraph::cluster_louvain()` |
| Truncated SVD | DeGAs-style decomposition | soft | The decomposition core of phenome-wide methods (DeGAs) | `irlba::irlba()` |

Not run, and kept to Table 1 of the paper: GUIDE (a preprint, in Python; it
starts from a truncated SVD, which the tSVD arm covers), FactorGo (a
phenome-wide variational factor model over thousands of traits, in
Python/JAX), PathGPS (pathway-level, needs a null-SNP covariance) and DeGAs as
published (its own 2,138-phenotype UK Biobank matrix; its SVD core is run).

## Design

- **Same loci.** The target's colocalising loci from one TDAC result
  (`config.yml`: `result`, `target`; by default the T2D upload in
  `rerun_beb0059/D_t2d_metabolic.rds`).
- **Same traits.** TDAC's background traits after its duplicate and proxy
  removal. The `suzuki37` panel keeps only Suzuki et al.'s 37 clustering
  traits, for the published approaches on their own traits.
- **Two inputs** on one grid, both on the target's risk allele:
  - `coloc`: the matrix TDAC factorises (z where the trait colocalises with
    the locus, missing elsewhere);
  - `sumstats`: z from summary statistics. The GPMap stores, at each coloc
    group's variant, every study with a fine-mapped signal in that LD block
    (`gpmapr::associations()`); OpenGWAS fills the rest (`ieugwasr`, by rsid
    with LD proxies); anything still missing is 0, as the bNMF pipeline does.
- **Each method's own preprocessing.** bNMF: its p-value and correlation
  pruning, sample-size scaling and positive/negative split. GFA: z-scores,
  sample sizes and a residual correlation from null cells. Hard clustering
  and tSVD: TDAC's preprocessing (asinh with scale 5, unobserved cells 0).
  bNMF is also run after TDAC's asinh compression, because a few extreme
  z-scores (up to 1,000 in the T2D colocalisation matrix) otherwise dominate
  its squared-error fit (`*_asinh` arms): on the raw matrix it returned three
  clusters holding seven loci.
- **Seeds.** Five per arm (three for TDAC, whose refits take longest).

The arms are listed in `config.yml`.

## Scoring

The same code scores every fit (`score_method_fit()`), over the loci that
match a benchmark variant (r^2 >= 0.8 in the GPMap's LD, or the same variant):

| Benchmark | Clusters | Kind | Source |
|---|---|---|---|
| Suzuki et al. 2024 | 8 | hard (non-overlapping) | `inst/extdata/suzuki2024` (index SNVs and profiles over 37 traits) |
| Smith, Deutsch et al. 2024 | 12 (multi-ancestry) | soft (bNMF) | Cluster weights in bnmf-clustering (`Smith_Deutsch_NatureMedicine_2024`) |

| Metric | Meaning |
|---|---|
| programs, size | Number of programs or clusters; median members |
| assigned, per locus | Share of loci in any program; mean programs per assigned locus |
| enriched, recovered | Programs enriched for a cluster (hypergeometric, BH q <= 0.05); clusters with an enriched program |
| fold, cosine | Mean over clusters of the best fold enrichment and of the best cosine between a program's trait loadings and the cluster's profile (Suzuki) |
| ARI | Adjusted Rand index with the benchmark's labels (loci in one cluster, each labelled by its strongest program) |
| multi-cluster | For loci in two or more Smith clusters: the share for which two are recovered through different programs (a program is matched to its most significant cluster). A hard method cannot recover two |
| stability | Between seeds: best-match cosine of trait profiles, and ARI of the loci's labels |
| minutes | Run time of one fit |

Read the two benchmarks together. The Smith clusters come from bNMF, which
favours bNMF; the Suzuki clusters are non-overlapping, which favours the hard
methods on ARI. Neither is ground truth.

## Running

``` sh
bash comparison/setup_external.sh       # bnmf-clustering, GFA, ieugwasr at pinned commits
bash comparison/run_all.sh              # everything, in the background under caffeinate -i
tail -f comparison/output/logs/run_all_*.log
```

Or step by step from the repository root:

``` sh
Rscript comparison/01_build_inputs.R    # inputs and benchmark matches (GPMap API; OpenGWAS token)
Rscript comparison/02_run_methods.R     # every arm and seed; or name arms: ... tdac_coloc bnmf_sumstats
Rscript comparison/03_score.R           # scores/*.csv
Rscript -e 'rmarkdown::render("comparison/04_report.Rmd", output_dir = "comparison/output")'
```

- `GPMAPR_PATH`: use a gpmapr checkout instead of the installed package.
- `OPENGWAS_JWT`: the OpenGWAS token (in the environment or `~/.Renviron`),
  needed when `sumstats: opengwas: true`.
- `COMPARISON_CONFIG`: another settings file.

API results are cached in `output/cache/` and every fit is saved in
`output/fits/`, so each step resumes where it stopped. `output/` and
`external/` are not tracked by git.

Run times measured on two cores with the T2D colocalisation input (528 loci,
529 traits): bNMF 4-5 s per repetition (25 repetitions per fit), k-means
with K chosen by silhouette 16 s, hierarchical clustering, Louvain and tSVD
under a second. GFA's residual correlation took 73 s on a dense grid of the
same size. TDAC refits and GFA fits take longer; expect the full run to take
several hours.

## Checks before reading the results

- The report's input table gives the sign concordance of the summary
  statistics with the colocalisation input over strong cells. It should be
  close to 1 for both sources; if the OpenGWAS value is low, set
  `map_effect_allele: first`.
- On the first run, look at a few OpenGWAS rows that came from LD proxies,
  to confirm how `ieugwasr` reports a proxy's alleles.
- The earlier Suzuki match (missing-SE analysis) found 196 of 1,289 index
  SNVs at r^2 >= 0.8; the report gives the counts for this run.

## Code

| File | What |
|---|---|
| `R/comparison_inputs.R` | `comparison_inputs()`, `add_sumstats_input()`, `comparison_matrix()` |
| `R/comparison_benchmarks.R` | `benchmark_suzuki2024()`, `benchmark_smith2024()`, `match_benchmark()`, `use_benchmark_matches()` |
| `R/comparison_methods.R` | `comparison_methods()`, `run_comparison_method()` and the method wrappers |
| `R/comparison_scoring.R` | `score_method_fit()`, `stability_across_seeds()` |
| `tests/testthat/test_comparison.R` | Every method, the inputs, matching and scoring on a simulated trait |
| `comparison/0*_*.R`, `04_report.Rmd`, `run_all.sh` | The run |
