# Method comparison on ieup1: plan

Written 23 Dec 2026 (revised the same day) for whoever runs the comparison on
ieup1: Andrew, or an agent working there. It replaces the API-based route in
`comparison/README.md` for the summary-statistic inputs. Read this file,
`comparison/README.md` and `R/comparison_*.R` before starting.

## 1. Aim and scope

The paper must show that TDAC was "appropriately evaluated against existing
approaches" (AJHG). TDAC fills a locus x trait cell only when the two traits
colocalise and sets every other cell to 0; the other methods use every z-score.
The comparison answers two questions, and measures what each method costs to run:

1. Does starting from colocalisation give better programs than using every
   z-score? (The paper's central claim.)
2. How do TDAC's programs compare with the established methods for T2D, run as
   their authors run them?

| Arm | Status | Why |
|---|---|---|
| TDAC on its colocalisation input | Core | The method (stored fit, plus refits for seeds 2-3) |
| TDAC on the complete z-score grid | Core | Input test: the same EBMF on every z-score, nothing set to 0 |
| bNMF, end to end from the T2D GWAS | Core | The T2D standard, run as published, including its own variant selection; gives its true run time |
| bNMF on the shared T2D loci | Core | Like-for-like scoring with TDAC |
| k-means, K = 8, on Suzuki et al.'s 37 traits | Core, cheap | Suzuki et al.'s own approach; numbers for the hard-clustering note |
| GFA on T2D plus the 37 traits, through its own pipeline | If time allows | One genome-wide factor model run properly |
| GUIDE, DeGAs, FactorGo, Ward, Louvain, panels of all 529 traits | Out | Different question (structure across many traits) or already covered (Louvain: Supplementary Note 7); Table 1 discusses them |

Keep the comparison to about a week of work. It must not hold up the code
freeze and rerun, the final simulations or the second example.

## 2. Ground rules on ieup1

- The GPMap Dec 2026 ingestion is running on ieup1 (round 1 started 21 Dec,
  expected to finish about 25 Dec; round 2 follows; see
  `final_list/IEUP1_RUNBOOK.md` and `IEUP1_RUNBOOK_ROUND2.md`). Do not slow it
  or touch its files: run under `nice -n 19 ionice -c3`, cap cores (start with
  4) and agree large jobs with Andrew. Timings taken while the ingestion runs
  are not comparable with later ones; note the machine load with each timing.
- Treat all GPMap and GWAS data as read-only. Write only to a working folder
  outside the pipeline's, for example `/local-scratch/<user>/tdac_comparison/`
  (extracts, fits, scores, logs). Code and small tables go in this repository;
  large files stay out of git.
- Git: commits authored as Andrew Elmore <andrew.elmore@bristol.ac.uk>, no
  Co-Authored-By lines; never push.
- Keep `comparison/ieup1/RUNLOG.md`: this repository's and gpmapr's commits,
  the GPMap data version, each external tool's commit or version, and every run
  with its date.

## 3. Step 0: map the data before writing code

Do not assume file layouts. Find each item, inspect it (schema, a few rows,
counts) and record in `comparison/ieup1/DATA_MAP.md`: path, format, build,
columns, which allele the effect refers to, beta/se or z, how missing values
are marked, and whether values were imputed.

| Item | Used for | Where to look (to confirm) |
|---|---|---|
| `associations_full.db` | Fast lookups of stored associations | GPMap pipeline output (ask Andrew) |
| Study extraction files (`study_extractions.tsv.gz` and the per-study files not yet in the database) | T2D's fine-mapped signals | `latest/studies_processed/` (`extracted/`) |
| Standardised full summary statistics per study | Complete z-scores in GPMap's coding | `latest/studies_processed/.../standardised/` |
| Original full GWAS | bNMF's and GFA's own pipelines | `/local-scratch/data/hg38/curated-gwas/`, `/local-scratch/data/hg37/curated-gwas/` (each with `metadata.csv`); the OpenGWAS store `/local-scratch/data/opengwas/opengwasdb/stores` (`ogquery`); others Andrew names |
| The T2D GWAS (2DGGI EUR upload, GUID `c6d2e20f-6ece-d093-78ee-37534547c466`) | Target loci; input to bNMF's and GFA's pipelines | The upload's processed files, or the original T2DGGI EUR file (ask Andrew) |
| LD reference | Proxies (r^2 >= 0.8), clumping | GPMap's UKB EUR reference; a 1000 Genomes EUR plink set for GFA |
| LD scores (`eur_w_ld_chr`) | GFA's sample-overlap correction | Ask Andrew, or download |
| Trait id to study and file mapping | Linking traits to files | GPMap study list; the decomposition's `fit$coloc_groups` (`trait_id`, `study_id`, `study`, `unique_study_id`) |
| The TDAC result | Loci, traits and programs | `054 - Trait Decomposition/analyses/results/rerun_beb0059/D_t2d_metabolic.rds` (copy from OneDrive) |

Where sources overlap (database, standardised file, original GWAS), check that
they agree and note differences.

## 4. Which GPMap version (Andrew decides)

The TDAC result (beb0059) was fitted on the production GPMap; the ingestion on
ieup1 blocks or replaces studies (for example GLGC 2021 lipids for UK Biobank
lipids). (a) For development, use beb0059's 529 background traits matched by
study name and report any missing on ieup1. (b) For the paper, refit TDAC on the
new GPMap after the ingestion (the code freeze) and run on that. Switching
should mean changing one file in the config.

## 5. Design

### Loci and values

- **Loci.** `extractions`: the T2D study extractions with p < 5e-8, one lead
  variant per credible set, whether or not anything colocalises. `tdac`: TDAC's
  528 colocalising loci. Every arm is scored on its own loci and on the loci the
  arms share.
- **Complete z-score grid.** Every background study's z-score at each locus's
  lead variant, on the T2D risk allele: from `associations_full.db` where
  stored, otherwise the standardised file; the best LD proxy at r^2 >= 0.8 if
  the variant is absent; otherwise missing (counted, never set to 0). Flag
  imputed values and report their share.
- **Trait panels.** `suzuki37`: Suzuki et al.'s 37 clustering traits as mapped
  in `inst/extdata/suzuki2024/trait_map.csv`. `all` (TDAC's 529 traits) only for
  TDAC on the complete grid, so the input test uses TDAC's own traits.

### Arms

- **TDAC on the complete grid** (`all` traits, `extractions` and `tdac` loci):
  TDAC's settings with `max_snp_fraction = 1`, since every trait now has a value
  at every locus.
- **bNMF end to end.** The Udler lab's pipeline (bnmf-clustering, pinned in
  `comparison/setup_external.sh`) from the T2D GWAS and the 37 traits' full
  GWAS: its variant selection and LD pruning, proxy search, z-score lookup and
  QC, then 25 repetitions and the Method M cutoff. Its pruning and proxy steps
  use LDlink (needs `LDLINK_TOKEN` and internet). If ieup1 cannot reach LDlink,
  use the pipeline's own `snp_clump()` or plink with the local reference, and
  record the substitution.
- **bNMF on shared loci.** The same fitting step on the complete grid at the
  `extractions` and `tdac` loci (`suzuki37` traits), raw and after TDAC's asinh
  compression (a few extreme z-scores otherwise dominate its fit).
- **k-means, K = 8**, on the complete grid at both locus sets, `suzuki37` traits.
- **GFA (if time allows).** `jean997/gfa_pipeline` with the pinned GFA on T2D
  plus the 37 traits' full GWAS: its defaults (LD pruning r^2 < 0.01 within
  1 Mb, prioritised by p-value; residual correlation by LD score regression;
  allele frequency > 0.01). Score the factors with a clear T2D loading (T2D's
  factor-loading lfsr < 0.05) at the T2D loci matched to GFA's variants (same
  variant or r^2 >= 0.8); a locus belongs to a factor when its loading's
  lfsr < 0.02.

All fits use the standard form (`W`, `H`, `membership`) and
`score_method_fit()`; five seeds per arm (three for TDAC refits).

## 6. Run time: measure every step, including the preparation

A method's time must include everything it needs before it can fit, not only
the fit. In the API-based tests, bNMF took about 2 minutes for 25 repetitions,
but on a matrix someone else had already built: its variant selection, pruning,
proxy search and lookups were not timed. Record the same stages for every
method:

| Stage | TDAC | bNMF | GFA |
|---|---|---|---|
| 1. Data the method needs | GPMap's precomputed results (fetched from the API or read on ieup1); for an uploaded trait, GPMap's upload processing (fine-mapping and colocalisation of the upload) | The target GWAS and one full GWAS per trait | One full GWAS per trait, the target included; LD reference and LD scores |
| 2. Locus selection | Done by GPMap (upload processing) | Variant selection from the target GWAS, LD pruning | Genome-wide LD pruning |
| 3. Matrix assembly | Pleiotropy matrix from coloc groups (inside `decompose_trait()`) | Proxy search, z-score lookup across trait files, QC, scaling | Reading and harmonising every file; residual correlation (LD score regression) |
| 4. Fit | EBMF, validation and tiers | 25 repetitions | GFA fit |
| 5. After the fit | Annotation | Method M cutoff, summaries | Post-fit checks |

- **TDAC's preparation.** For the T2D upload, take GPMap's upload processing
  time from the upload's records (submission to completion; ask Andrew where
  they are). For a trait already in GPMap, stage 1 is the API fetch: time
  `trait(id, include_associations = TRUE)` and the duplicate and proxy lookups.
  Report GPMap's one-off build separately as shared infrastructure, not per
  analysis.
- **How to time.** Wrap each stage in `/usr/bin/time -v` (wall time, CPU time,
  peak memory) or log `proc.time()` at the start and end of each stage; use
  Snakemake's `benchmark:` directive for the GFA pipeline. Repeat each fit three
  times and report the median.
- **Record with each timing:** the machine (CPU model, cores used, RAM), the
  load from other jobs, and the data read or downloaded (number of files and
  GB). Files already on ieup1 were not downloaded during the run, so report
  their sizes; give download times separately where known.
- **Also time TDAC on Andrew's Mac** (stages 1 to 5 for the T2D decomposition),
  so the paper can say what it takes on a laptop. Earlier fits there took about
  1 minute for T2D (529 traits x 415 loci) and 1.5 minutes for BMI (579 x 890),
  for the decomposition step alone (`results/missing_se/fit_summary.csv`).

Output: `comparison/ieup1/run_times.csv` with one row per method, stage and
repetition (method, stage, wall seconds, CPU seconds, peak memory, cores,
files, GB, machine, load, date), and a summary table in the report.

## 7. Code to add to this repository

1. **Complete grid from ieup1 data** (`R/comparison_ieup1.R`, or Python writing
   the same structure): `extraction_loci(target, p_threshold)` and
   `full_z_grid(loci, traits, sources, ld_reference, min_r2 = 0.8)`, returning a
   `tgd_comparison_inputs` object with `loci_source` (`"extractions"` or
   `"tdac"`) and a matrix of each cell's source (database, file, proxy, missing).
2. **No zero fill:** `add_sumstats_input()` gets `fill_zero = FALSE` by default;
   every method reports the missing cells it saw and what it did with them.
3. **Shared-loci scoring:** a `loci` argument to `score_method_fit()`.
4. **External pipelines:** `as_method_fit(W, H, membership, ...)` to wrap bNMF's
   and GFA's pipeline outputs; scripts under `comparison/pipelines/` for bNMF end
   to end and the GFA pipeline config, both writing stage timings.
5. **Stage timing:** a small helper that appends to `run_times.csv`, used by
   every step.
6. **Config:** `comparison/config_ieup1.yml` (paths in one block at the top);
   `run_all.sh` uses `nice`/`ionice` instead of `caffeinate` on Linux.
7. **Tests** for the new functions on small synthetic files; the whole suite
   must still pass.

## 8. Checks before reading any result

- Sign concordance of the complete grid with TDAC's colocalisation z-scores
  over cells both have (|z| > 3): close to 1.
- Missing cells, imputed values and LD proxies per trait.
- T2D extractions at 5e-8; how many fall in TDAC's loci; Suzuki and Smith
  variants matched to each locus set.
- bNMF end to end: the variants it selected, and how they overlap the
  extraction loci.
- GFA: convergence, number of factors, LD score regression intercepts.
- Stability across seeds for every arm.

## 9. Deliverables

- `comparison/ieup1/DATA_MAP.md`, `RUNLOG.md`, `run_times.csv`.
- Scores (`summary.csv`, `enrichment.csv`, `profiles.csv`, `stability.csv`) and
  the rendered report (with shared-loci scoring and the run-time table), copied
  to the 054 OneDrive folder.
- `comparison/ieup1/FINDINGS.md`: what was run, what failed, anything
  unresolved, and the numbers for the paper's comparison placeholders, the
  hard-clustering note and a run-time table.

## 10. Order of work

1. Data map; agree the GPMap version and compute budget with Andrew.
2. Extraction loci and the complete grid; checks.
3. TDAC on the complete grid; bNMF and k-means on shared loci; scoring.
4. bNMF end to end with stage timings.
5. GFA if time allows.
6. TDAC timings on the Mac; report and findings.

## 11. Decisions for Andrew

- GPMap version: (a) beb0059 study set now, or (b) refit after the ingestion.
- Where the T2D full summary statistics and the upload's processing records are.
- Compute on ieup1 while the ingestion runs (cores, when); whether LDlink can
  be reached from ieup1.
- Whether to run GFA.
