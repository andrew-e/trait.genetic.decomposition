# Trait correspondence comparisons of the uploaded GWASes (Dec 2026 meeting).
#
# Run through run.sh (which wraps this in `caffeinate -i`):
#   bash run.sh pilot   # comparison A at low settings (n_rep 1, n_perm 200): checks the pipeline end to end
#   bash run.sh         # all comparisons at full settings
#   bash run.sh rescore # re-score the saved comparisons (no refits) to add the phi p-values, the
#                       # summary-statistic lookup and the single-trait labels, at the package's current
#                       # phi_high; the first previous results are kept as <name>_pre_rescore.rds
#   bash run.sh rerun   # refit every comparison at the package's current settings into
#                       # results/rerun_<commit>/ (the results above are left as they are), and
#                       # compare it with them: results/rerun_<commit>/rerun_vs_previous_*.csv
#   bash run.sh gates   # the rerun (if not already done), then each variant in `gate_variants`
#                       # below into results/gates_<commit>/<variant>/, and the tables comparing
#                       # them: results/gates_<commit>/gates_*.csv
#   bash run.sh gates_pilot # the gates run on comparison A only at low settings (n_rep 1,
#                       # n_perm 200), into results/gates_pilot_<commit>/: checks it end to end
#   bash run.sh single_trait [folder] # add the single_trait programs' matches (a check to use
#                       # with caution; add_single_trait_pairs(), no refits, nothing else changes) to
#                       # every comparison in a results folder (default: the newest results/rerun_*/);
#                       # keeps <name>_pre_single_trait.rds, writes <name>_single_trait_pairs.csv and
#                       # redoes the report
#   bash run.sh reupload # refit A-C on the re-uploaded GWASes (gwases/gpmap_uploads.csv, Dec 2026)
#                       # into results/reupload_<commit>/, and compare with the last fits of the
#                       # old uploads (results/rerun_beb0059/): reupload_vs_before_*.csv, plus
#                       # reupload_bridges.csv (shared loci per upload pair: GPMap's coloc
#                       # records in each direction, and the locus bridge before and after)
#   bash run.sh update  # refit B and C as updated for the Dec 2026 meeting (B = Mostaured's set:
#                       # depression + asthma + RA + MS; C gains depression) into
#                       # results/update_<commit>/, compare with the re-upload fits of the old B and C
#                       # (results/reupload_beb0059/): update_vs_reupload_*.csv, update_bridges.csv
#                       # (shared loci per upload pair) and update_mdd_shared_loci.csv (every locus
#                       # depression shares with each immune trait, and the programs holding it).
#                       # Needs the MS upload (gwases/run_reupload.sh); analyses/run_update.sh does
#                       # the download, the upload and this run in one go.
#
# Comparisons A-C are the uploaded GWASes; D is the T2D upload with GPMap's own triglycerides,
# HDL and HbA1c (the multitrait-analysis vignette's set). After a run, program_evidence.R
# (run_evidence.sh) adds coverage-aware phi and SNP-level evidence to a results folder.
#
# Uses gpmapr from the feature/coloc-consistency branch via pkgload::load_all(), so the
# installed gpmapr is not touched. A comparison whose <name>.rds already exists in its
# output folder is skipped, so a stopped run can be restarted.

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[[1]] else "full"
stopifnot(mode %in% c("full", "pilot", "rescore", "rerun", "gates", "gates_pilot", "single_trait", "reupload",
                      "update"))
pilot <- mode %in% c("pilot", "gates_pilot")
folder_arg <- if (length(args) > 1) args[[2]] else NULL

repo <- path.expand("~/Documents/Projects/gpmap/gpmapr")
analysis_repo <- Sys.getenv("TGD_REPO", path.expand("~/Documents/Projects/trait.genetic.decomposition"))  # this repository
branch <- Sys.getenv("GPMAPR_BRANCH", "feature/coloc-consistency")
project_dir <- path.expand("~/Library/CloudStorage/OneDrive-UniversityofBristol/054 - Trait Decomposition")
analysis_dir <- file.path(project_dir, "analyses")
uploads_csv <- file.path(project_dir, "gwases", "gpmap_uploads.csv")
results_dir <- file.path(analysis_dir, "results")
reports_dir <- file.path(analysis_dir, "reports")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(reports_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}

# --- gpmapr from the branch ------------------------------------------------
current <- system2("git", c("-C", shQuote(repo), "rev-parse", "--abbrev-ref", "HEAD"), stdout = TRUE)
if (!identical(current, branch)) {
  stop("gpmapr repo is on '", current, "', expected '", branch, "'")
}
# Needs the .proxy_table() fix (f07c4a0) for uploads mapped to a trait alone in its duplicate group
if (system2("git", c("-C", shQuote(repo), "merge-base", "--is-ancestor", "f07c4a0", "HEAD")) != 0) {
  stop("gpmapr branch is missing the .proxy_table() fix (commit f07c4a0)")
}
commit <- system2("git", c("-C", shQuote(repo), "rev-parse", "--short", "HEAD"), stdout = TRUE)
# Uncommitted changes to the package code are loaded too (load_all() reads the working tree),
# so they are recorded with the results.
dirty <- length(system2("git", c("-C", shQuote(repo), "status", "--porcelain", "--", "R", "inst"),
                        stdout = TRUE)) > 0
for (pkg in c("pkgload", "rmarkdown", "knitr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Please install.packages(\"", pkg, "\") first")
}
pkgload::load_all(repo, quiet = TRUE, export_all = FALSE)
pkgload::load_all(analysis_repo, quiet = TRUE, export_all = FALSE)  # simulators and settings helpers, moved out of gpmapr
if (mode == "rescore" && !exists(".summary_stat_lookup", envir = asNamespace("gpmapr"), inherits = FALSE)) {
  stop("gpmapr branch has no summary-statistic lookup yet: rescore needs it")
}
if (mode == "single_trait" && !exists("add_single_trait_pairs", envir = asNamespace("gpmapr"), inherits = FALSE)) {
  stop("gpmapr has no add_single_trait_pairs() yet: single_trait needs it")
}
if (mode %in% c("reupload", "update") && !exists(".upload_pair_matches", envir = asNamespace("gpmapr"), inherits = FALSE)) {
  stop("gpmapr has no upload-upload coloc-record match (.upload_pair_matches) yet: reupload needs it")
}
log_msg("gpmapr ", as.character(utils::packageVersion("gpmapr")), " from ", branch, " @ ", commit,
        if (dirty) " (with uncommitted changes to R/ or inst/)" else "", " (mode: ", mode, ")")

# create_report() needs pandoc. Rscript run from Terminal doesn't see RStudio's or
# Quarto's bundled copy, so point rmarkdown at one if pandoc isn't on the PATH.
if (!rmarkdown::pandoc_available()) {
  bundles <- c(
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64",
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/x86_64",
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools",
    "/Applications/RStudio.app/Contents/Resources/app/bin/pandoc",
    "/Applications/quarto/bin/tools/aarch64",
    "/Applications/quarto/bin/tools/x86_64",
    "/Applications/quarto/bin/tools",
    "/opt/homebrew/bin",
    "/usr/local/bin"
  )
  found <- bundles[file.exists(file.path(bundles, "pandoc"))]
  if (length(found) > 0) Sys.setenv(RSTUDIO_PANDOC = found[[1]])
}
log_msg("pandoc available: ", rmarkdown::pandoc_available())

# --- settings (as in vignettes/multitrait-analysis.Rmd) ---------------------
run_settings <- if (pilot) list(n_rep = 1L, n_perm = 200L) else list(n_rep = 2L, n_perm = 3000L)
settings <- gpmap_settings(
  resolve_ebmf_settings(path = file.path(analysis_repo, "vignettes", "_ebmf_settings.yml")),
  n_rep = run_settings$n_rep,
  n_perm = run_settings$n_perm
)
log_msg("n_rep = ", settings$n_rep, ", n_perm = ", settings$n_perm,
        ", min_effective_traits = ", settings$min_effective_traits,
        ", lfsr < ", settings$ebmf_lfsr_threshold, ", |F| > ", settings$ebmf_magnitude_threshold)

# --- membership-gate variants (gates, gates_pilot) ---------------------------
# Each variant overrides the settings above; list() is the settings themselves, which in
# `gates` mode is the rerun. Only EBMF fit / validation keys belong here (gpmap_settings()
# names): all traits of a comparison are fit with the same variant. Add or drop entries
# freely; each variant's folder is named after its settings.
gate_variants <- list(
  list(),
  list(ebmf_lfsr_threshold = 0.05),
  list(ebmf_magnitude_threshold = 0.25),
  list(ebmf_lfsr_threshold = 0.05, ebmf_magnitude_threshold = 0.25),
  list(ebmf_prior = "point_normal")
)

# Folder name of a variant, from its settings: lfsr<t>_F<m>, plus the prior when it is not
# the default.
variant_label <- function(s) {
  paste0(
    "lfsr", format(s$ebmf_lfsr_threshold), "_F", format(s$ebmf_magnitude_threshold),
    if (!identical(s$ebmf_prior, settings$ebmf_prior)) paste0("_", s$ebmf_prior) else ""
  )
}

# --- uploads and their GPMap proxies ----------------------------------------
# proxy: the GPMap trait each upload measures (its duplicate and proxy groups are removed).
# exclude: further GPMap traits of the same disease that are in neither group.
gpmap_ids <- list(
  MDD       = list(proxy = "67",   exclude = character()),
  ASTHMA    = list(proxy = "2495", exclude = c("135", "136")),
  RA        = list(proxy = "1450", exclude = character()),
  AD        = list(proxy = "2001", exclude = c("1979", "3766")),
  PSORIASIS = list(proxy = "2628", exclude = c("1447", "2847")),
  SCZ       = list(proxy = "1459", exclude = character()),
  BIP       = list(proxy = "16",   exclude = c("4262")),
  # MS (IMSGC 2019 discovery, uploaded Dec 2026). Given as GPMap pipeline ids (OpenGWAS dataset
  # ids), which resolve_gpmap_ids() turns into trait ids: GPMap's MS is Andlauer 2016
  # (ebi-a-GCST003566, trait 15 when checked); UKB self-reported MS is in another duplicate group.
  MS        = list(proxy = "ebi-a-GCST003566", exclude = c("ukb-b-17670")),
  # Comparison D, as in vignettes/multitrait-analysis.Rmd: the Suzuki T2D upload (T2DGGI EUR)
  # measures GPMap's T2D (114), plus the insulin traits GPMap does not group with it; the
  # GPMap traits' own duplicate and proxy groups are found automatically.
  T2D       = list(proxy = "114",  exclude = c("3333", "4300", "4403")),
  TG        = list(proxy = NULL,   exclude = c("2236")),
  HDL       = list(proxy = NULL,   exclude = character()),
  HBA1C     = list(proxy = NULL,   exclude = character())
)

# Traits that are not in gwases/gpmap_uploads.csv: the Suzuki T2D upload (uploaded for the
# vignettes) and GPMap's own triglycerides, HDL cholesterol and HbA1c.
other_traits <- c(
  T2D = "c6d2e20f-6ece-d093-78ee-37534547c466",
  TG = "1631",
  HDL = "1630",
  HBA1C = "1640"
)

read_uploads <- function() {
  u <- utils::read.csv(uploads_csv, stringsAsFactors = FALSE)
  ids <- stats::setNames(u$guid, u$key)
  return(c(ids, other_traits[setdiff(names(other_traits), names(ids))]))
}

# --- comparisons -------------------------------------------------------------
# B and C updated 7 Dec 2026 to match the email chain: B is Mostaured's set (depression with the
# three IMIDs he chose: asthma, RA, MS), and C includes depression. The previous B and C are kept
# in `reupload_comparisons` below, which the reupload mode refers to.
comparisons <- list(
  list(name = "A_psychiatric", keys = c("MDD", "SCZ", "BIP"),
       title = "Depression, schizophrenia and bipolar disorder"),
  list(name = "B_depression_immune", keys = c("MDD", "ASTHMA", "RA", "MS"),
       title = "Depression with asthma, RA and multiple sclerosis"),
  list(name = "C_immune_atopic", keys = c("MDD", "ASTHMA", "AD", "PSORIASIS", "RA"),
       title = "Depression with asthma, atopic dermatitis, psoriasis and RA"),
  # GPMap-scale traits (hundreds of loci each), to see whether larger fits give more links
  # and pairs the loci can test.
  list(name = "D_t2d_metabolic", keys = c("T2D", "TG", "HDL", "HBA1C"),
       title = "Type 2 diabetes with triglycerides, HDL cholesterol and HbA1c")
)
if (pilot) {
  comparisons <- comparisons[1]
}
# A-C as they were for the re-upload run (Dec 2026, before MS and depression were added to B and C).
reupload_comparisons <- list(
  comparisons[[1]],
  list(name = "B_depression_immune", keys = c("MDD", "ASTHMA", "RA"),
       title = "Depression with asthma and RA"),
  list(name = "C_immune_atopic", keys = c("ASTHMA", "AD", "PSORIASIS", "RA"),
       title = "Asthma, atopic dermatitis, psoriasis and RA")
)
# The comparisons the update mode refits (B and C).
update_names <- c("B_depression_immune", "C_immune_atopic")

# GPMap's duplicate table and the pathway mappings, fetched once rather than for every trait.
shared <- list(duplicates = NULL, mappings = NULL)
# GPMap ids given as pipeline ids (e.g. "ebi-a-GCST003566") are turned into trait ids.
resolve_gpmap_ids <- function(ids) {
  wanted <- unique(unlist(lapply(ids, function(e) return(c(e$proxy, e$exclude)))))
  wanted <- wanted[!grepl("^[0-9]+$", wanted)]
  if (length(wanted) == 0) return(ids)
  tr <- all_traits()
  key_col <- intersect(c("pipeline_id", "study_name"), names(tr))
  if (length(key_col) == 0) stop("all_traits() has no pipeline_id column to resolve ", paste(wanted, collapse = ", "))
  map <- stats::setNames(as.character(tr$id), as.character(tr[[key_col[[1]]]]))
  missing <- setdiff(wanted, names(map))
  if (length(missing) > 0) stop("GPMap has no trait with pipeline id ", paste(missing, collapse = ", "))
  to_id <- function(v) {
    if (length(v) == 0) return(v)
    return(unname(ifelse(grepl("^[0-9]+$", v), v, map[v])))
  }
  out <- lapply(ids, function(e) return(list(proxy = to_id(e$proxy), exclude = to_id(e$exclude))))
  log_msg("GPMap ids resolved: ", paste(wanted, "->", map[wanted], collapse = ", "))
  return(out)
}

if (!mode %in% c("rescore", "single_trait")) {
  gpmap_ids <- tryCatch(resolve_gpmap_ids(gpmap_ids), error = function(e) {
    log_msg("could not resolve GPMap pipeline ids (", conditionMessage(e), "); comparisons with MS will stop")
    return(gpmap_ids)
  })
  shared$duplicates <- trait_duplicates()
  shared$mappings <- tryCatch(pathway_mappings(), error = function(e) {
    log_msg("pathway mappings unavailable (", conditionMessage(e), "); each trait will try again")
    return(NULL)
  })
}

# CSV of a result table; list columns are collapsed to "a; b" strings.
write_table <- function(df, path) {
  tryCatch({
    df <- as.data.frame(df)
    for (col in names(df)[vapply(df, is.list, logical(1))]) {
      df[[col]] <- vapply(df[[col]], function(v) paste(unlist(v), collapse = "; "), character(1))
    }
    utils::write.csv(df, path, row.names = FALSE)
  }, error = function(e) log_msg("could not write ", basename(path), ": ", conditionMessage(e)))
}

# PCS and NDS (coloc consistency) between every pair of the comparison's traits,
# from the anchors' own coloc groups (fetched with associations by decompose_trait()).
write_coloc_consistency <- function(x, ids, labels, prefix) {
  # An upload's coloc groups carry character trait ids and a GPMap trait's integer ones.
  cg <- dplyr::distinct(dplyr::bind_rows(lapply(x$decompositions, function(d) {
    g <- d$coloc_groups
    g$trait_id <- as.character(g$trait_id)
    return(g)
  })))
  pcs <- pcs_matrix(ids, coloc_groups = cg)
  nds <- nds_matrix(ids, coloc_groups = cg)
  for (m in c("pcs", "nds")) {
    mat <- get(m)
    dimnames(mat) <- list(labels, labels)
    utils::write.csv(mat, paste0(prefix, "_", m, ".csv"))
  }
  log_msg("PCS:\n", paste(utils::capture.output(print(round(stats::setNames(pcs, NULL), 3))), collapse = "\n"))
}

# Tables, coloc consistency and report of one comparison. The coloc consistency does not
# depend on the fit, so the gate variants skip it (coloc = FALSE).
write_outputs <- function(x, name, ids, keys, results = results_dir, reports = reports_dir,
                          coloc = TRUE) {
  print(x)
  prefix <- file.path(results, name)
  write_table(links(x), paste0(prefix, "_links.csv"))
  write_table(families(x), paste0(prefix, "_families.csv"))
  if (!is.null(x$lookup)) write_table(x$lookup, paste0(prefix, "_lookup.csv"))

  if (coloc) {
    tryCatch(
      write_coloc_consistency(x, ids, keys, prefix),
      error = function(e) log_msg("PCS/NDS failed for ", name, ": ", conditionMessage(e))
    )
  }
  tryCatch({
    report <- create_report(x, file.path(reports, paste0(name, ".html")),
                            include_traits = TRUE, open = FALSE)
    log_msg("report: ", report)
  }, error = function(e) log_msg("report failed for ", name, ": ", conditionMessage(e)))
}

# Re-score a saved comparison from its decompositions (no refits): the tiers are unchanged,
# and the result gains the phi p-values and the summary-statistic lookup.
rescore <- function(cmp) {
  rds <- file.path(results_dir, paste0(cmp$name, ".rds"))
  if (!file.exists(rds)) {
    log_msg("skip rescore of ", cmp$name, ": ", rds, " does not exist")
    return(invisible(NULL))
  }
  old <- readRDS(rds)
  log_msg("=== rescore ", cmp$name)
  started <- Sys.time()
  tryCatch({
    # The saved settings, with the package's current phi_high (0.80 since the calibration; the
    # saved comparisons were run at 0.85).
    rescore_settings <- gpmap_settings(old$settings, phi_high = gpmap_settings()$phi_high)
    log_msg("phi_high ", old$settings$phi_high, " -> ", rescore_settings$phi_high)
    x <- trait_correspondence(old$decompositions, settings = rescore_settings, verbose = TRUE)
    same_tiers <- identical(
      x$pairs[order(x$pairs$program_id_a, x$pairs$program_id_b), "tier"],
      old$pairs[order(old$pairs$program_id_a, old$pairs$program_id_b), "tier"]
    )
    log_msg("tiers unchanged: ", same_tiers)
    x$run_info <- c(old$run_info[setdiff(names(old$run_info), c("commit", "rescored_commit"))],
                    list(commit = old$run_info$commit, rescored_commit = commit))
    backup <- file.path(results_dir, paste0(cmp$name, "_pre_rescore.rds"))
    if (!file.exists(backup)) file.copy(rds, backup)
    saveRDS(x, rds)
    log_msg("saved ", rds, " (", format(round(difftime(Sys.time(), started, units = "mins"), 1)), ")")
    write_outputs(x, cmp$name, old$run_info$guids, old$run_info$keys)
  }, error = function(e) {
    log_msg("FAILED rescore of ", cmp$name, ": ", conditionMessage(e))
  })
  return(invisible(NULL))
}

# Fit, save and write out one comparison into `results` / `reports`, unless its <name>.rds is
# already there. Returns the result (read back when it was skipped), or NULL if it failed.
run_comparison <- function(cmp, run_settings, results, reports, name = cmp$name, coloc = TRUE,
                           variant = NULL) {
  dir.create(results, showWarnings = FALSE, recursive = TRUE)
  dir.create(reports, showWarnings = FALSE, recursive = TRUE)
  rds <- file.path(results, paste0(name, ".rds"))
  if (file.exists(rds)) {
    log_msg("skip ", name, " (", rds, " exists)")
    return(readRDS(rds))
  }

  keys <- cmp$keys
  guids <- read_uploads()
  missing <- setdiff(keys, names(guids))
  if (length(missing) > 0) {
    log_msg("dropping ", paste(missing, collapse = ", "), " from ", name, " (not uploaded)")
    keys <- setdiff(keys, missing)
  }
  if (length(keys) < 2) {
    log_msg("skip ", name, ": fewer than two traits")
    return(NULL)
  }
  ids <- unname(guids[keys])

  log_msg("=== ", name, if (!is.null(variant)) paste0(" [", variant, "]") else "", ": ",
          paste(keys, collapse = ", "))
  started <- Sys.time()
  tryCatch({
    x <- trait_correspondence(
      ids,
      settings = run_settings,
      proxies = TRUE,
      proxy_trait_ids = stats::setNames(lapply(keys, function(k) gpmap_ids[[k]]$proxy), ids),
      exclude_trait_ids = Filter(length, stats::setNames(lapply(keys, function(k) gpmap_ids[[k]]$exclude), ids)),
      remove_duplicates = TRUE,
      duplicates = shared$duplicates,
      mappings = shared$mappings,
      verbose = TRUE
    )
    x$run_info <- list(comparison = cmp$title, keys = keys, guids = ids, mode = mode,
                       branch = branch, commit = commit, dirty = dirty, variant = variant)
    saveRDS(x, rds)
    log_msg("saved ", rds, " (", format(round(difftime(Sys.time(), started, units = "mins"), 1)), ")")
    write_outputs(x, name, ids, keys, results = results, reports = reports, coloc = coloc)
    x
  }, error = function(e) {
    log_msg("FAILED ", name, ": ", conditionMessage(e))
    return(NULL)
  })
}

# --- tables comparing runs (rerun vs previous, gate variants) ------------------
# `runs` is a named list (run label -> named list of trait_correspondence() results by
# comparison). Programs are renumbered by every fit, so each run's programs are matched to
# the base run's by their member SNPs (best Jaccard >= 0.5, same trait) and named by the base
# run's number ("P3"); a program with no match keeps its own number with a star ("P7*").

# Upload key (MDD, SCZ, ...) of each trait id of a result.
trait_keys <- function(x) {
  return(stats::setNames(x$run_info$keys, x$run_info$guids))
}

count_tier <- function(tier, t) {
  return(sum(as.character(tier) == t, na.rm = TRUE))
}

# One row per trait of one result: the fit and its programs.
summarise_traits <- function(x, run, comparison) {
  keys <- trait_keys(x)
  rows <- lapply(x$decompositions, function(d) {
    p <- d$programs
    tier <- as.character(p$confidence_tier)
    valid <- p$program[tier %in% c("high", "medium")]
    m <- d$memberships
    size <- as.integer(table(factor(m$program[m$program %in% valid], levels = valid)))
    eff <- p$effective_n_traits
    support <- if ("single_trait_support" %in% names(p)) {
      as.character(p$single_trait_support)
    } else {
      rep(NA_character_, nrow(p))
    }
    details <- d$fit$cluster_details
    return(data.frame(
      run = run, comparison = comparison, trait = unname(keys[d$trait$id]),
      n_loci = ncol(d$fit$x_star),
      n_background_traits = sum(rownames(d$fit$ebmf_input) != d$trait$id),
      n_factors = if (is.null(details$flash_fit)) 0L else details$flash_fit$n_factors,
      n_dropped_global = length(details$dropped_global_factors),
      n_high = count_tier(tier, "high"),
      n_medium = count_tier(tier, "medium"),
      n_single_trait = count_tier(tier, "single_trait"),
      n_single_trait_enriched = sum(tier == "single_trait" & support %in% "enriched"),
      n_low = count_tier(tier, "low"),
      # high or medium, but single_trait under the old min_effective_traits of 1.5
      n_valid_eff_below_1.5 = sum(tier %in% c("high", "medium") & is.finite(eff) & eff < 1.5),
      members_valid_median = if (length(size) > 0) stats::median(size) else NA_real_,
      members_valid_max = if (length(size) > 0) max(size) else NA_integer_,
      members_valid_total = sum(size),
      stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, rows))
}

# One row per result: its scored pairs, how many the loci could test, links and lookups.
summarise_comparison <- function(x, run, comparison) {
  pr <- x$pairs
  shared_loci <- pr$n_loci_shared
  lk <- x$lookup
  has_lookup <- !is.null(lk) && "p" %in% names(lk)
  return(data.frame(
    run = run, comparison = comparison,
    n_valid_programs = sum(x$traits$n_programs),
    n_pairs = nrow(pr),
    n_pairs_shared_ge1 = sum(shared_loci >= 1, na.rm = TRUE),
    n_pairs_shared_ge3 = sum(shared_loci >= 3, na.rm = TRUE),
    n_pairs_shared_ge5 = sum(shared_loci >= 5, na.rm = TRUE),
    max_shared = if (any(is.finite(shared_loci))) max(shared_loci, na.rm = TRUE) else 0,
    n_locus_testable = sum(pr$locus_status != "too_few_loci", na.rm = TRUE),
    n_loci_agree = count_tier(pr$locus_status, "agree"),
    n_loci_disagree = count_tier(pr$locus_status, "disagree"),
    n_links_high = count_tier(pr$tier, "high"),
    n_links_medium = count_tier(pr$tier, "medium"),
    n_low = count_tier(pr$tier, "low"),
    n_families = if (is.null(x$families)) 0L else nrow(x$families),
    n_lookup_tests = if (has_lookup) sum(is.finite(lk$p)) else NA_integer_,
    n_lookup_q05 = if (has_lookup) sum(lk$q < 0.05, na.rm = TRUE) else NA_integer_,
    stringsAsFactors = FALSE
  ))
}

# Each program of `d` matched to the program of `base` (the same trait) whose member SNPs
# overlap it most.
match_programs <- function(d, base, min_jaccard = 0.5) {
  members <- function(dd) {
    m <- dd$memberships
    return(split(as.character(m$snp_id), paste0(dd$trait$id, ":", m$program)))
  }
  mv <- members(d)
  mb <- members(base)
  rows <- lapply(names(mv), function(pid) {
    j <- vapply(mb, function(s) {
      return(length(intersect(mv[[pid]], s)) / length(union(mv[[pid]], s)))
    }, numeric(1))
    best <- if (length(j) > 0) which.max(j) else integer(0)
    ok <- length(best) == 1 && j[best] >= min_jaccard
    return(data.frame(
      program_id = pid,
      base_program = if (ok) sub("^.*:", "P", names(mb)[best]) else NA_character_,
      jaccard = if (length(best) == 1) unname(j[best]) else NA_real_,
      stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, rows))
}

# Every scored pair of every run, with its programs named on the base run's numbering.
summarise_pairs <- function(runs, base_run) {
  out <- list()
  for (run in names(runs)) {
    for (cmp in names(runs[[run]])) {
      x <- runs[[run]][[cmp]]
      base <- runs[[base_run]][[cmp]]
      if (is.null(x) || is.null(base) || nrow(x$pairs) == 0) next
      keys <- trait_keys(x)
      # The base trait with the same key (MDD, SCZ, ...): after a re-upload the same trait has
      # a new GUID.
      base_keys <- trait_keys(base)
      matches <- do.call(rbind, lapply(names(x$decompositions), function(id) {
        base_id <- names(base_keys)[base_keys == keys[[id]]]
        if (length(base_id) != 1 || is.null(base$decompositions[[base_id]])) return(NULL)
        return(match_programs(x$decompositions[[id]], base$decompositions[[base_id]]))
      }))
      label <- function(pid) {
        b <- if (is.null(matches)) rep(NA_character_, length(pid)) else matches$base_program[match(pid, matches$program_id)]
        return(ifelse(is.na(b), paste0(sub("^.*:", "P", pid), "*"), b))
      }
      pr <- x$pairs
      end_a <- paste(keys[pr$trait_id_a], label(pr$program_id_a))
      end_b <- paste(keys[pr$trait_id_b], label(pr$program_id_b))
      out[[length(out) + 1]] <- data.frame(
        run = run, comparison = cmp,
        link = ifelse(end_a < end_b, paste(end_a, "~", end_b), paste(end_b, "~", end_a)),
        own_programs = paste(sub("^.*:", "P", pr$program_id_a), "~", sub("^.*:", "P", pr$program_id_b)),
        tier = pr$tier, phi_traits = round(pr$phi_traits, 3), n_eff_traits = round(pr$n_eff_traits, 2),
        q_phi = signif(pr$q_phi, 3), n_loci_shared = pr$n_loci_shared, locus_status = pr$locus_status,
        top_traits = if ("top_traits" %in% names(pr)) pr$top_traits else NA_character_,
        stringsAsFactors = FALSE
      )
    }
  }
  return(do.call(rbind, out))
}

# One row per link (high or medium in any run): its tier and phi in every run. "absent" means
# the run has no scored pair between programs matching these two (one of them is not a
# high- or medium-confidence program there).
links_wide <- function(pairs, run_labels) {
  rank <- c(none = 1, low = 2, medium = 3, high = 4)
  linked <- unique(pairs[pairs$tier %in% c("high", "medium"), c("comparison", "link")])
  rows <- lapply(seq_len(nrow(linked)), function(i) {
    sub <- pairs[pairs$comparison == linked$comparison[i] & pairs$link == linked$link[i], , drop = FALSE]
    top <- sub[sub$tier %in% c("high", "medium"), , drop = FALSE]
    row <- data.frame(comparison = linked$comparison[i], link = linked$link[i],
                      top_traits = top$top_traits[1], stringsAsFactors = FALSE)
    for (run in run_labels) {
      s <- sub[sub$run == run, , drop = FALSE]
      best <- if (nrow(s) > 0) s[which.max(rank[s$tier]), , drop = FALSE] else NULL
      row[[paste0("tier_", run)]] <- if (is.null(best)) "absent" else best$tier
      row[[paste0("phi_", run)]] <- if (is.null(best)) NA_real_ else best$phi_traits
    }
    return(row)
  })
  if (length(rows) == 0) {
    return(data.frame(comparison = character(0), link = character(0), top_traits = character(0)))
  }
  return(do.call(rbind, rows))
}

# Write <prefix>_traits.csv, _comparisons.csv, _pairs.csv and _links.csv, and log the
# per-comparison summary.
compare_runs <- function(runs, base_run, prefix) {
  tryCatch({
    each <- function(fn) {
      return(do.call(rbind, unlist(lapply(names(runs), function(r) {
        return(lapply(names(runs[[r]]), function(cmp) return(fn(runs[[r]][[cmp]], r, cmp))))
      }), recursive = FALSE)))
    }
    traits <- each(summarise_traits)
    comps <- each(summarise_comparison)
    pairs <- summarise_pairs(runs, base_run)
    wide <- links_wide(pairs, names(runs))
    write_table(traits, paste0(prefix, "_traits.csv"))
    write_table(comps, paste0(prefix, "_comparisons.csv"))
    write_table(pairs, paste0(prefix, "_pairs.csv"))
    write_table(wide, paste0(prefix, "_links.csv"))
    log_msg("wrote ", basename(prefix), "_{traits,comparisons,pairs,links}.csv in ", dirname(prefix))
    cols <- c("run", "comparison", "n_valid_programs", "n_pairs_shared_ge3", "n_locus_testable",
              "n_links_high", "n_links_medium", "n_families")
    log_msg("by run and comparison:\n",
            paste(utils::capture.output(print(comps[, cols], row.names = FALSE)), collapse = "\n"))
  }, error = function(e) log_msg("comparison tables failed: ", conditionMessage(e)))
  return(invisible(NULL))
}

# --- the runs --------------------------------------------------------------------
rerun_dir <- file.path(results_dir, paste0("rerun_", commit))
rerun_reports <- file.path(reports_dir, paste0("rerun_", commit))

# Refit every comparison at the package's settings, then compare with the results in results/.
do_rerun <- function() {
  new <- list()
  old <- list()
  for (cmp in comparisons) {
    new[[cmp$name]] <- run_comparison(cmp, settings, rerun_dir, rerun_reports,
                                      variant = variant_label(settings))
    previous <- file.path(results_dir, paste0(cmp$name, ".rds"))
    if (file.exists(previous)) old[[cmp$name]] <- readRDS(previous)
  }
  if (length(old) > 0 && length(new) > 0) {
    compare_runs(list(previous = old, rerun = new), base_run = "rerun",
                 prefix = file.path(rerun_dir, "rerun_vs_previous"))
  }
  return(new)
}

# Every variant in gate_variants, then the tables comparing them. Outside the pilot, the
# package's own settings are the rerun.
do_gates <- function() {
  gates_dir <- file.path(results_dir, paste0(if (pilot) "gates_pilot_" else "gates_", commit))
  gates_reports <- file.path(reports_dir, basename(gates_dir))
  if (!any(lengths(gate_variants) == 0)) {
    stop("gate_variants must include list() (the package settings), which the others are compared with")
  }
  runs <- list()
  base_label <- variant_label(settings)
  for (v in gate_variants) {
    s <- gpmap_settings(settings, v)
    label <- variant_label(s)
    if (label %in% names(runs)) {
      log_msg("variant ", label, " is listed twice; running it once")
      next
    }
    log_msg("--- variant ", label, ": ",
            if (length(v) == 0) "the package settings" else paste(names(v), unlist(v), sep = " = ", collapse = ", "))
    if (length(v) == 0 && !pilot) {
      runs[[label]] <- do_rerun()
      next
    }
    res <- list()
    for (cmp in comparisons) {
      res[[cmp$name]] <- run_comparison(cmp, s, file.path(gates_dir, label),
                                        file.path(gates_reports, label),
                                        coloc = length(v) == 0, variant = label)
    }
    runs[[label]] <- res
  }
  compare_runs(runs, base_run = base_label, prefix = file.path(gates_dir, "gates"))
}

# Add the single_trait programs' matches (add_single_trait_pairs(): no refits, the rest of each
# result unchanged) to every comparison in a results folder, keeping the result as it was in
# <name>_pre_single_trait.rds. A comparison that already has them is skipped.
do_single_trait <- function(folder = NULL) {
  if (is.null(folder)) {
    dirs <- list.files(results_dir, pattern = "^rerun_", full.names = TRUE)
    dirs <- dirs[dir.exists(dirs)]
    if (length(dirs) == 0) stop("No results/rerun_<commit>/ folder: give a results folder")
    folder <- dirs[which.max(file.mtime(dirs))]
  }
  folder <- normalizePath(folder, mustWork = TRUE)
  subdir <- if (identical(folder, normalizePath(results_dir))) "" else substring(folder, nchar(normalizePath(results_dir)) + 2)
  reports <- if (nzchar(subdir)) file.path(reports_dir, subdir) else reports_dir
  dir.create(reports, showWarnings = FALSE, recursive = TRUE)
  files <- list.files(folder, pattern = "^[A-Z]_[A-Za-z0-9_]+\\.rds$", full.names = TRUE)
  files <- files[!grepl("_pre_[a-z_]+\\.rds$", files)]
  log_msg("single-trait matches for ", length(files), " comparisons in ", folder)
  for (rds in files) {
    name <- sub("\\.rds$", "", basename(rds))
    x <- readRDS(rds)
    if (!is.null(x$single_trait_pairs)) {
      log_msg("skip ", name, " (already has single-trait matches)")
      next
    }
    log_msg("=== single-trait matches: ", name)
    started <- Sys.time()
    tryCatch({
      y <- add_single_trait_pairs(x, lookup = TRUE, verbose = TRUE)
      stopifnot(identical(y$pairs, x$pairs))
      y$run_info$single_trait_commit <- commit
      backup <- file.path(folder, paste0(name, "_pre_single_trait.rds"))
      if (!file.exists(backup)) file.copy(rds, backup)
      saveRDS(y, rds)
      log_msg("saved ", rds, " (", format(round(difftime(Sys.time(), started, units = "mins"), 1)), ")")
      st <- y$single_trait_pairs
      write_table(st, file.path(folder, paste0(name, "_single_trait_pairs.csv")))
      caution <- st[st$caution_link, , drop = FALSE]
      log_msg(nrow(st), " pairs scored; caution links: ", nrow(caution), " (",
              paste(names(table(caution$evidence)), table(caution$evidence), collapse = ", "), ")")
      if (nrow(caution) > 0) {
        l <- links(y, single_trait = TRUE)
        l <- l[l$single_trait, c("label_a", "label_b", "evidence", "tier", "phi_traits", "n_loci_shared",
                                 "locus_status"), drop = FALSE]
        print(l, row.names = FALSE)
      }
      report <- create_report(y, file.path(reports, paste0(name, ".html")), include_traits = TRUE, open = FALSE)
      log_msg("report: ", report)
    }, error = function(e) {
      log_msg("FAILED single-trait matches for ", name, ": ", conditionMessage(e))
    })
  }
}

# --- re-upload (Dec 2026) ------------------------------------------------------------
# The old uploads' last fits at the package's settings, which the re-upload is compared with.
before_reupload_dir <- file.path(results_dir, "rerun_beb0059")

# Shared loci of every pair of uploads in a result: how many of each upload's loci the other
# upload's coloc record covers (in each direction: GPMap compares uploads both ways since
# genotype-phenotype-api #115), how many loci the coloc records match, and how many the
# locus bridge the correspondence used holds (coloc records plus variant / LD matches).
bridge_summary <- function(x, run, comparison) {
  keys <- trait_keys(x)
  ids <- names(keys)[vapply(names(keys), gpmapr:::is_guid, logical(1))]
  if (length(ids) < 2) return(NULL)
  cg <- lapply(stats::setNames(ids, ids), function(id) x$decompositions[[id]]$coloc_groups)
  n_own <- function(id) {
    g <- cg[[id]]
    return(length(unique(g$coloc_group_id[as.character(g$trait_id) %in% id])))
  }
  n_with <- function(id, other) {
    g <- cg[[id]]
    return(length(unique(g$coloc_group_id[as.character(g$trait_id) %in% other & g$source %in% "upload"])))
  }
  pairs <- utils::combn(ids, 2, simplify = FALSE)
  rows <- lapply(pairs, function(p) {
    a <- p[[1]]
    b <- p[[2]]
    record <- tryCatch(nrow(gpmapr:::.upload_pair_matches(cg[[a]], cg[[b]], a, b)), error = function(e) NA_integer_)
    bridge <- x$bridges[[gpmapr:::.locus_bridge_key(a, b)]]
    pr <- x$pairs[(x$pairs$trait_id_a == a & x$pairs$trait_id_b == b) |
                    (x$pairs$trait_id_a == b & x$pairs$trait_id_b == a), , drop = FALSE]
    return(data.frame(
      run = run, comparison = comparison, trait_a = keys[[a]], trait_b = keys[[b]],
      n_loci_a = n_own(a), n_loci_b = n_own(b),
      a_loci_recording_b = n_with(a, b), b_loci_recording_a = n_with(b, a),
      n_coloc_record_matches = record,
      n_bridge_rows = if (is.null(bridge)) 0L else nrow(bridge),
      max_loci_shared_program_pair = if (nrow(pr) > 0) max(pr$n_loci_shared, na.rm = TRUE) else NA,
      stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, rows))
}

do_reupload <- function() {
  uploads <- utils::read.csv(uploads_csv, stringsAsFactors = FALSE)
  deleted_csv <- file.path(project_dir, "gwases", "gpmap_uploads_deleted.csv")
  deleted <- if (file.exists(deleted_csv)) utils::read.csv(deleted_csv, stringsAsFactors = FALSE)$guid else character()
  needed <- unique(unlist(lapply(reupload_comparisons, `[[`, "keys")))
  missing <- setdiff(needed, uploads$key)
  if (length(missing) > 0) stop("Not in gpmap_uploads.csv yet: ", paste(missing, collapse = ", "))
  stale <- uploads$key[uploads$guid %in% deleted]
  if (length(stale) > 0) stop("gpmap_uploads.csv still lists deleted uploads: ", paste(stale, collapse = ", "))
  log_msg("re-uploaded GWASes:\n", paste(utils::capture.output(print(uploads[, c("key", "guid", "uploaded")],
                                                                    row.names = FALSE)), collapse = "\n"))

  out_dir <- file.path(results_dir, paste0("reupload_", commit))
  out_reports <- file.path(reports_dir, paste0("reupload_", commit))
  new <- list()
  old <- list()
  # A-C only: D's T2D upload (c6d2e20f) was not re-uploaded and has no other upload to pair with.
  for (cmp in reupload_comparisons) {
    res <- run_comparison(cmp, settings, out_dir, out_reports, variant = variant_label(settings))
    if (!is.null(res)) new[[cmp$name]] <- res
    previous <- file.path(before_reupload_dir, paste0(cmp$name, ".rds"))
    if (file.exists(previous)) old[[cmp$name]] <- readRDS(previous)
  }
  if (length(old) > 0 && length(new) > 0) {
    compare_runs(list(before_reupload = old, reupload = new), base_run = "reupload",
                 prefix = file.path(out_dir, "reupload_vs_before"))
  }
  tryCatch({
    runs <- list(before_reupload = old, reupload = new)
    bridges <- do.call(rbind, unlist(lapply(names(runs), function(r) {
      return(lapply(names(runs[[r]]), function(cmp) bridge_summary(runs[[r]][[cmp]], r, cmp)))
    }), recursive = FALSE))
    write_table(bridges, file.path(out_dir, "reupload_bridges.csv"))
    log_msg("shared loci per upload pair:\n",
            paste(utils::capture.output(print(bridges, row.names = FALSE)), collapse = "\n"))
  }, error = function(e) log_msg("bridge summary failed: ", conditionMessage(e)))
  return(invisible(new))
}

# --- update for the Dec 2026 meeting ------------------------------------------------
# Every locus `focal` (depression) shares with each other upload of a result, from the locus
# bridge the correspondence used (coloc records, then variant / LD matches): each trait's lead
# variant and p-value there, and the programs of each trait's fit holding the locus (with tier),
# to set against the loci Mostaured found by colocalisation (asthma 10, RA 3, MS 1).
shared_loci_table <- function(x, run, comparison, focal = "MDD") {
  keys <- trait_keys(x)
  focal_id <- names(keys)[keys == focal]
  if (length(focal_id) != 1) return(NULL)
  locus_info <- function(id, cg_ids) {
    d <- x$decompositions[[id]]
    own <- gpmapr:::.own_coloc_rows(d$coloc_groups, id)
    if ("min_p" %in% names(own)) own <- own[order(own$min_p), , drop = FALSE]
    own <- own[!duplicated(as.character(own$coloc_group_id)), , drop = FALSE]
    row <- own[match(as.character(cg_ids), as.character(own$coloc_group_id)), , drop = FALSE]
    pick <- function(cols) {
      col <- intersect(cols, names(row))
      return(if (length(col) == 0) rep(NA_character_, length(cg_ids)) else as.character(row[[col[[1]]]]))
    }
    snp <- pick(c("snp_id", "variant_id"))
    m <- d$memberships
    tier <- stats::setNames(as.character(d$programs$confidence_tier), as.character(d$programs$program))
    programs <- vapply(snp, function(s) {
      hit <- unique(as.character(m$program[as.character(m$snp_id) %in% s]))
      if (is.na(s) || length(hit) == 0) return(NA_character_)
      return(paste0("P", hit, " (", tier[hit], ")", collapse = "; "))
    }, character(1))
    return(data.frame(variant = pick("variant_id"), rsid = pick(c("rsid", "display_snp")),
                      min_p = suppressWarnings(as.numeric(pick("min_p"))), programs = unname(programs),
                      stringsAsFactors = FALSE))
  }
  rows <- lapply(setdiff(names(keys), focal_id), function(other) {
    bridge <- x$bridges[[gpmapr:::.locus_bridge_key(focal_id, other)]]
    if (is.null(bridge) || nrow(bridge) == 0) return(NULL)
    flip <- as.character(bridge$trait_a[[1]]) != focal_id
    cg_f <- if (flip) bridge$coloc_group_id_b else bridge$coloc_group_id_a
    cg_o <- if (flip) bridge$coloc_group_id_a else bridge$coloc_group_id_b
    f <- locus_info(focal_id, cg_f)
    o <- locus_info(other, cg_o)
    return(data.frame(
      run = run, comparison = comparison, focal = focal, partner = keys[[other]],
      focal_variant = f$variant, focal_rsid = f$rsid, focal_p = f$min_p, focal_programs = f$programs,
      partner_variant = o$variant, partner_rsid = o$rsid, partner_p = o$min_p, partner_programs = o$programs,
      ld_r = bridge$r, stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, rows))
}

# Refit B and C as updated (MS in B, depression in C) and compare them with the re-upload fits.
do_update <- function() {
  uploads <- utils::read.csv(uploads_csv, stringsAsFactors = FALSE)
  todo <- Filter(function(cmp) return(cmp$name %in% update_names), comparisons)
  needed <- unique(unlist(lapply(todo, `[[`, "keys")))
  missing <- setdiff(needed, uploads$key)
  if (length(missing) > 0) {
    stop("Not in gpmap_uploads.csv yet: ", paste(missing, collapse = ", "),
         ". Upload it first: bash gwases/run_reupload.sh (or analyses/run_update.sh)")
  }
  unresolved <- unlist(lapply(needed, function(k) {
    v <- c(gpmap_ids[[k]]$proxy, gpmap_ids[[k]]$exclude)
    return(v[!grepl("^[0-9]+$", v)])
  }))
  if (length(unresolved) > 0) stop("GPMap ids not resolved to trait ids: ", paste(unresolved, collapse = ", "))
  log_msg("uploads:\n", paste(utils::capture.output(print(uploads[, c("key", "guid", "uploaded")],
                                                        row.names = FALSE)), collapse = "\n"))
  before_dir <- file.path(results_dir, "reupload_beb0059")
  out_dir <- file.path(results_dir, paste0("update_", commit))
  out_reports <- file.path(reports_dir, paste0("update_", commit))
  new <- list()
  old <- list()
  for (cmp in todo) {
    res <- run_comparison(cmp, settings, out_dir, out_reports, variant = variant_label(settings))
    if (!is.null(res)) new[[cmp$name]] <- res
    previous <- file.path(before_dir, paste0(cmp$name, ".rds"))
    if (file.exists(previous)) old[[cmp$name]] <- readRDS(previous)
  }
  if (length(old) > 0 && length(new) > 0) {
    compare_runs(list(reupload = old, update = new), base_run = "update",
                 prefix = file.path(out_dir, "update_vs_reupload"))
  }
  tryCatch({
    bridges <- do.call(rbind, lapply(names(new), function(cmp) return(bridge_summary(new[[cmp]], "update", cmp))))
    write_table(bridges, file.path(out_dir, "update_bridges.csv"))
    log_msg("shared loci per upload pair:\n",
            paste(utils::capture.output(print(bridges, row.names = FALSE)), collapse = "\n"))
  }, error = function(e) log_msg("bridge summary failed: ", conditionMessage(e)))
  tryCatch({
    loci <- do.call(rbind, lapply(names(new), function(cmp) return(shared_loci_table(new[[cmp]], "update", cmp))))
    write_table(loci, file.path(out_dir, "update_mdd_shared_loci.csv"))
    if (!is.null(loci) && nrow(loci) > 0) {
      n <- as.data.frame(table(comparison = loci$comparison, partner = loci$partner))
      n <- n[n$Freq > 0, , drop = FALSE]
      names(n)[3] <- "n_loci_shared_with_MDD"
      log_msg("loci depression shares with each trait:\n",
              paste(utils::capture.output(print(n, row.names = FALSE)), collapse = "\n"))
    }
  }, error = function(e) log_msg("MDD shared-loci table failed: ", conditionMessage(e)))
  return(invisible(new))
}

if (mode == "reupload") {
  do_reupload()
}
if (mode == "update") {
  do_update()
}
if (mode == "rescore") {
  for (cmp in comparisons) rescore(cmp)
}
if (mode == "single_trait") {
  do_single_trait(folder_arg)
}
if (mode %in% c("full", "pilot")) {
  for (cmp in comparisons) {
    run_comparison(cmp, settings, results_dir, reports_dir,
                   name = if (mode == "pilot") paste0(cmp$name, "_pilot") else cmp$name)
  }
}
if (mode == "rerun") {
  do_rerun()
}
if (mode %in% c("gates", "gates_pilot")) {
  do_gates()
}

log_msg("all done")
utils::sessionInfo()
