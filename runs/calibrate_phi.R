# Calibrating phi_high on genetic loadings (backlog item 2).
#
# Run through run_calibration.sh (which wraps this in `caffeinate -i`):
#   bash run_calibration.sh replication  # each upload vs the GPMap's own version of its trait
#   bash run_calibration.sh simulation   # multitrait simulation sweep in the uploads' regime (quick run)
#   bash run_calibration.sh all          # both, replication first
#   bash run_calibration.sh summary      # (re)write the summary tables from saved results
#
# Replication: an upload and the GPMap's own GWAS of the same trait should decompose into matching programs.
# A program pair is "true" when the two programs share most of their high-confidence loci (the locus axis,
# independent of phi); every other pair is "false". Sweeping phi_high over the phi-only link rule
# (|phi| >= phi_high, which is the rule the uploads live under, as their loci are always too few) gives the
# recall of true pairs and the false links at each cutoff. False pairs include related programs that split
# their loci differently, so the false-link counts are an upper bound.
#
# Simulation: vignettes/multitrait-simulations.Rmd at the uploads' scale (6-locus programs, 120 loci per
# trait, structural missingness, correlated backgrounds), as a quick run (2 replicates per setting, lighter
# permutations). It sweeps phi_high from 0.50 to 0.95 against planted truth, with null runs for false links.
#
# Outputs go to analyses/results/calibration/. A step whose output exists is skipped, so a stopped run can be
# restarted.

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[[1]] else "all"
stopifnot(mode %in% c("replication", "simulation", "all", "summary"))

repo <- path.expand("~/Documents/Projects/gpmap/gpmapr")
analysis_repo <- Sys.getenv("TGD_REPO", path.expand("~/Documents/Projects/trait.genetic.decomposition"))  # this repository
branch <- Sys.getenv("GPMAPR_BRANCH", "feature/coloc-consistency")
project_dir <- path.expand("~/Library/CloudStorage/OneDrive-UniversityofBristol/054 - Trait Decomposition")
analysis_dir <- file.path(project_dir, "analyses")
results_dir <- file.path(analysis_dir, "results")
calib_dir <- file.path(results_dir, "calibration")
uploads_csv <- file.path(project_dir, "gwases", "gpmap_uploads.csv")
dir.create(calib_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}

current <- system2("git", c("-C", shQuote(repo), "rev-parse", "--abbrev-ref", "HEAD"), stdout = TRUE)
if (!identical(current, branch)) {
  stop("gpmapr repo is on '", current, "', expected '", branch, "'")
}
commit <- system2("git", c("-C", shQuote(repo), "rev-parse", "--short", "HEAD"), stdout = TRUE)
for (pkg in c("pkgload", "rmarkdown", "knitr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Please install.packages(\"", pkg, "\") first")
}
pkgload::load_all(repo, quiet = TRUE, export_all = FALSE)
log_msg("gpmapr from ", branch, " @ ", commit, " (mode: ", mode, ")")

if (!rmarkdown::pandoc_available()) {
  bundles <- c(
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64",
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/x86_64",
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools",
    "/Applications/RStudio.app/Contents/Resources/app/bin/pandoc",
    "/Applications/quarto/bin/tools/aarch64",
    "/Applications/quarto/bin/tools",
    "/opt/homebrew/bin",
    "/usr/local/bin"
  )
  found <- bundles[file.exists(file.path(bundles, "pandoc"))]
  if (length(found) > 0) Sys.setenv(RSTUDIO_PANDOC = found[[1]])
}

phi_grid <- seq(0.50, 0.95, by = 0.05)

# --- replication pairs ---------------------------------------------------------------------------------
# proxy: the GPMap trait each upload measures (its replication partner); exclude: further GPMap traits of the
# same disease that are in neither of its groups (as in run_comparisons.R).
replication <- list(
  MDD       = list(proxy = "67",   exclude = character()),
  SCZ       = list(proxy = "1459", exclude = character()),
  BIP       = list(proxy = "16",   exclude = c("4262")),
  ASTHMA    = list(proxy = "2495", exclude = c("135", "136")),
  RA        = list(proxy = "1450", exclude = character()),
  AD        = list(proxy = "2001", exclude = c("1979", "3766")),
  PSORIASIS = list(proxy = "2628", exclude = c("1447", "2847")),
  # The Suzuki T2D upload (T2DGGI EUR) and the GPMap's T2D; excludes as in univariate-analysis-suzuki-t2d.Rmd.
  T2D       = list(proxy = "114",  exclude = c("3333", "4300", "4403"),
                   guid = "c6d2e20f-6ece-d093-78ee-37534547c466")
)

# The uploads' decompositions from the comparisons (results/*.rds), keyed by GUID, with their settings.
saved_decompositions <- function() {
  out <- list(decomps = list(), settings = NULL)
  for (f in file.path(results_dir, c("A_psychiatric.rds", "B_depression_immune.rds", "C_immune_atopic.rds"))) {
    if (!file.exists(f)) next
    x <- readRDS(f)
    if (is.null(out$settings)) out$settings <- x$settings
    for (d in x$decompositions) out$decomps[[as.character(d$trait$id)]] <- d
  }
  return(out)
}

run_replication <- function() {
  saved <- saved_decompositions()
  if (is.null(saved$settings)) stop("No saved comparisons in ", results_dir, ": run run.sh first")
  settings <- saved$settings
  uploads <- utils::read.csv(uploads_csv, stringsAsFactors = FALSE)
  guids <- stats::setNames(uploads$guid, uploads$key)
  duplicates <- trait_duplicates()
  for (key in names(replication)) {
    r <- replication[[key]]
    rds <- file.path(calib_dir, paste0("replication_", key, ".rds"))
    if (file.exists(rds)) {
      log_msg("skip ", key, " (", basename(rds), " exists)")
      next
    }
    guid <- if (!is.null(r$guid)) r$guid else unname(guids[key])
    log_msg("=== replication ", key, ": upload ", guid, " vs GPMap trait ", r$proxy)
    started <- Sys.time()
    tryCatch({
      upload <- saved$decomps[[guid]]
      if (is.null(upload)) {
        log_msg("decomposing upload ", key)
        upload <- decompose_trait(guid, settings = settings, proxies = TRUE, proxy_trait_id = r$proxy,
                                  exclude_trait_ids = r$exclude, remove_duplicates = TRUE,
                                  duplicates = duplicates, annotate = FALSE, verbose = TRUE)
      }
      log_msg("decomposing GPMap trait ", r$proxy)
      gpmap <- decompose_trait(r$proxy, settings = settings, proxies = TRUE, exclude_trait_ids = r$exclude,
                               remove_duplicates = TRUE, duplicates = duplicates, annotate = FALSE,
                               verbose = TRUE)
      x <- trait_correspondence(list(upload, gpmap), settings = settings, lookup = FALSE, annotate = FALSE,
                                verbose = TRUE)
      x$run_info <- list(key = key, guid = guid, gpmap_trait = r$proxy, commit = commit)
      saveRDS(x, rds)
      log_msg("saved ", basename(rds), " (", format(round(difftime(Sys.time(), started, units = "mins"), 1)), ")")
      print(x)
    }, error = function(e) log_msg("FAILED replication ", key, ": ", conditionMessage(e)))
  }
}

# Every scored pair of every replication result, with its truth from the loci.
replication_pairs <- function() {
  files <- list.files(calib_dir, pattern = "^replication_.*\\.rds$", full.names = TRUE)
  rows <- lapply(files, function(f) {
    x <- readRDS(f)
    p <- x$pairs
    if (nrow(p) == 0) return(NULL)
    # High-confidence loci per program, keyed by program_id.
    size <- unlist(unname(lapply(x$decompositions, function(d) {
      ld <- d$extraction$loadings
      ld <- ld[ld$high_confidence %in% TRUE, , drop = FALSE]
      tab <- tapply(ld$snp_id, as.character(ld$program_id), function(s) length(unique(s)))
      return(stats::setNames(as.integer(tab), names(tab)))
    })))
    size_a <- unname(size[as.character(p$program_id_a)])
    size_b <- unname(size[as.character(p$program_id_b)])
    overlap <- p$n_loci_shared / pmin(size_a, size_b)
    return(data.frame(
      key = x$run_info$key, program_a = p$program_id_a, program_b = p$program_id_b,
      size_a = size_a, size_b = size_b, n_loci_shared = p$n_loci_shared, overlap = round(overlap, 3),
      true_pair = is.finite(overlap) & p$n_loci_shared >= 2 & overlap >= 0.5,
      phi = round(p$phi_traits, 4), n_eff_traits = round(p$n_eff_traits, 2), q_phi = if ("q_phi" %in% names(p)) signif(p$q_phi, 3) else NA_real_,
      tier = p$tier, locus_status = p$locus_status, top_traits = p$top_traits,
      stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, rows))
}

# Recall of true pairs and false links at each phi_high, under the phi-only rule.
replication_sweep <- function(pairs) {
  by_key <- split(pairs, pairs$key)
  rows <- list()
  for (t in phi_grid) {
    for (key in c(names(by_key), "all")) {
      p <- if (key == "all") pairs else by_key[[key]]
      linked <- is.finite(p$phi) & abs(p$phi) >= t
      rows[[length(rows) + 1]] <- data.frame(
        phi_high = t, key = key, n_true = sum(p$true_pair), n_false = sum(!p$true_pair),
        recall = round(mean(linked[p$true_pair]), 3),
        true_links = sum(linked & p$true_pair), false_links = sum(linked & !p$true_pair),
        precision = round(if (any(linked)) mean(p$true_pair[linked]) else NA_real_, 3),
        true_links_wrong_sign = sum(linked & p$true_pair & p$phi < 0)
      )
    }
  }
  return(do.call(rbind, rows))
}

summarise_replication <- function() {
  pairs <- replication_pairs()
  if (is.null(pairs) || nrow(pairs) == 0) {
    log_msg("no replication results to summarise")
    return(invisible(NULL))
  }
  utils::write.csv(pairs, file.path(calib_dir, "replication_pairs.csv"), row.names = FALSE)
  sweep <- replication_sweep(pairs)
  utils::write.csv(sweep, file.path(calib_dir, "replication_sweep.csv"), row.names = FALSE)
  log_msg("replication: ", nrow(pairs), " scored pairs, ", sum(pairs$true_pair), " true")
  print(sweep[sweep$key == "all", ], row.names = FALSE)
  return(invisible(sweep))
}

# --- simulation sweep ----------------------------------------------------------------------------------
sim_params <- list(
  # The uploads' scale: programs of a handful of SNPs among ~60-150 loci per trait.
  module_size = 6L,
  n_loci_per_trait = 120L,
  n_shared_loci = 30L,
  # Coverage-driven gaps inside programs, and correlated background studies.
  p_structural_zero = 0.3,
  background_corr = 0.3,
  # Quick run: the vignette caps n_sim at 2 and lowers the permutation counts.
  n_sim = 2L,
  quick = TRUE,
  cores = 5L
)

run_simulation <- function() {
  # The vignette loads gpmapr from GPMAPR_PATH and the analysis package with devtools::load_all().
  if (!requireNamespace("devtools", quietly = TRUE)) {
    stop("Please install.packages(\"devtools\") first: the simulation vignette loads gpmapr from the repo with it")
  }
  rds <- file.path(calib_dir, "simulation_results.rds")
  if (file.exists(rds)) {
    log_msg("skip simulation (", basename(rds), " exists)")
    return(invisible(NULL))
  }
  log_msg("=== simulation sweep: ", paste(names(sim_params), unlist(sim_params), sep = " = ", collapse = ", "))
  started <- Sys.time()
  tryCatch({
    env <- new.env()
    Sys.setenv(GPMAPR_PATH = repo)  # the vignette loads this gpmapr checkout, then the analysis package
    rmarkdown::render(
      file.path(analysis_repo, "vignettes", "multitrait-simulations.Rmd"),
      params = sim_params,
      output_file = "phi_calibration_simulations.html",
      output_dir = calib_dir,
      envir = env,
      quiet = TRUE
    )
    keep <- intersect(c("pairs", "shared_programs", "discovery", "sweep", "current", "run_minutes", "versions"),
                      ls(env))
    saveRDS(c(mget(keep, envir = env), list(params = sim_params, commit = commit)), rds)
    if (exists("sweep", envir = env)) {
      utils::write.csv(env$sweep, file.path(calib_dir, "simulation_sweep.csv"), row.names = FALSE)
    }
    log_msg("simulation done (", format(round(difftime(Sys.time(), started, units = "hours"), 1)), "): ",
            file.path(calib_dir, "phi_calibration_simulations.html"))
  }, error = function(e) log_msg("FAILED simulation: ", conditionMessage(e)))
}

if (mode %in% c("replication", "all")) {
  run_replication()
}
if (mode %in% c("replication", "all", "summary")) {
  summarise_replication()
}
if (mode %in% c("simulation", "all")) {
  run_simulation()
}
log_msg("all done")
