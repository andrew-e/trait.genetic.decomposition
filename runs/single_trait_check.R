# Can single_trait programs be rescued without letting null programs through? (backlog item 9)
#
# Run through run_single_trait_check.sh (which wraps this in `caffeinate -i`):
#   bash run_single_trait_check.sh null     # null simulation with genome-wide trait counts (needs flashier)
#   bash run_single_trait_check.sh real     # the same test on the real single_trait programs (needs the API)
#   bash run_single_trait_check.sh all      # both
#   bash run_single_trait_check.sh summary  # (re)print the summaries from saved outputs
#
# The rescue rule under test: keep a single_trait program when its dominant trait
#   (a) is another anchor of the comparison (co-anchor), or
#   (b) colocalises with the anchor at more loci than its genome-wide number of loci predicts:
#       k = anchor loci where the trait is present, ncg = the trait's genome-wide loci,
#       expected = c x ncg with c = median(k / ncg) over the anchor's background traits (ncg >= 5),
#       Poisson upper-tail p, BH across the anchor's background traits, q < 0.05.
#
# Null: the null versions of vignettes/investigation-univariate-null-simulations.Rmd (K = 0), but each
# replicate simulates a whole "genome" of n_genome SNPs and takes a random n_snps of them as the anchor's loci,
# so every background trait has a genome-wide count drawn at its own density. The anchor's SNPs are spread over
# 22 chromosomes, >= 2 Mb apart, so parent / nesting is meaningful. The co-anchor rule has no null risk here
# (univariate nulls have no co-anchors). Every program whose dominant trait is enriched would be rescued if it
# were single_trait, so the null rate of (single_trait AND enriched) is the false-positive cost of the rule.
#
# Outputs go to analyses/results/single_trait_check/.

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[[1]] else "all"
stopifnot(mode %in% c("null", "real", "all", "summary"))

repo <- path.expand("~/Documents/Projects/gpmap/gpmapr")
analysis_repo <- Sys.getenv("TGD_REPO", path.expand("~/Documents/Projects/trait.genetic.decomposition"))  # this repository
branch <- Sys.getenv("GPMAPR_BRANCH", "feature/coloc-consistency")
project_dir <- path.expand("~/Library/CloudStorage/OneDrive-UniversityofBristol/054 - Trait Decomposition")
results_dir <- file.path(project_dir, "analyses", "results")
out_dir <- file.path(results_dir, "single_trait_check")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}

if (!identical(Sys.getenv("SINGLE_TRAIT_CHECK_NO_LOAD"), "1")) {
  current <- system2("git", c("-C", shQuote(repo), "rev-parse", "--abbrev-ref", "HEAD"), stdout = TRUE)
  if (!identical(current, branch)) {
    stop("gpmapr repo is on '", current, "', expected '", branch, "'")
  }
  commit <- system2("git", c("-C", shQuote(repo), "rev-parse", "--short", "HEAD"), stdout = TRUE)
  pkgload::load_all(repo, quiet = TRUE, export_all = FALSE)
  pkgload::load_all(analysis_repo, quiet = TRUE, export_all = FALSE)  # simulators and settings helpers, moved out of gpmapr
  log_msg("gpmapr from ", branch, " @ ", commit, " (mode: ", mode, ")")
}

# --- settings --------------------------------------------------------------------------------------------
null_settings <- list(
  n_genome = 1700L,          # about the number of EUR LD blocks
  n_snps = 300L,             # the anchor's loci, as in the earlier null run
  n_traits = 100L,           # as in the earlier (quick) null run
  n_sim = 10L,
  master_seed = 1L,
  cores = 5L
)
# The null run's baseline (params of investigation-univariate-null-simulations.Rmd), K = 0.
null_base <- list(
  K = 0L, noise_sd = 1, effect_size = 6, p_active_background = 0.1, background_sparsity_sd = 1.2,
  background_corr = 0, snp_pleiotropy_sd = 0, background_effect_scale = 0.5, target_pattern = "module"
)
null_versions <- list(
  baseline = list(),
  background_sparse = list(p_active_background = 0.02),
  background_dense = list(p_active_background = 0.3),
  sparsity_uniform = list(background_sparsity_sd = 0),
  sparsity_heavy = list(background_sparsity_sd = 1.8),
  weak_background_effects = list(background_effect_scale = 0.25),
  strong_background_effects = list(background_effect_scale = 1.5),
  low_noise = list(noise_sd = 0.25),
  high_noise = list(noise_sd = 4)
)
q_threshold <- 0.05
min_ncg <- 5

# --- the enrichment test (shared by the null and the real data) ------------------------------------------
# k, ncg: named vectors over the anchor's background traits. Returns one row per trait with ncg >= min_ncg.
overlap_enrichment <- function(k, ncg) {
  ids <- intersect(names(k), names(ncg)[is.finite(ncg) & ncg >= min_ncg])
  if (length(ids) == 0) {
    return(data.frame(trait_id = character(0), k = numeric(0), ncg = numeric(0), expected = numeric(0),
                      ratio = numeric(0), p = numeric(0), q = numeric(0)))
  }
  kk <- as.numeric(k[ids])
  nn <- as.numeric(ncg[ids])
  c_anchor <- stats::median(kk / nn)
  expected <- c_anchor * nn
  p <- stats::ppois(kk - 1, expected, lower.tail = FALSE)
  return(data.frame(trait_id = ids, k = kk, ncg = nn, expected = expected, ratio = kk / expected, p = p,
                    q = stats::p.adjust(p, "BH"), stringsAsFactors = FALSE))
}

# The dominant background trait of every program (largest |trait loading|, anchor excluded) and its share of
# the program's squared trait loadings.
dominant_traits <- function(fit, summary, target_id) {
  pf <- extract_program_loadings(fit, summary, valid_only = FALSE)$profiles
  pf <- pf[as.character(pf$feature_trait_id) != as.character(target_id), , drop = FALSE]
  if (nrow(pf) == 0) {
    return(data.frame(program = integer(0), dominant_trait = character(0), dominant_name = character(0),
                      dominant_share = numeric(0)))
  }
  out <- lapply(split(pf, pf$program), function(p) {
    i <- which.max(abs(p$loading))
    return(data.frame(
      program = p$program[i], dominant_trait = as.character(p$feature_trait_id[i]),
      dominant_name = as.character(p$feature_trait_name[i]),
      dominant_share = p$loading[i]^2 / sum(p$loading^2), stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, out))
}

# --- null ------------------------------------------------------------------------------------------------
# One genome-sized null simulation, cut down to the anchor's loci. Returns the anchor's trait object, each
# background trait's anchor count k and genome-wide count ncg, and the target id.
simulate_null_anchor <- function(spec, seed) {
  args <- utils::modifyList(null_base, spec)
  args$n_coloc_groups <- null_settings$n_genome
  args$n_traits <- null_settings$n_traits
  args$seed <- seed
  sim <- do.call(simulate_trait, args)
  cg <- sim$trait_object$coloc_groups
  target_id <- as.character(sim$trait_object$trait$id)
  set.seed(seed + 1L)
  anchor_snps <- sort(sample(unique(cg$coloc_group_id), null_settings$n_snps))
  background <- cg[as.character(cg$trait_id) != target_id, , drop = FALSE]
  ncg <- tapply(background$coloc_group_id, as.character(background$trait_id), function(x) length(unique(x)))
  sub <- cg[cg$coloc_group_id %in% anchor_snps, , drop = FALSE]
  # Spread the anchor's loci over 22 chromosomes, 2 Mb apart, so no two are within the 500 kb parent window.
  idx <- match(sub$coloc_group_id, anchor_snps) - 1L
  sub$chr <- as.integer(idx %% 22L + 1L)
  sub$bp <- as.integer((idx %/% 22L + 1L) * 2e6)
  obj <- sim$trait_object
  obj$coloc_groups <- sub
  return(list(trait_object = obj, target_id = target_id,
              ncg = stats::setNames(as.numeric(ncg), names(ncg))))
}

run_null_replicate <- function(version, spec, rep, seed, settings) {
  s <- simulate_null_anchor(spec, seed)
  pipeline <- run_ebmf_pipeline(s$trait_object, settings = settings, n_rep = 0, seed = seed, cores = 1,
                                verbose = FALSE)
  fit <- pipeline$fit
  smry <- pipeline$summary
  in_fit <- setdiff(rownames(fit$x_matrix), s$target_id)
  cg <- s$trait_object$coloc_groups
  cg <- cg[as.character(cg$trait_id) %in% in_fit, , drop = FALSE]
  k <- tapply(cg$coloc_group_id, as.character(cg$trait_id), function(x) length(unique(x)))
  enr <- overlap_enrichment(stats::setNames(as.numeric(k), names(k)), s$ncg)
  prog <- smry$programs
  dom <- dominant_traits(fit, smry, s$target_id)
  prog <- merge(prog, dom, by = "program", all.x = TRUE)
  prog <- merge(prog, enr, by.x = "dominant_trait", by.y = "trait_id", all.x = TRUE)
  prog$version <- version
  prog$rep <- rep
  prog$enriched <- is.finite(prog$q) & prog$q < q_threshold
  calib <- data.frame(version = version, rep = rep, n_traits = nrow(enr),
                      n_p05 = sum(enr$p < 0.05), n_q05 = sum(enr$q < q_threshold),
                      n_programs = nrow(prog), stringsAsFactors = FALSE)
  return(list(programs = prog, calibration = calib))
}

run_null <- function() {
  rds <- file.path(out_dir, "null_results.rds")
  done <- if (file.exists(rds)) readRDS(rds) else list()
  settings <- resolve_ebmf_settings(path = file.path(analysis_repo, "vignettes", "_ebmf_settings.yml"))
  set.seed(null_settings$master_seed)
  seeds <- sample.int(.Machine$integer.max %/% 2L, null_settings$n_sim)
  for (version in names(null_versions)) {
    if (!is.null(done[[version]])) {
      log_msg("skip null version ", version, " (done)")
      next
    }
    log_msg("=== null version ", version)
    started <- Sys.time()
    reps <- parallel::mclapply(seq_len(null_settings$n_sim), function(r) {
      tryCatch(run_null_replicate(version, null_versions[[version]], r, seeds[[r]], settings),
               error = function(e) list(error = conditionMessage(e)))
    }, mc.cores = null_settings$cores, mc.set.seed = FALSE)
    errors <- unlist(lapply(reps, function(x) x$error))
    if (length(errors) > 0) log_msg(length(errors), " replicate(s) failed: ", paste(unique(errors), collapse = "; "))
    ok <- Filter(function(x) is.null(x$error), reps)
    done[[version]] <- list(
      programs = dplyr::bind_rows(lapply(ok, `[[`, "programs")),
      calibration = dplyr::bind_rows(lapply(ok, `[[`, "calibration"))
    )
    saveRDS(done, rds)
    log_msg(version, " done (", format(round(difftime(Sys.time(), started, units = "mins"), 1)), ")")
  }
  return(invisible(done))
}

summarise_null <- function() {
  rds <- file.path(out_dir, "null_results.rds")
  if (!file.exists(rds)) {
    log_msg("no null results yet")
    return(invisible(NULL))
  }
  done <- readRDS(rds)
  programs <- dplyr::bind_rows(lapply(done, `[[`, "programs"))
  calib <- dplyr::bind_rows(lapply(done, `[[`, "calibration"))
  keep <- intersect(c("version", "rep", "program", "confidence_tier", "n_snps_filtered", "effective_n_traits",
                      "similarity_z", "parent_program", "dominant_trait", "dominant_share", "k", "ncg",
                      "expected", "ratio", "p", "q", "enriched"), names(programs))
  utils::write.csv(programs[, keep], file.path(out_dir, "null_programs.csv"), row.names = FALSE)
  utils::write.csv(calib, file.path(out_dir, "null_test_calibration.csv"), row.names = FALSE)
  n_rep <- nrow(unique(programs[, c("version", "rep")]))
  tab <- programs |>
    dplyr::group_by(version) |>
    dplyr::summarise(
      reps = dplyr::n_distinct(rep),
      programs = dplyr::n(),
      high_medium = sum(confidence_tier %in% c("high", "medium")),
      single_trait = sum(confidence_tier == "single_trait"),
      single_trait_enriched = sum(confidence_tier == "single_trait" & enriched),
      single_trait_q01 = sum(confidence_tier == "single_trait" & is.finite(q) & q < 0.01),
      nested_single_trait = sum(confidence_tier == "single_trait" & !is.na(parent_program)),
      .groups = "drop"
    )
  tab <- rbind(tab, data.frame(version = "ALL", reps = n_rep, programs = nrow(programs),
                               high_medium = sum(tab$high_medium), single_trait = sum(tab$single_trait),
                               single_trait_enriched = sum(tab$single_trait_enriched),
                               single_trait_q01 = sum(tab$single_trait_q01),
                               nested_single_trait = sum(tab$nested_single_trait)))
  utils::write.csv(tab, file.path(out_dir, "null_summary.csv"), row.names = FALSE)
  log_msg("null: programs per version (single_trait_enriched = null programs the rule would rescue)")
  print(as.data.frame(tab), row.names = FALSE)
  log_msg("test calibration over all background traits: share with p < 0.05 = ",
          round(sum(calib$n_p05) / sum(calib$n_traits), 4), "; replicates with any q < 0.05: ",
          sum(calib$n_q05 > 0), " of ", nrow(calib))
  return(invisible(tab))
}

# --- real ------------------------------------------------------------------------------------------------
run_real <- function() {
  files <- c(file.path(results_dir, c("A_psychiatric.rds", "B_depression_immune.rds", "C_immune_atopic.rds")),
             list.files(file.path(results_dir, "calibration"), pattern = "^replication_.*\\.rds$",
                        full.names = TRUE))
  files <- files[file.exists(files)]
  gw <- gpmapr:::traits_api()$traits
  ncg_all <- stats::setNames(as.numeric(gw$num_coloc_groups), as.character(gw$id))
  rows <- list()
  seen <- character(0)
  for (f in files) {
    x <- readRDS(f)
    anchors <- as.character(x$traits$trait_id)
    for (d in x$decompositions) {
      id <- as.character(d$trait$id)
      if (id %in% seen) next
      seen <- c(seen, id)
      fit <- d$fit
      in_fit <- setdiff(rownames(fit$x_matrix), id)
      cg <- d$coloc_groups
      cg <- cg[cg$coloc_group_id %in% fit$snp_info$coloc_group_id &
                 as.character(cg$trait_id) %in% in_fit, , drop = FALSE]
      block <- if ("ld_block" %in% names(cg)) cg$ld_block else cg$coloc_group_id
      k <- tapply(block, as.character(cg$trait_id), function(b) length(unique(b)))
      enr <- overlap_enrichment(stats::setNames(as.numeric(k), names(k)), ncg_all)
      prog <- d$summary$programs
      prog <- merge(prog, dominant_traits(fit, d$summary, id), by = "program", all.x = TRUE)
      prog <- merge(prog, enr, by.x = "dominant_trait", by.y = "trait_id", all.x = TRUE)
      prog$anchor <- id
      prog$anchor_name <- d$trait$name
      prog$source <- basename(f)
      prog$coanchor <- prog$dominant_trait %in% setdiff(anchors, id) | gpmapr:::is_guid(prog$dominant_trait)
      prog$enriched <- is.finite(prog$q) & prog$q < q_threshold
      prog$rescued <- prog$confidence_tier == "single_trait" & (prog$coanchor | prog$enriched)
      rows[[length(rows) + 1]] <- prog
    }
  }
  real <- dplyr::bind_rows(rows)
  keep <- c("source", "anchor_name", "program", "confidence_tier", "n_snps_filtered", "effective_n_traits",
            "dominant_name", "dominant_share", "coanchor", "k", "ncg", "ratio", "q", "enriched", "rescued")
  real <- real[order(real$confidence_tier != "single_trait", real$anchor_name, real$program), keep]
  utils::write.csv(real, file.path(out_dir, "real_programs.csv"), row.names = FALSE)
  st <- real[real$confidence_tier == "single_trait", ]
  log_msg("real single_trait programs: ", nrow(st), ", rescued ", sum(st$rescued),
          " (co-anchor ", sum(st$coanchor), ", enriched ", sum(st$enriched & !st$coanchor), ")")
  print(st, row.names = FALSE)
  return(invisible(real))
}

if (mode %in% c("null", "all")) {
  run_null()
}
if (mode %in% c("null", "all", "summary")) {
  summarise_null()
}
if (mode %in% c("real", "all")) {
  run_real()
}
if (mode == "summary" && file.exists(file.path(out_dir, "real_programs.csv"))) {
  real <- utils::read.csv(file.path(out_dir, "real_programs.csv"), stringsAsFactors = FALSE)
  log_msg("real single_trait programs (from real_programs.csv):")
  print(real[real$confidence_tier == "single_trait", ], row.names = FALSE)
}
log_msg("all done")
