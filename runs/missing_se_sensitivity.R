# Sensitivity of the decomposition to ebmf_missing_se (Supplementary Note 6).
#
# EBMF fits every unobserved cell of the pleiotropy matrix (no colocalizing association) as an observed 0
# with standard error ebmf_missing_se; observed cells have standard error 1. The canonical value is 1. This
# refits two targets at a grid of values, with every other setting canonical (_ebmf_settings.yml), and
# records what changes:
#
#   t2d    the Suzuki T2D upload (T2DGGI EUR), proxies as in univariate-analysis-suzuki-t2d.Rmd. Its
#          programs are also scored against Suzuki et al.'s eight clusters (index SNVs and trait profiles).
#   bmi_b  BMI (trait 1992) with the 40 body-size traits removed (run B of univariate-analysis-bmi.Rmd).
#   bmi_a  BMI with all traits (run A), which has the strong shared body-size axis.
#
# Run through run_missing_se.sh (which wraps this in `caffeinate -i`):
#   bash run_missing_se.sh all      # t2d, then bmi_b, then bmi_a, then the summary tables
#   bash run_missing_se.sh t2d      # one target, then the summary tables
#   bash run_missing_se.sh bmi      # bmi_b and bmi_a, then the summary tables
#   bash run_missing_se.sh summary  # (re)write the summary tables from the saved fits only
#   MISSING_SE_GRID="1,2.5" bash run_missing_se.sh t2d   # a shorter grid
#
# The fits use decompose_trait() with n_rep 2 (as in the comparisons) and annotate = FALSE. Each fit is
# saved in slim form (programs, memberships, the EBMF loadings and lfsr) to
# results/missing_se/fits/<run>_se<value>.rds, so a stopped run restarts where it left off; the matrix,
# which does not depend on missing_se, is saved once per run. The summary step writes, to results/missing_se/:
#
#   data_spread.csv        per run: matrix size, share observed, spread of the observed z-scores
#   fit_summary.csv        per run x missing_se: factors, programs by tier, program sizes, how much of the
#                          fit sits on unobserved cells, agreement with the missing_se = 1 fit (and, for
#                          T2D, the Suzuki benchmark)
#   programs.csv           per program: tier, size, traits, observed support, best match at missing_se = 1
#   reference_matches.csv  each high/medium program's best SNP-set match in the other fit (both directions)
#   suzuki_cells.csv       T2D: each high/medium program x Suzuki cluster, index-SNV enrichment and profile
#                          cosine
#   suzuki_by_cluster.csv  T2D: per fit and cluster, the best-enriched and the most similar program
#   suzuki_snv_match.csv   T2D: each Suzuki index SNV and the matrix SNP it was matched to (LD, once)

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[[1]] else "all"
stopifnot(mode %in% c("all", "t2d", "bmi", "bmi_a", "bmi_b", "summary"))

repo <- Sys.getenv("GPMAPR_REPO", path.expand("~/Documents/Projects/gpmap/gpmapr"))
analysis_repo <- Sys.getenv("TGD_REPO", path.expand("~/Documents/Projects/trait.genetic.decomposition"))  # this repository
branch <- Sys.getenv("GPMAPR_BRANCH", "feature/coloc-consistency")
analysis_dir <- Sys.getenv(
  "ANALYSIS_DIR",
  path.expand("~/Library/CloudStorage/OneDrive-UniversityofBristol/054 - Trait Decomposition/analyses")
)
out_dir <- file.path(analysis_dir, "results", "missing_se")
fit_dir <- file.path(out_dir, "fits")
suzuki_dir <- file.path(analysis_repo, "inst", "extdata", "suzuki2024")
dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)

grid_env <- Sys.getenv("MISSING_SE_GRID", "1,2.5,0.5,1.5,2,3,5,10")
se_grid <- as.numeric(strsplit(grid_env, ",")[[1]])
stopifnot(all(is.finite(se_grid)), all(se_grid > 0))
if (!1 %in% se_grid) se_grid <- c(1, se_grid)   # the reference fit

n_rep <- 2L
lfsr_threshold <- 0.02    # as ebmf_lfsr_threshold in _ebmf_settings.yml; for the trait-loading counts
match_jaccard <- 0.5      # a program "matches" one in another fit when their SNP sets have Jaccard >= this
n_perm_snv <- 2000L       # permutations for the Suzuki index-SNV enrichment, as in the vignette

log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}

# The 40 body-size traits removed in run B (univariate-analysis-bmi.Rmd).
body_size_trait_ids <- c(
  "4241", "4400", "4286", "3584", "3699", "3090", "3775", "3759", "4503",
  "3342", "2581", "2623", "3613", "3814", "2006", "2624", "1481", "3395",
  "3499", "3424", "3084", "3242", "3744", "4472", "3709", "3265", "3143",
  "3448", "3743", "3219", "4303", "3693", "3516", "4532", "4353", "4053",
  "3992", "4423", "3827", "2465"
)
runs <- list(
  t2d = list(
    label = "T2D (T2DGGI EUR upload)", trait = "c6d2e20f-6ece-d093-78ee-37534547c466",
    proxy_trait_id = "114", exclude = c("3333", "4300", "4403")
  ),
  bmi_b = list(
    label = "BMI, body-size traits removed", trait = 1992L,
    proxy_trait_id = NULL, exclude = body_size_trait_ids
  ),
  bmi_a = list(
    label = "BMI, all traits", trait = 1992L,
    proxy_trait_id = NULL, exclude = NULL
  )
)

se_tag <- function(se) {
  return(gsub("\\.", "p", format(se, nsmall = 1, trim = TRUE)))
}
fit_path <- function(run, se) {
  return(file.path(fit_dir, paste0(run, "_se", se_tag(se), ".rds")))
}
matrix_path <- function(run) {
  return(file.path(fit_dir, paste0(run, "_matrix.rds")))
}
snv_csv <- file.path(out_dir, "suzuki_snv_match.csv")

# --- fitting (needs gpmapr and the GPMap API) ------------------------------------------------------------

load_gpmapr <- function() {
  current <- system2("git", c("-C", shQuote(repo), "rev-parse", "--abbrev-ref", "HEAD"), stdout = TRUE)
  if (!identical(current, branch)) {
    stop("gpmapr repo is on '", current, "', expected '", branch, "'")
  }
  commit <- system2("git", c("-C", shQuote(repo), "rev-parse", "--short", "HEAD"), stdout = TRUE)
  dirty <- length(system2("git", c("-C", shQuote(repo), "status", "--porcelain", "--untracked-files=no"),
                          stdout = TRUE)) > 0
  if (!requireNamespace("pkgload", quietly = TRUE)) stop("Please install.packages(\"pkgload\") first")
  pkgload::load_all(repo, quiet = TRUE, export_all = FALSE)
  pkgload::load_all(analysis_repo, quiet = TRUE, export_all = FALSE)  # simulators and settings helpers, moved out of gpmapr
  commit <- paste0(commit, if (dirty) "+uncommitted" else "")
  log_msg("gpmapr from ", branch, " @ ", commit)
  return(commit)
}

# What the summary needs from a decomposition. The flash object itself is large (it carries copies of the
# matrix), so only its loadings, lfsr and PVE are kept.
slim_decomposition <- function(d, run, se, seconds, commit) {
  ff <- d$fit$cluster_details$flash_fit
  details <- d$fit$cluster_details
  return(list(
    run = run,
    missing_se = se,
    trait = d$trait,
    seconds = seconds,
    commit = commit,
    programs = d$programs,
    memberships = d$memberships,
    dropped_programs = d$summary$dropped_programs,
    background = d$summary$background,
    excluded = d$excluded,
    flash = if (is.null(ff)) NULL else unclass(ff)[c("n_factors", "pve", "L_pm", "F_pm", "L_lfsr", "F_lfsr")],
    details = list(
      n_programs = details$n_programs,
      n_multi_program = details$n_multi_program,
      dropped_global_factors = details$dropped_global_factors,
      greedy_Kmax = details$greedy_Kmax,
      greedy_Kmax_reached = details$greedy_Kmax_reached,
      error = details$error
    ),
    settings = d$settings
  ))
}

save_matrix <- function(d, run) {
  path <- matrix_path(run)
  if (file.exists(path)) {
    old <- readRDS(path)
    if (!identical(dim(old$ebmf_input), dim(d$fit$ebmf_input))) {
      stop("The ", run, " matrix changed between fits (", paste(dim(old$ebmf_input), collapse = " x "),
           " vs ", paste(dim(d$fit$ebmf_input), collapse = " x "), ")")
    }
    return(invisible(path))
  }
  saveRDS(list(
    run = run,
    ebmf_input = d$fit$ebmf_input,
    x_matrix = d$fit$x_matrix[rownames(d$fit$ebmf_input), colnames(d$fit$ebmf_input), drop = FALSE],
    trait_info = d$fit$trait_info,
    snp_info = d$fit$snp_info,
    background = d$summary$background
  ), path)
  return(invisible(path))
}

fit_run <- function(run, targets, duplicates, base_settings, commit) {
  r <- runs[[run]]
  key <- as.character(r$trait)
  for (se in se_grid) {
    path <- fit_path(run, se)
    if (file.exists(path)) {
      log_msg("skip ", run, " missing_se = ", se, " (", basename(path), " exists)")
      next
    }
    if (is.null(targets[[key]])) {
      log_msg("fetching trait ", key, " with its associations")
      targets[[key]] <- trait(r$trait, include_associations = TRUE)
    }
    log_msg("=== ", run, " (", r$label, "), missing_se = ", se)
    set.seed(20240214)
    started <- Sys.time()
    d <- tryCatch(
      decompose_trait(
        targets[[key]],
        settings = gpmap_settings(base_settings, ebmf_missing_se = se),
        proxies = TRUE,
        proxy_trait_id = r$proxy_trait_id,
        exclude_trait_ids = r$exclude,
        remove_duplicates = TRUE,
        duplicates = duplicates,
        annotate = FALSE,
        verbose = FALSE
      ),
      error = function(e) {
        log_msg("FAILED ", run, " missing_se = ", se, ": ", conditionMessage(e))
        return(NULL)
      }
    )
    if (is.null(d)) next
    seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    save_matrix(d, run)
    s <- slim_decomposition(d, run, se, seconds, commit)
    saveRDS(s, path)
    tiers <- table(factor(as.character(s$programs$confidence_tier),
                          levels = c("high", "medium", "single_trait", "low")))
    log_msg(
      run, " missing_se = ", se, ": ", if (is.null(s$flash)) 0 else s$flash$n_factors, " factors (",
      length(s$details$dropped_global_factors), " global dropped",
      if (isTRUE(s$details$greedy_Kmax_reached)) ", Kmax reached" else "", "); ",
      nrow(s$programs), " programs: ", paste0(tiers, " ", names(tiers), collapse = ", "),
      " (", round(seconds / 60, 1), " mins)"
    )
    rm(d)
    gc()
  }
  return(targets)
}

# Each Suzuki index SNV matched to the matrix SNP in strongest LD with it, as in the vignette (4c). The
# matrix does not depend on missing_se, so this runs once.
match_suzuki_snvs <- function() {
  if (file.exists(snv_csv) || !file.exists(matrix_path("t2d"))) return(invisible(NULL))
  log_msg("matching Suzuki index SNVs to the T2D matrix SNPs")
  m <- readRDS(matrix_path("t2d"))
  snvs <- utils::read.csv(file.path(suzuki_dir, "index_snv_clusters.csv"), stringsAsFactors = FALSE)
  rsids <- unique(stats::na.omit(as.character(snvs$rsid_current)))
  chunks <- split(rsids, ceiling(seq_along(rsids) / 50))
  resolved <- do.call(rbind, lapply(chunks, function(ids) {
    res <- tryCatch(variants(variants = ids, expand = FALSE), error = function(e) return(NULL))
    if (is.null(res) || !is.data.frame(res$variants) || nrow(res$variants) == 0) return(NULL)
    return(data.frame(rsid = as.character(res$variants$rsid), gpmap_variant_id = as.character(res$variants$id),
                      stringsAsFactors = FALSE))
  }))
  resolved <- resolved[!duplicated(resolved$rsid), , drop = FALSE]
  matrix_snps <- colnames(m$x_matrix)
  ld <- gpmapr:::.ld_best_match(resolved$gpmap_variant_id, matrix_snps, min_r = 0.5)
  out <- snvs[, c("cluster", "locus", "rsid", "rsid_current", "chr", "pos_b38")]
  out$gpmap_variant_id <- resolved$gpmap_variant_id[match(out$rsid_current, resolved$rsid)]
  hit <- match(out$gpmap_variant_id, ld$query_variant_id)
  out$snp_id <- as.character(ld$target_variant_id[hit])
  out$ld_r <- ld$r[hit]
  utils::write.csv(out, snv_csv, row.names = FALSE)
  log_msg("Suzuki SNVs: ", sum(!is.na(out$snp_id)), " of ", nrow(out), " matched to ",
          length(unique(stats::na.omit(out$snp_id))), " matrix SNPs")
  return(invisible(out))
}

# --- summary (base R only) ---------------------------------------------------------------------------------

hm_tiers <- c("high", "medium")
tier_levels <- c("high", "medium", "single_trait", "low")

program_sets <- function(s) {
  m <- s$memberships
  if (is.null(m) || nrow(m) == 0) return(list())
  return(split(as.character(m$snp_id), as.character(m$program)))
}

jaccard <- function(a, b) {
  u <- length(union(a, b))
  return(if (u == 0) NA_real_ else length(intersect(a, b)) / u)
}

abs_cosine <- function(a, b) {
  den <- sqrt(sum(a^2)) * sqrt(sum(b^2))
  return(if (!is.finite(den) || den == 0) NA_real_ else abs(sum(a * b)) / den)
}

# Fitted values and the observed mask over the cells EBMF saw.
fit_cells <- function(s, m) {
  if (is.null(s$flash) || is.null(s$flash$L_pm) || s$flash$n_factors == 0) return(NULL)
  L <- s$flash$L_pm
  F <- s$flash$F_pm
  Y <- m$ebmf_input[rownames(L), rownames(F), drop = FALSE]
  return(list(L = L, F = F, Y = Y, O = !is.na(Y), Yhat = L %*% t(F)))
}

# Matrix-level fit: how well the observed cells are reproduced, and how much the fit puts on cells that
# were never observed (unobserved cells are fitted toward 0; a large fitted value there is imputed signal).
matrix_fit_metrics <- function(cells) {
  if (is.null(cells)) {
    return(data.frame(r2_observed = NA_real_, median_abs_fit_unobserved = NA_real_,
                      p95_abs_fit_unobserved = NA_real_, frac_unobserved_abs_fit_gt1 = NA_real_,
                      frac_unobserved_abs_fit_gt2 = NA_real_, fitted_ss_share_unobserved = NA_real_))
  }
  y <- cells$Y[cells$O]
  fo <- cells$Yhat[cells$O]
  fu <- abs(cells$Yhat[!cells$O])
  return(data.frame(
    r2_observed = 1 - sum((y - fo)^2) / sum(y^2),
    median_abs_fit_unobserved = stats::median(fu),
    p95_abs_fit_unobserved = unname(stats::quantile(fu, 0.95)),
    frac_unobserved_abs_fit_gt1 = mean(fu > 1),
    frac_unobserved_abs_fit_gt2 = mean(fu > 2),
    fitted_ss_share_unobserved = sum(fu^2) / sum(cells$Yhat^2)
  ))
}

# Per program: its trait loadings and how much of its own fitted signal (|L_k| x |F_jk| over its member
# SNPs j) falls on observed cells, and whether those observed cells have the sign the program fits.
program_metrics <- function(s, m, cells) {
  p <- s$programs
  if (is.null(p) || nrow(p) == 0) return(NULL)
  sets <- program_sets(s)
  names_by_id <- stats::setNames(as.character(m$trait_info$trait_name), as.character(m$trait_info$trait_id))
  rows <- lapply(seq_len(nrow(p)), function(i) {
    k <- as.integer(p$program[i])
    members <- intersect(sets[[as.character(k)]], if (is.null(cells)) character(0) else rownames(cells$F))
    out <- data.frame(
      run = s$run, missing_se = s$missing_se, program = k,
      confidence_tier = as.character(p$confidence_tier[i]),
      n_snps = as.integer(p$n_snps_filtered[i]),
      parent_program = p$parent_program[i],
      effective_n_traits = p$effective_n_traits[i],
      n_sig_traits = NA_integer_,
      mean_internal_similarity = p$mean_internal_similarity[i],
      connectedness = p$connectedness[i],
      similarity_z = p$similarity_z[i],
      similarity_q = p$similarity_q[i],
      replication = p$replication[i],
      factor_pve = p$factor_pve[i],
      observed_support = NA_real_,
      sign_agreement = NA_real_,
      top_traits = NA_character_,
      stringsAsFactors = FALSE
    )
    if (is.null(cells) || k > ncol(cells$L) || length(members) == 0) return(out)
    l <- cells$L[, k]
    f <- cells$F[members, k]
    out$n_sig_traits <- sum(s$flash$L_lfsr[, k] < lfsr_threshold & l != 0)
    w <- abs(l) %o% abs(f)
    o <- cells$O[, members, drop = FALSE]
    out$observed_support <- if (sum(w) > 0) sum(w[o]) / sum(w) else NA_real_
    fitted_sign <- sign(l %o% f)
    y <- cells$Y[, members, drop = FALSE]
    agree <- o & sign(y) == fitted_sign
    agree[is.na(agree)] <- FALSE
    out$sign_agreement <- if (sum(w[o]) > 0) sum(w[agree]) / sum(w[o]) else NA_real_
    # Traits in order of |loading|, signed so that + means the trait moves with the members' risk alleles.
    orient <- if (sum(f) < 0) -1 else 1
    sig <- which(s$flash$L_lfsr[, k] < lfsr_threshold & l != 0)
    sig <- sig[order(-abs(l[sig]))]
    if (length(sig) > 0) {
      top <- utils::head(sig, 5)
      nm <- names_by_id[rownames(cells$L)[top]]
      nm[is.na(nm)] <- rownames(cells$L)[top][is.na(nm)]
      out$top_traits <- paste0(nm, " (", ifelse(orient * l[top] > 0, "+", "-"), ")", collapse = "; ")
    }
    return(out)
  })
  return(do.call(rbind, rows))
}

# Each high/medium program's best SNP-set match in the other fit (any tier), both directions, and the
# congruence of the two programs' trait loadings.
reference_matches <- function(s, ref) {
  a_sets <- program_sets(s)
  r_sets <- program_sets(ref)
  one_way <- function(from, to, from_sets, to_sets, direction) {
    p <- from$programs
    keep <- p[as.character(p$confidence_tier) %in% hm_tiers, , drop = FALSE]
    if (nrow(keep) == 0) return(NULL)
    rows <- lapply(seq_len(nrow(keep)), function(i) {
      k <- as.character(keep$program[i])
      js <- vapply(to_sets, function(b) jaccard(from_sets[[k]], b), numeric(1))
      best <- if (length(js) == 0 || all(is.na(js))) NA_character_ else names(js)[which.max(js)]
      l_cos <- NA_real_
      if (!is.na(best) && !is.null(from$flash) && !is.null(to$flash)) {
        rows_common <- intersect(rownames(from$flash$L_pm), rownames(to$flash$L_pm))
        l_cos <- abs_cosine(from$flash$L_pm[rows_common, as.integer(k)],
                            to$flash$L_pm[rows_common, as.integer(best)])
      }
      to_tier <- if (is.na(best)) NA_character_ else
        as.character(to$programs$confidence_tier[match(best, as.character(to$programs$program))])
      return(data.frame(
        run = s$run, missing_se = s$missing_se, direction = direction,
        program = as.integer(k), confidence_tier = as.character(keep$confidence_tier[i]),
        n_snps = length(from_sets[[k]]),
        best_match = if (is.na(best)) NA_integer_ else as.integer(best),
        best_match_tier = to_tier,
        best_match_n_snps = if (is.na(best)) NA_integer_ else length(to_sets[[best]]),
        jaccard = if (is.na(best)) NA_real_ else max(js, na.rm = TRUE),
        loading_cosine = l_cos,
        stringsAsFactors = FALSE
      ))
    })
    return(do.call(rbind, rows))
  }
  return(rbind(
    one_way(ref, s, r_sets, a_sets, "reference_to_fit"),
    one_way(s, ref, a_sets, r_sets, "fit_to_reference")
  ))
}

# Suzuki benchmark for one T2D fit (univariate-analysis-suzuki-t2d.Rmd, 4c and 4d): index-SNV enrichment of
# each Suzuki cluster among a program's member SNPs, and the cosine between the program's mean profile over
# the Suzuki traits and the cluster's profile.
suzuki_tables <- function(s, m, snv, sz) {
  p <- s$programs
  strong <- as.character(p$program[as.character(p$confidence_tier) %in% hm_tiers])
  if (length(strong) == 0) return(NULL)
  sets <- program_sets(s)
  clusters <- sz$clusters$cluster

  matched <- snv[!is.na(snv$snp_id), , drop = FALSE]
  matched$snp_id <- as.character(matched$snp_id)
  matched$weight <- 1 / as.numeric(table(matched$snp_id)[matched$snp_id])
  wm <- tapply(matched$weight, list(matched$snp_id, factor(matched$cluster, levels = clusters)), sum)
  wm[is.na(wm)] <- 0
  matched_snps <- rownames(wm)
  background_share <- colSums(wm) / sum(wm)

  tm <- sz$trait_map
  tm$gpmap_trait_id <- as.character(tm$gpmap_trait_id)
  tm <- tm[!is.na(tm$gpmap_trait_id) & tm$gpmap_trait_id %in% rownames(m$ebmf_input), , drop = FALSE]
  prof <- sz$profiles[sz$profiles$trait_acronym %in% tm$trait_acronym, , drop = FALSE]
  prof$z <- prof$beta / prof$se
  cluster_profiles <- tapply(prof$z, list(factor(prof$trait_acronym, levels = tm$trait_acronym),
                                          factor(prof$cluster, levels = clusters)), sum)
  x_profile <- m$ebmf_input[tm$gpmap_trait_id, , drop = FALSE]
  x_profile[is.na(x_profile)] <- 0

  rows <- lapply(strong, function(k) {
    members <- intersect(sets[[k]], matched_snps)
    observed <- colSums(wm[members, , drop = FALSE])
    set.seed(20240214 + as.integer(k))
    null <- if (length(members) == 0) {
      matrix(0, length(clusters), n_perm_snv)
    } else {
      replicate(n_perm_snv, colSums(wm[sample(matched_snps, length(members)), , drop = FALSE]))
    }
    member_mean <- rowMeans(x_profile[, intersect(sets[[k]], colnames(x_profile)), drop = FALSE])
    cosine <- vapply(clusters, function(cl) {
      b <- cluster_profiles[, cl]
      ok <- !is.na(b)
      den <- sqrt(sum(member_mean[ok]^2)) * sqrt(sum(b[ok]^2))
      return(if (!is.finite(den) || den == 0) NA_real_ else sum(member_mean[ok] * b[ok]) / den)
    }, numeric(1))
    return(data.frame(
      run = s$run, missing_se = s$missing_se, program = as.integer(k),
      confidence_tier = as.character(p$confidence_tier[match(k, as.character(p$program))]),
      n_snps = length(sets[[k]]), n_matched = length(members), cluster = clusters,
      weight = unname(observed),
      enrichment = if (length(members) == 0) NA_real_ else unname((observed / length(members)) / background_share),
      p = (1 + rowSums(null >= observed)) / (n_perm_snv + 1),
      profile_cosine = unname(cosine),
      stringsAsFactors = FALSE
    ))
  })
  cells <- do.call(rbind, rows)
  cells$q <- stats::p.adjust(cells$p, method = "BH")
  return(cells)
}

# Per program: its top Suzuki cluster (smallest p among clusters with weight >= 2), as in the vignette.
suzuki_top <- function(cells) {
  if (is.null(cells) || nrow(cells) == 0) return(NULL)
  out <- lapply(split(cells, cells$program), function(x) {
    x <- x[x$weight >= 2, , drop = FALSE]
    if (nrow(x) == 0) {
      return(NULL)
    }
    x <- x[order(x$p, -x$enrichment), , drop = FALSE]
    return(x[1, c("run", "missing_se", "program", "confidence_tier", "cluster", "enrichment", "q")])
  })
  out <- do.call(rbind, out)
  if (!is.null(out)) names(out)[names(out) == "cluster"] <- "top_cluster"
  return(out)
}

data_spread <- function(m) {
  y <- m$ebmf_input
  z <- abs(m$x_matrix[!is.na(m$x_matrix)])
  yc <- abs(y[!is.na(y)])
  return(data.frame(
    run = m$run, n_traits = nrow(y), n_snps = ncol(y), frac_observed = mean(!is.na(y)),
    abs_z_p05 = unname(stats::quantile(z, 0.05)), abs_z_p10 = unname(stats::quantile(z, 0.10)),
    abs_z_p25 = unname(stats::quantile(z, 0.25)), abs_z_median = stats::median(z),
    abs_y_p05 = unname(stats::quantile(yc, 0.05)), abs_y_median = stats::median(yc),
    sd_y_observed = stats::sd(y[!is.na(y)]),
    background_mean_similarity = if (is.null(m$background)) NA_real_ else m$background$mean_similarity[1],
    background_edge_rate = if (is.null(m$background)) NA_real_ else m$background$frac_pairs_edge[1]
  ))
}

median_or_na <- function(x) {
  x <- x[is.finite(x)]
  return(if (length(x) == 0) NA_real_ else stats::median(x))
}

write_summary <- function() {
  fit_files <- list.files(fit_dir, pattern = "_se[0-9p]+\\.rds$", full.names = TRUE)
  if (length(fit_files) == 0) {
    log_msg("no fits in ", fit_dir)
    return(invisible(NULL))
  }
  fits <- lapply(fit_files, readRDS)
  fit_runs <- vapply(fits, function(s) return(s$run), character(1))
  fit_se <- vapply(fits, function(s) return(s$missing_se), numeric(1))
  ord <- order(match(fit_runs, names(runs)), fit_se)
  fits <- fits[ord]
  fit_runs <- fit_runs[ord]
  fit_se <- fit_se[ord]
  matrices <- lapply(stats::setNames(unique(fit_runs), unique(fit_runs)), function(r) return(readRDS(matrix_path(r))))

  sz <- NULL
  snv <- NULL
  if ("t2d" %in% fit_runs && file.exists(snv_csv)) {
    sz <- list(
      clusters = utils::read.csv(file.path(suzuki_dir, "clusters.csv"), stringsAsFactors = FALSE),
      profiles = utils::read.csv(file.path(suzuki_dir, "cluster_trait_profiles.csv"), stringsAsFactors = FALSE),
      trait_map = utils::read.csv(file.path(suzuki_dir, "trait_map.csv"), stringsAsFactors = FALSE)
    )
    snv <- utils::read.csv(snv_csv, stringsAsFactors = FALSE, colClasses = c(snp_id = "character"))
  }

  fit_rows <- list()
  program_rows <- list()
  match_rows <- list()
  suzuki_rows <- list()
  for (i in seq_along(fits)) {
    s <- fits[[i]]
    m <- matrices[[s$run]]
    ref_i <- which(fit_runs == s$run & fit_se == 1)
    ref <- if (length(ref_i) == 1) fits[[ref_i]] else NULL
    cells <- fit_cells(s, m)
    pm <- program_metrics(s, m, cells)
    rm_ <- if (is.null(ref)) NULL else reference_matches(s, ref)
    if (!is.null(pm) && !is.null(rm_)) {
      back <- rm_[rm_$direction == "fit_to_reference", c("program", "best_match", "best_match_tier", "jaccard",
                                                         "loading_cosine")]
      names(back) <- c("program", "ref_best_match", "ref_best_match_tier", "ref_jaccard", "ref_loading_cosine")
      pm <- merge(pm, back, by = "program", all.x = TRUE, sort = FALSE)
    }
    sc <- if (s$run == "t2d" && !is.null(snv)) suzuki_tables(s, m, snv, sz) else NULL
    st <- suzuki_top(sc)
    if (!is.null(pm) && !is.null(st)) {
      pm <- merge(pm, st[, c("program", "top_cluster", "enrichment", "q")], by = "program", all.x = TRUE,
                  sort = FALSE)
      names(pm)[names(pm) %in% c("enrichment", "q")] <- c("suzuki_enrichment", "suzuki_q")
    }

    p <- s$programs
    tiers <- table(factor(as.character(p$confidence_tier), levels = tier_levels))
    hm <- if (is.null(pm)) data.frame(program = integer(0), n_snps = integer(0)) else
      pm[pm$confidence_tier %in% hm_tiers, , drop = FALSE]
    sets <- program_sets(s)
    hm_sets <- sets[as.character(hm$program)]
    n_fit_snps <- if (is.null(cells)) NA_integer_ else nrow(cells$F)
    hm_snps <- unique(unlist(hm_sets))
    row <- data.frame(
      run = s$run, label = runs[[s$run]]$label, missing_se = s$missing_se, minutes = round(s$seconds / 60, 1),
      commit = s$commit,
      n_traits = if (is.null(cells)) NA_integer_ else nrow(cells$L), n_snps = n_fit_snps,
      n_factors = if (is.null(s$flash)) 0L else as.integer(s$flash$n_factors),
      n_global_dropped = length(s$details$dropped_global_factors),
      kmax_reached = isTRUE(s$details$greedy_Kmax_reached),
      n_programs = nrow(p), n_high = tiers[["high"]], n_medium = tiers[["medium"]],
      n_single_trait = tiers[["single_trait"]], n_low = tiers[["low"]],
      n_below_min_size = if (is.null(s$dropped_programs)) 0L else nrow(s$dropped_programs),
      frac_low = if (nrow(p) == 0) NA_real_ else tiers[["low"]] / nrow(p),
      hm_median_snps = median_or_na(hm$n_snps), hm_max_snps = if (nrow(hm) == 0) NA_real_ else max(hm$n_snps),
      max_program_snps = if (nrow(p) == 0) NA_real_ else max(p$n_snps_filtered),
      frac_snps_in_hm = if (is.na(n_fit_snps)) NA_real_ else length(hm_snps) / n_fit_snps,
      hm_programs_per_snp = if (length(hm_snps) == 0) NA_real_ else length(unlist(hm_sets)) / length(hm_snps),
      hm_median_effective_traits = median_or_na(hm$effective_n_traits),
      hm_median_sig_traits = median_or_na(hm$n_sig_traits),
      hm_median_similarity = median_or_na(hm$mean_internal_similarity),
      hm_median_replication = median_or_na(hm$replication),
      hm_median_observed_support = median_or_na(hm$observed_support),
      hm_median_sign_agreement = median_or_na(hm$sign_agreement),
      all_median_observed_support = median_or_na(pm$observed_support),
      stringsAsFactors = FALSE
    )
    row <- cbind(row, matrix_fit_metrics(cells))
    if (!is.null(rm_)) {
      to_fit <- rm_[rm_$direction == "reference_to_fit", , drop = FALSE]
      to_ref <- rm_[rm_$direction == "fit_to_reference", , drop = FALSE]
      row$ref_hm_programs <- nrow(to_fit)
      row$ref_hm_recovered <- sum(to_fit$jaccard >= match_jaccard, na.rm = TRUE)
      row$ref_hm_recovered_as_hm <- sum(to_fit$jaccard >= match_jaccard & to_fit$best_match_tier %in% hm_tiers,
                                        na.rm = TRUE)
      row$hm_matching_ref <- sum(to_ref$jaccard >= match_jaccard, na.rm = TRUE)
      row$ref_median_best_jaccard <- median_or_na(to_fit$jaccard)
      row$ref_median_loading_cosine <- median_or_na(to_fit$loading_cosine[to_fit$jaccard >= match_jaccard])
    }
    if (!is.null(sc)) {
      enriched <- if (is.null(st)) st else st[st$q <= 0.05, , drop = FALSE]
      row$suzuki_hm_enriched <- if (is.null(enriched)) 0L else nrow(enriched)
      row$suzuki_clusters_enriched <- if (is.null(enriched) || nrow(enriched) == 0) "" else
        paste(sort(unique(enriched$top_cluster)), collapse = "; ")
      best_cos <- tapply(sc$profile_cosine, sc$cluster, max, na.rm = TRUE)
      row$suzuki_clusters_cosine_ge_0.8 <- sum(best_cos >= 0.8, na.rm = TRUE)
      suzuki_rows[[length(suzuki_rows) + 1]] <- sc
    }
    fit_rows[[length(fit_rows) + 1]] <- row
    if (!is.null(pm)) program_rows[[length(program_rows) + 1]] <- pm
    if (!is.null(rm_)) match_rows[[length(match_rows) + 1]] <- rm_
  }

  bind <- function(x) {
    if (length(x) == 0) return(NULL)
    cols <- unique(unlist(lapply(x, names)))
    x <- lapply(x, function(d) {
      for (cc in setdiff(cols, names(d))) d[[cc]] <- NA
      return(d[, cols])
    })
    return(do.call(rbind, x))
  }
  fit_summary <- bind(fit_rows)
  utils::write.csv(fit_summary, file.path(out_dir, "fit_summary.csv"), row.names = FALSE)
  programs <- bind(program_rows)
  if (!is.null(programs)) {
    programs <- programs[order(match(programs$run, names(runs)), programs$missing_se,
                               match(programs$confidence_tier, tier_levels), -programs$n_snps), , drop = FALSE]
    utils::write.csv(programs, file.path(out_dir, "programs.csv"), row.names = FALSE)
  }
  matches <- bind(match_rows)
  if (!is.null(matches)) utils::write.csv(matches, file.path(out_dir, "reference_matches.csv"), row.names = FALSE)
  spread <- do.call(rbind, lapply(matrices, data_spread))
  utils::write.csv(spread, file.path(out_dir, "data_spread.csv"), row.names = FALSE)
  if (length(suzuki_rows) > 0) {
    sc <- do.call(rbind, suzuki_rows)
    utils::write.csv(sc, file.path(out_dir, "suzuki_cells.csv"), row.names = FALSE)
    by_cluster <- do.call(rbind, lapply(split(sc, list(sc$missing_se, sc$cluster), drop = TRUE), function(x) {
      e <- x[x$weight >= 2, , drop = FALSE]
      e <- e[order(e$p, -e$enrichment), , drop = FALSE]
      cmax <- x[which.max(x$profile_cosine), , drop = FALSE]
      return(data.frame(
        missing_se = x$missing_se[1], cluster = x$cluster[1],
        best_enriched_program = if (nrow(e) == 0) NA_integer_ else e$program[1],
        best_enrichment = if (nrow(e) == 0) NA_real_ else e$enrichment[1],
        best_enrichment_q = if (nrow(e) == 0) NA_real_ else e$q[1],
        n_programs_enriched = sum(x$q <= 0.05 & x$weight >= 2),
        best_cosine_program = if (nrow(cmax) == 0) NA_integer_ else cmax$program,
        best_cosine = if (nrow(cmax) == 0) NA_real_ else cmax$profile_cosine,
        stringsAsFactors = FALSE
      ))
    }))
    by_cluster <- by_cluster[order(by_cluster$missing_se, match(by_cluster$cluster, sz$clusters$cluster)), ]
    utils::write.csv(by_cluster, file.path(out_dir, "suzuki_by_cluster.csv"), row.names = FALSE)
  }

  show <- c("run", "missing_se", "n_factors", "n_global_dropped", "n_programs", "n_high", "n_medium",
            "n_single_trait", "n_low", "hm_median_snps", "max_program_snps", "hm_median_effective_traits",
            "hm_median_observed_support", "frac_unobserved_abs_fit_gt1", "ref_hm_recovered", "ref_hm_programs")
  show <- intersect(show, names(fit_summary))
  log_msg("summary written to ", out_dir)
  print(fit_summary[, show], row.names = FALSE, digits = 3)
  return(invisible(fit_summary))
}

# --- main ------------------------------------------------------------------------------------------------

log_msg("missing_se grid: ", paste(se_grid, collapse = ", "), " (mode: ", mode, ")")
if (mode != "summary") {
  commit <- load_gpmapr()
  base_settings <- gpmap_settings(
    resolve_ebmf_settings(path = file.path(analysis_repo, "vignettes", "_ebmf_settings.yml")),
    n_rep = n_rep
  )
  log_msg("settings: n_rep = ", base_settings$n_rep, ", lfsr ", base_settings$ebmf_lfsr_threshold,
          ", |F| ", base_settings$ebmf_magnitude_threshold, ", prior ", base_settings$ebmf_prior,
          ", min_effective_traits ", base_settings$min_effective_traits)
  todo <- switch(mode,
    all = c("t2d", "bmi_b", "bmi_a"),
    bmi = c("bmi_b", "bmi_a"),
    mode
  )
  duplicates <- trait_duplicates()
  targets <- list()
  for (run in todo) {
    targets <- fit_run(run, targets, duplicates, base_settings, commit)
    if (run == "t2d") {
      tryCatch(match_suzuki_snvs(), error = function(e) log_msg("Suzuki SNV matching failed: ", conditionMessage(e)))
    }
  }
}
tryCatch(write_summary(), error = function(e) log_msg("summary failed: ", conditionMessage(e)))
log_msg("all done")
