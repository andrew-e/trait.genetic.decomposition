# Why does loading-based tissue enrichment almost never pass the FDR?
#
# Diagnostics on saved decompose_trait() / trait_correspondence() results
# (no API calls, no refits). For every decomposition it reports:
#
#   1. structure  how informative tissue membership is: the share of the
#                 anchor's SNPs with any tissue QTL, how many tissues each QTL
#                 SNP is seen in (breadth), how often each tissue is present,
#                 and how strongly each tissue's 0/1 column tracks breadth.
#   2. methods    the loading-based test (lm(loading^2 ~ in_tissue)) as the
#                 package runs it, and four variants, each summarised as the
#                 number of tests, the number at p < 0.05 against the 5%
#                 expected by chance, pi1 (Storey's estimate of the share of
#                 non-null tests, 1 - 2 x share of p > 0.5) and the number at
#                 BH q <= 0.05:
#                   current       all EBMF factors x tissues in one BH family
#                                 (as in the package)
#                   shown_only    the same p-values, BH over the high/medium
#                                 programs only (the ones the report shows)
#                   breadth_adj   lm(loading^2 ~ in_tissue + breadth): more in
#                                 this tissue than the SNP's breadth predicts
#                   qtl_snps      SNPs with at least one tissue QTL only
#                   tissue_group  tissues collapsed to organ systems
#                                 (any tissue of the group), breadth-adjusted
#   3. top hits   the leading tissue (or group) per high/medium program and
#                 method.
#
# Usage (from the gpmapr folder, with the working tree installed or loaded):
#   Rscript scripts/tissue_enrichment_diagnostics.R <out_dir> <result.rds> [...]
# e.g.
#   Rscript scripts/tissue_enrichment_diagnostics.R tissue_diag \
#     ../analysis/results/rerun_beb0059/*.rds
#
# Writes <out_dir>/tissue_structure.csv, tissue_columns.csv,
# tissue_methods.csv, tissue_top_hits.csv and tissue_groups.csv, and prints
# the methods table.

# Uses gpmapr internals (gpmapr:::). gpmapr is the installed package, or a
# development checkout named in GPMAPR_PATH.
suppressPackageStartupMessages({
  if (nzchar(Sys.getenv("GPMAPR_PATH"))) {
    pkgload::load_all(Sys.getenv("GPMAPR_PATH"), export_all = FALSE, quiet = TRUE)
  } else {
    library(gpmapr)
  }
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript scripts/tissue_enrichment_diagnostics.R <out_dir> <result.rds> [...]")
}
out_dir <- args[1]
files <- args[-1]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Organ-system groups, matched case-insensitively on the tissue name, first
# match wins. Unmatched tissues go to "other"; tissue_groups.csv lists the
# mapping so it can be checked.
tissue_groups <- c(
  brain = "brain|cerebell|cortex(?!.*kidney)|hippocamp|hypothalam|caudate|putamen|nucleus accumbens|substantia|amygdala|spinal|pituitary|neuron|microglia",
  blood_immune = "blood|lymphocyte|lcl|spleen|monocyte|macrophage|neutrophil|t cell|t-cell|b cell|b-cell|nk |cd4|cd8|immune|platelet|thymus",
  liver = "liver|hepatocyte",
  adipose = "adipose|adipocyte|breast",
  digestive = "colon|esophagus|oesophagus|stomach|intestine|ileum|pancrea|gut",
  cardiovascular = "heart|artery|aorta|coronary|tibial artery|atrial|ventric",
  muscle = "muscle",
  skin = "skin|keratinocyte|fibroblast",
  endocrine = "thyroid|adrenal",
  lung = "lung|airway|bronch",
  kidney = "kidney|renal",
  reproductive = "testis|ovary|uterus|vagina|prostate|placenta",
  nerve = "nerve",
  plasma = "plasma|serum|protein"
)

group_of <- function(tissue) {
  t <- tolower(tissue)
  out <- rep("other", length(t))
  for (g in rev(names(tissue_groups))) {
    hit <- grepl(tissue_groups[[g]], t, perl = TRUE)
    out[hit] <- g
  }
  return(out)
}

# Slope of `x` in lm(y ~ x [+ z]) as estimate, t and two-sided p; fast enough
# for tens of thousands of fits.
slope_test <- function(y, x, z = NULL) {
  X <- if (is.null(z)) cbind(1, x) else cbind(1, x, z)
  if (length(unique(x)) < 2 || qr(X)$rank < ncol(X)) {
    return(c(estimate = NA, t = NA, p = NA))
  }
  fit <- stats::lm.fit(X, y)
  df <- length(y) - ncol(X)
  sigma2 <- sum(fit$residuals^2) / df
  xtx_inv <- chol2inv(qr.R(fit$qr))
  se <- sqrt(sigma2 * xtx_inv[2, 2])
  t <- fit$coefficients[2] / se
  return(c(estimate = unname(fit$coefficients[2]), t = unname(t), p = unname(2 * stats::pt(-abs(t), df))))
}

pi1 <- function(p) {
  p <- p[is.finite(p)]
  if (length(p) == 0) {
    return(NA_real_)
  }
  return(max(0, 1 - 2 * mean(p > 0.5)))
}

summarise_method <- function(tests, method, label) {
  p <- tests$p
  q <- stats::p.adjust(p, "BH")
  return(data.frame(
    result = label$result, trait_id = label$trait_id, trait_name = label$trait_name,
    method = method,
    n_programs = length(unique(tests$program)),
    n_tests = sum(is.finite(p)),
    n_p05 = sum(p < 0.05, na.rm = TRUE),
    expected_p05 = round(0.05 * sum(is.finite(p)), 1),
    pi1 = round(pi1(p), 3),
    min_p = signif(suppressWarnings(min(p, na.rm = TRUE)), 2),
    min_q = signif(suppressWarnings(min(q, na.rm = TRUE)), 2),
    n_q05 = sum(q <= 0.05, na.rm = TRUE),
    stringsAsFactors = FALSE
  ))
}

run_tests <- function(posterior, programs_tested, membership, covariate = NULL, snps = NULL,
                      min_category_size = 2L) {
  rows <- list()
  for (pg in programs_tested) {
    pl <- posterior[posterior$program == pg, , drop = FALSE]
    y <- pl$loading[match(rownames(membership), pl$snp_id)]
    keep <- is.finite(y)
    if (!is.null(snps)) {
      keep <- keep & rownames(membership) %in% snps
    }
    y2 <- y[keep]^2
    for (j in seq_len(ncol(membership))) {
      x <- membership[keep, j]
      if (sum(x) < min_category_size) {
        next
      }
      z <- if (is.null(covariate)) NULL else covariate[keep]
      st <- slope_test(y2, x, z)
      rows[[length(rows) + 1]] <- data.frame(
        program = as.character(pg), term = colnames(membership)[j],
        estimate = st[["estimate"]], t = st[["t"]], p = st[["p"]],
        n_in = sum(x), n = length(y2), stringsAsFactors = FALSE
      )
    }
  }
  out <- dplyr::bind_rows(rows)
  if (nrow(out) == 0) {
    out <- data.frame(program = character(0), term = character(0), estimate = numeric(0),
                      t = numeric(0), p = numeric(0), n_in = integer(0), n = integer(0))
  }
  return(out)
}

diagnose <- function(d, result_name) {
  label <- list(result = result_name, trait_id = as.character(d$trait$id), trait_name = d$trait$name)
  message("  ", d$trait$name)
  fit <- d$fit
  cg <- fit$coloc_groups
  posterior <- gpmapr:::ebmf_posterior_table(fit)
  posterior <- posterior[is.finite(posterior$loading), , drop = FALSE]
  snp_ids <- unique(as.character(posterior$snp_id))
  if (length(snp_ids) == 0 || !"tissue" %in% names(cg)) {
    return(NULL)
  }
  M <- gpmapr:::.snp_category_matrix(snp_ids, cg, snp_key = "variant_id", value_col = "tissue")
  breadth <- rowSums(M)
  all_programs <- sort(unique(posterior$program))
  shown <- as.character(programs(d, tiers = c("high", "medium"))$program)

  structure <- data.frame(
    result = result_name, trait_id = label$trait_id, trait_name = label$trait_name,
    n_snps = length(snp_ids),
    n_tissues = ncol(M),
    n_ebmf_factors = length(all_programs),
    n_programs_shown = length(shown),
    pct_snps_any_qtl = round(100 * mean(breadth > 0), 1),
    median_breadth_qtl_snps = if (any(breadth > 0)) stats::median(breadth[breadth > 0]) else NA,
    mean_tissue_presence_pct = round(100 * mean(colMeans(M)), 1),
    median_cor_tissue_vs_breadth = if (ncol(M) > 0) {
      round(stats::median(suppressWarnings(apply(M, 2, stats::cor, y = breadth)), na.rm = TRUE), 2)
    } else NA,
    median_member_snps = {
      m <- posterior[as.character(posterior$program) %in% shown & posterior$lfsr < 0.02 &
                       posterior$abs_loading > 0.5, , drop = FALSE]
      if (nrow(m) == 0) NA else stats::median(table(m$program))
    },
    stringsAsFactors = FALSE
  )
  columns <- data.frame(
    result = result_name, trait_name = label$trait_name,
    tissue = colnames(M), group = group_of(colnames(M)),
    n_snps_with_qtl = colSums(M),
    pct_snps = round(100 * colMeans(M), 1),
    cor_with_breadth = round(suppressWarnings(apply(M, 2, stats::cor, y = breadth)), 2),
    stringsAsFactors = FALSE
  )

  current_all <- run_tests(posterior, all_programs, M)
  current_all$q_all <- stats::p.adjust(current_all$p, "BH")
  current_shown <- current_all[current_all$program %in% shown, , drop = FALSE]
  breadth_adj <- run_tests(posterior, shown, M, covariate = breadth)
  qtl_only <- run_tests(posterior, shown, M, snps = rownames(M)[breadth > 0])
  groups <- group_of(colnames(M))
  G <- vapply(sort(unique(groups)), function(g) {
    return(as.integer(rowSums(M[, groups == g, drop = FALSE]) > 0))
  }, integer(nrow(M)))
  G <- matrix(G, nrow = nrow(M), dimnames = list(rownames(M), sort(unique(groups))))
  group_adj <- run_tests(posterior, shown, G, covariate = rowSums(G))

  methods <- rbind(
    summarise_method(current_all, "current (all factors, as in the package)", label),
    summarise_method(current_shown, "current p, shown programs only", label),
    summarise_method(breadth_adj, "breadth-adjusted, shown programs", label),
    summarise_method(qtl_only, "QTL SNPs only, shown programs", label),
    summarise_method(group_adj, "organ systems, breadth-adjusted, shown programs", label)
  )
  # The package's own count: q over all factors, restricted to shown programs.
  methods$n_q05_shown_under_package_bh <- c(
    sum(current_all$q_all[current_all$program %in% shown] <= 0.05, na.rm = TRUE), NA, NA, NA, NA
  )

  top <- function(tests, method) {
    tests <- tests[tests$program %in% shown & is.finite(tests$p) & tests$estimate > 0, , drop = FALSE]
    if (nrow(tests) == 0) {
      return(NULL)
    }
    tests$q_within_method <- stats::p.adjust(tests$p, "BH")
    tests <- tests[order(tests$program, tests$p), , drop = FALSE]
    tests <- tests[!duplicated(tests$program), , drop = FALSE]
    return(data.frame(
      result = result_name, trait_name = label$trait_name, method = method,
      program = tests$program, top_term = tests$term, p = signif(tests$p, 2),
      q_within_method = signif(tests$q_within_method, 2), n_in = tests$n_in, n = tests$n,
      stringsAsFactors = FALSE
    ))
  }
  top_hits <- dplyr::bind_rows(
    top(current_shown, "current"),
    top(breadth_adj, "breadth-adjusted"),
    top(qtl_only, "QTL SNPs only"),
    top(group_adj, "organ systems")
  )
  return(list(structure = structure, columns = columns, methods = methods, top = top_hits))
}

all_out <- list()
for (f in files) {
  message(basename(f))
  obj <- readRDS(f)
  decomps <- if (inherits(obj, "gpmap_correspondence")) obj$decompositions else list(obj)
  for (d in decomps) {
    if (!inherits(d, "gpmap_decomposition")) {
      next
    }
    res <- tryCatch(diagnose(d, basename(f)), error = function(e) {
      message("    failed: ", conditionMessage(e))
      return(NULL)
    })
    if (!is.null(res)) {
      all_out[[length(all_out) + 1]] <- res
    }
  }
}

bind <- function(part) {
  return(dplyr::bind_rows(lapply(all_out, `[[`, part)))
}
structure <- bind("structure")
columns <- bind("columns")
methods <- bind("methods")
top_hits <- bind("top")
utils::write.csv(structure, file.path(out_dir, "tissue_structure.csv"), row.names = FALSE)
utils::write.csv(columns, file.path(out_dir, "tissue_columns.csv"), row.names = FALSE)
utils::write.csv(methods, file.path(out_dir, "tissue_methods.csv"), row.names = FALSE)
utils::write.csv(top_hits, file.path(out_dir, "tissue_top_hits.csv"), row.names = FALSE)
utils::write.csv(unique(columns[, c("tissue", "group")]), file.path(out_dir, "tissue_groups.csv"), row.names = FALSE)

options(width = 200)
cat("\nStructure\n")
print(structure, row.names = FALSE)
cat("\nMethods (n_p05 vs expected_p05 and pi1 say whether there is signal to find; n_q05 whether it survives BH)\n")
print(methods[, c("trait_name", "method", "n_programs", "n_tests", "n_p05", "expected_p05", "pi1", "min_q", "n_q05")],
      row.names = FALSE)
cat("\nWritten to ", normalizePath(out_dir), "\n", sep = "")
