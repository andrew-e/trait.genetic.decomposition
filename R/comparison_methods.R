# Methods in the comparison, each run on the comparison's shared inputs and
# returned in one standard form (a `tgd_method_fit`):
#   W           loci x K non-negative weights (how strongly a locus belongs)
#   H           traits x K signed trait loadings (the program's profile)
#   membership  loci x K logical (the method's own rule for "in the program")
# so every method is scored by the same code (comparison_scoring.R).


#' @title Methods in the Comparison
#' @description The methods [run_comparison_method()] can run, the inputs each
#' takes, and whether it returns overlapping (soft) or one-per-locus (hard)
#' assignments.
#' @return A data frame with `method`, `label`, `kind` (`"soft"` or
#'   `"hard"`), `inputs` and `notes`.
#' @export
comparison_methods <- function() {
  return(data.frame(
    method = c("tdac", "bnmf", "gfa", "kmeans", "hclust", "louvain", "tsvd"),
    label = c("TDAC (EBMF)", "bNMF", "GFA", "k-means", "Hierarchical (Ward)", "Louvain", "Truncated SVD"),
    kind = c("soft", "soft", "soft", "hard", "hard", "hard", "soft"),
    inputs = c("coloc, sumstats", "coloc, sumstats", "sumstats", "coloc, sumstats", "coloc, sumstats",
               "coloc, sumstats", "coloc, sumstats"),
    notes = c(
      "gpmapr::decompose_trait(); high and medium programs. On sumstats it is the input ablation.",
      "Udler-lab pipeline (bnmf-clustering): prep_z_matrix(), BayesNMF.L2EU, Method M cutoff on W.",
      "GFA::gfa_fit() on z-scores with sample sizes; R from GFA::R_pt(); membership lfsr < 0.02.",
      "Locus profiles (asinh, unit length); K by mean silhouette or fixed.",
      "Ward.D2 on cosine distance of locus profiles; K as for k-means.",
      "Communities of the locus similarity graph (cosine >= 0.2), as in Supplementary Note 7.",
      "DeGAs-style truncated SVD; a locus is in a component when its squared loading share exceeds 2 / n."
    ),
    stringsAsFactors = FALSE
  ))
}


#' @title Run One Method of the Comparison
#' @description Run a method on one of the comparison's inputs and return its
#' programs or clusters in the standard form scored by [score_method_fit()].
#' @param method One of `comparison_methods()$method`.
#' @param inputs From [comparison_inputs()] (and [add_sumstats_input()]).
#' @param input `"coloc"` or `"sumstats"`.
#' @param settings Named list of method settings (see Details).
#' @param seed RNG seed.
#' @param panel Optional trait ids to restrict the traits to.
#' @param bnmf_dir For `"bnmf"`: a clone of the bnmf-clustering repository.
#' @param cores Cores for TDAC.
#' @details Settings by method (defaults in brackets):
#' \describe{
#'   \item{tdac}{`tiers` (high, medium); any [gpmapr::gpmap_settings()] key.
#'     On `"coloc"` with the inputs' own decomposition and seed 1 the stored
#'     fit is used as it is (`refit = FALSE`). On `"sumstats"`,
#'     `max_snp_fraction` is set to 1, because every trait has a value at
#'     every locus.}
#'   \item{bnmf}{`n_reps` (25), `K` (20), `K0` (10), `tolerance` (1e-7),
#'     `phi` (1), `corr_cutoff` (0.85), `pval_cutoff` (Bonferroni, as in the
#'     pipeline), `compress_scale` (none, as published; 5 applies TDAC's
#'     asinh compression to the z-scores first, a sensitivity analysis for
#'     the heavy tails that otherwise dominate bNMF's squared-error fit).}
#'   \item{gfa}{`R` (`"pt"`: `GFA::R_pt()` on the input's cells with p above
#'     0.05; `"none"`: independence), `lfsr` (0.02), `kmax` (GFA's default,
#'     twice the number of traits).}
#'   \item{kmeans, hclust}{`k` (`"auto"`: mean silhouette over `k_range`
#'     2:20, or a number), `nstart` (50, k-means).}
#'   \item{louvain}{`threshold` (0.2), `min_size` (3).}
#'   \item{tsvd}{`k` (20), `share` (2: a locus is in a component when its
#'     squared loading share exceeds `share / n`).}
#' }
#' The generic methods (k-means, hierarchical, Louvain, truncated SVD) use
#' TDAC's preprocessing: z-scores on the target's risk allele, compressed with
#' `5 * asinh(x / 5)`, unobserved cells 0. Loci with no observed background
#' trait cannot be placed by them and are left unassigned.
#' @return A `tgd_method_fit`.
#' @export
run_comparison_method <- function(method, inputs, input = "coloc", settings = list(), seed = 1,
                                  panel = NULL, bnmf_dir = Sys.getenv("BNMF_CLUSTERING_DIR"),
                                  cores = 1L) {
  method <- match.arg(method, comparison_methods()$method)
  stopifnot(inherits(inputs, "tgd_comparison_inputs"))
  if (method == "gfa" && input == "coloc") {
    stop("GFA is run on summary statistics only (input = \"sumstats\")")
  }
  started <- Sys.time()
  res <- switch(
    method,
    tdac = .run_tdac(inputs, input, settings, seed, panel, cores),
    bnmf = .run_bnmf(inputs, input, settings, seed, panel, bnmf_dir),
    gfa = .run_gfa(inputs, input, settings, seed, panel),
    kmeans = .run_kmeans(inputs, input, settings, seed, panel),
    hclust = .run_hclust(inputs, input, settings, seed, panel),
    louvain = .run_louvain(inputs, input, settings, seed, panel),
    tsvd = .run_tsvd(inputs, input, settings, seed, panel)
  )
  res$method <- method
  res$input <- input
  res$seed <- seed
  res$settings <- settings
  res$seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  res$loci <- inputs$loci$snp_id
  class(res) <- "tgd_method_fit"
  return(.check_method_fit(res))
}


#' @export
print.tgd_method_fit <- function(x, ...) {
  n_member <- colSums(x$membership)
  cat("<tgd_method_fit> ", x$method, " on ", x$input, " (seed ", x$seed, "): ", ncol(x$W),
      " programs; members median ", stats::median(n_member), ", loci assigned ",
      sum(rowSums(x$membership) > 0), " / ", nrow(x$membership), "; ",
      round(x$seconds, 1), " s\n", sep = "")
  return(invisible(x))
}


.check_method_fit <- function(res) {
  K <- ncol(res$W)
  if (is.null(K) || K == 0) {
    res$W <- matrix(0, length(res$loci), 0, dimnames = list(res$loci, NULL))
    res$membership <- matrix(FALSE, length(res$loci), 0, dimnames = list(res$loci, NULL))
    res$H <- matrix(0, 0, 0)
    return(res)
  }
  # every locus of the comparison has a row, in the same order
  full <- function(m, fill) {
    out <- matrix(fill, length(res$loci), ncol(m), dimnames = list(res$loci, colnames(m)))
    keep <- intersect(rownames(m), res$loci)
    out[keep, ] <- m[keep, , drop = FALSE]
    return(out)
  }
  if (is.null(colnames(res$W))) colnames(res$W) <- paste0(res$method, "_", seq_len(K))
  colnames(res$membership) <- colnames(res$W)
  colnames(res$H) <- colnames(res$W)
  res$W <- full(res$W, 0)
  res$membership <- full(res$membership, FALSE)
  storage.mode(res$membership) <- "logical"
  return(res)
}


.setting <- function(settings, name, default) {
  if (is.null(settings[[name]])) return(default)
  return(settings[[name]])
}


# TDAC's preprocessing for the generic methods: asinh-compressed z, 0 unobserved.
.generic_matrix <- function(inputs, input, panel) {
  return(comparison_matrix(inputs, input, panel = panel, fill = 0, compress_scale = 5))
}


# Cluster centroids as trait profiles
.centroid_profiles <- function(m, labels) {
  ks <- sort(unique(labels[!is.na(labels)]))
  H <- vapply(ks, function(k) colMeans(m[which(labels == k), , drop = FALSE]), numeric(ncol(m)))
  H <- matrix(H, nrow = ncol(m), dimnames = list(colnames(m), paste0("C", ks)))
  return(H)
}


.hard_fit <- function(m, labels) {
  ks <- sort(unique(labels[!is.na(labels)]))
  member <- vapply(ks, function(k) !is.na(labels) & labels == k, logical(length(labels)))
  member <- matrix(member, nrow = length(labels), dimnames = list(rownames(m), paste0("C", ks)))
  return(list(W = member * 1, membership = member, H = .centroid_profiles(m, labels)))
}


.unit_rows <- function(m) {
  norm <- sqrt(rowSums(m^2))
  norm[norm == 0] <- 1
  return(m / norm)
}


.choose_k <- function(m, settings, cluster_fn) {
  k <- .setting(settings, "k", "auto")
  if (!identical(k, "auto")) return(as.integer(k))
  if (!requireNamespace("cluster", quietly = TRUE)) {
    stop("Package 'cluster' is needed to choose K by silhouette: install.packages(\"cluster\")")
  }
  k_range <- .setting(settings, "k_range", 2:20)
  k_range <- k_range[k_range < nrow(m)]
  d <- stats::as.dist(1 - tcrossprod(.unit_rows(m)))
  sil <- vapply(k_range, function(k) {
    lab <- cluster_fn(k)
    if (length(unique(lab)) < 2) return(NA_real_)
    return(mean(cluster::silhouette(lab, d)[, "sil_width"]))
  }, numeric(1))
  return(k_range[which.max(sil)])
}


.run_kmeans <- function(inputs, input, settings, seed, panel) {
  m <- .generic_matrix(inputs, input, panel)
  placed <- rowSums(m != 0) > 0
  x <- .unit_rows(m[placed, , drop = FALSE])
  nstart <- .setting(settings, "nstart", 50L)
  run <- function(k) {
    set.seed(seed)
    return(stats::kmeans(x, centers = k, nstart = nstart, iter.max = 100)$cluster)
  }
  k <- .choose_k(m[placed, , drop = FALSE], settings, run)
  labels <- rep(NA_integer_, nrow(m))
  labels[placed] <- run(k)
  out <- .hard_fit(m, labels)
  out$extra <- list(k = k, placed = sum(placed))
  return(out)
}


.run_hclust <- function(inputs, input, settings, seed, panel) {
  m <- .generic_matrix(inputs, input, panel)
  placed <- rowSums(m != 0) > 0
  x <- .unit_rows(m[placed, , drop = FALSE])
  tree <- stats::hclust(stats::as.dist(1 - tcrossprod(x)), method = "ward.D2")
  k <- .choose_k(m[placed, , drop = FALSE], settings, function(k) stats::cutree(tree, k = k))
  labels <- rep(NA_integer_, nrow(m))
  labels[placed] <- stats::cutree(tree, k = k)
  out <- .hard_fit(m, labels)
  out$extra <- list(k = k, placed = sum(placed))
  return(out)
}


.run_louvain <- function(inputs, input, settings, seed, panel) {
  m <- .generic_matrix(inputs, input, panel)
  threshold <- .setting(settings, "threshold", 0.2)
  min_size <- .setting(settings, "min_size", 3L)
  # cosine similarity of locus profiles, as gpmapr::snp_similarity_matrix()
  # loci with no observed trait have zero norm; they stay unassigned
  s <- suppressWarnings(gpmapr::snp_similarity_matrix(t(m))$s_matrix)
  s[!is.finite(s)] <- 0
  diag(s) <- 0
  s[s < threshold] <- 0
  g <- igraph::graph_from_adjacency_matrix(s, mode = "undirected", weighted = TRUE, diag = FALSE)
  set.seed(seed)
  comm <- igraph::membership(igraph::cluster_louvain(g))
  labels <- as.integer(comm[rownames(m)])
  sizes <- table(labels)
  labels[labels %in% as.integer(names(sizes)[sizes < min_size])] <- NA
  out <- .hard_fit(m, labels)
  out$extra <- list(threshold = threshold, n_communities = length(unique(stats::na.omit(labels))))
  return(out)
}


.run_tsvd <- function(inputs, input, settings, seed, panel) {
  m <- .generic_matrix(inputs, input, panel)
  k <- min(.setting(settings, "k", 20L), min(dim(m)) - 1L)
  share <- .setting(settings, "share", 2)
  set.seed(seed)
  sv <- if (requireNamespace("irlba", quietly = TRUE)) irlba::irlba(m, nv = k) else svd(m, nu = k, nv = k)
  U <- sv$u[, seq_len(k), drop = FALSE]
  V <- sv$v[, seq_len(k), drop = FALSE]
  d <- sv$d[seq_len(k)]
  contribution <- sweep(U^2, 2, colSums(U^2), "/")
  member <- contribution > share / nrow(m)
  dimnames(member) <- list(rownames(m), paste0("PC", seq_len(k)))
  W <- abs(U) %*% diag(d, k)
  dimnames(W) <- dimnames(member)
  H <- V %*% diag(d, k)
  dimnames(H) <- list(colnames(m), colnames(member))
  return(list(W = W, membership = member, H = H, extra = list(d = d)))
}


.run_gfa <- function(inputs, input, settings, seed, panel) {
  if (!requireNamespace("GFA", quietly = TRUE)) {
    stop("Package 'GFA' is needed: remotes::install_github(\"jean997/GFA\")")
  }
  m <- comparison_matrix(inputs, input, panel = panel, fill = 0, compress_scale = NULL)
  N <- inputs$traits$sample_size[match(colnames(m), inputs$traits$trait_id)]
  if (anyNA(N)) {
    N[is.na(N)] <- stats::median(N, na.rm = TRUE)
  }
  r_method <- .setting(settings, "R", "pt")
  R <- NULL
  if (identical(r_method, "pt")) {
    R <- GFA::R_pt(B_hat = m, S_hat = matrix(1, nrow(m), ncol(m)), p_val_thresh = 0.05,
                   cond_num = GFA::gfa_default_parameters()$cond_num - 1)
  }
  set.seed(seed)
  fit <- NULL
  params <- GFA::gfa_default_parameters()
  if (!is.null(settings$kmax)) params$kmax <- as.integer(settings$kmax)
  utils::capture.output(fit <- suppressMessages(GFA::gfa_fit(Z_hat = m, N = N, R = R, params = params)))
  if (is.null(fit$L_hat) || ncol(fit$L_hat) == 0) {
    return(list(W = NULL, membership = NULL, H = NULL, extra = list(R = r_method)))
  }
  L <- fit$L_hat
  Fh <- fit$F_hat
  K <- ncol(L)
  lfsr <- fit$fit$L_lfsr
  lfsr_cut <- .setting(settings, "lfsr", 0.02)
  member <- if (!is.null(lfsr) && nrow(lfsr) == nrow(L) && ncol(lfsr) >= K) {
    lfsr[, seq_len(K), drop = FALSE] < lfsr_cut
  } else {
    abs(L) > 2 * apply(abs(L), 2, stats::sd)
  }
  dimnames(member) <- list(rownames(m), paste0("GF", seq_len(K)))
  W <- abs(L)
  dimnames(W) <- dimnames(member)
  dimnames(Fh) <- list(colnames(m), colnames(member))
  return(list(W = W, membership = member, H = Fh, extra = list(R = r_method, pve = fit$gfa_pve)))
}


.run_bnmf <- function(inputs, input, settings, seed, panel, bnmf_dir) {
  env <- .bnmf_env(bnmf_dir)
  # Not colocalising is no shared signal (0); a summary statistic the sources
  # lack stays missing until the pipeline's own fill.
  m <- comparison_matrix(inputs, input, panel = panel, fill = if (input == "coloc") 0 else NA,
                         compress_scale = settings$compress_scale)
  N <- inputs$traits$sample_size[match(colnames(m), inputs$traits$trait_id)]
  N[is.na(N)] <- stats::median(N, na.rm = TRUE)
  N_mat <- matrix(N, nrow(m), ncol(m), byrow = TRUE, dimnames = dimnames(m))
  # The pipeline's p-value filter needs a finite minimum per trait
  m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]
  N_mat <- N_mat[, colnames(m), drop = FALSE]
  work <- tempfile("bnmf_")
  dir.create(work)
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE)
  prep <- utils::capture.output(res_prep <- env$prep_z_matrix(
    z_mat = m, N_mat = N_mat,
    corr_cutoff = .setting(settings, "corr_cutoff", 0.85),
    pval_cutoff = settings$pval_cutoff,
    nonneg = TRUE
  ))
  V0 <- res_prep$final_z_mat
  V0 <- V0[rowSums(V0) > 0, colSums(V0) > 0, drop = FALSE]
  bayes <- if (exists("BayesNMF.L2EU_optimized", envir = env)) env$BayesNMF.L2EU_optimized else env$BayesNMF.L2EU
  n_reps <- .setting(settings, "n_reps", 25L)
  set.seed(seed)
  reps <- lapply(seq_len(n_reps), function(r) {
    out <- NULL
    utils::capture.output(out <- bayes(
      V0 = V0, K = .setting(settings, "K", 20L), K0 = .setting(settings, "K0", 10L),
      tol = .setting(settings, "tolerance", 1e-7), phi = .setting(settings, "phi", 1)
    ))
    return(out)
  })
  run_k <- vapply(reps, function(r) length(r$active_components), integer(1))
  run_evid <- vapply(reps, function(r) r$n.evid[[length(r$n.evid)]], numeric(1))
  freq <- table(run_k)
  top <- as.integer(names(freq)[freq == max(freq)])
  # most frequent K; a tie goes to the K whose best run has the best evidence
  best_evid <- vapply(top, function(k) min(run_evid[run_k == k]), numeric(1))
  k_choice <- top[which.min(best_evid)]
  best <- which(run_k == k_choice)[which.min(run_evid[run_k == k_choice])]
  res <- reps[[best]]
  active <- res$active_components
  W <- res$W[, active, drop = FALSE]
  H <- res$H[active, , drop = FALSE]
  W[W < 1e-10] <- 0
  H[H < 1e-10] <- 0
  rownames(W) <- rownames(V0)
  colnames(W) <- paste0("X", seq_along(active))
  colnames(H) <- colnames(V0)
  cutoff <- NA_real_
  utils::capture.output(cutoff <- tryCatch(
    as.numeric(env$calculate_cutoff(as.data.frame(W), target = "W", output_dir = work)),
    error = function(e) NA_real_
  ))
  member <- if (is.na(cutoff)) W > 0 else W >= cutoff
  # signed trait loadings: the _pos column minus the _neg column
  base <- sub("_(pos|neg)$", "", colnames(H))
  traits <- unique(base)
  Hs <- vapply(traits, function(t) {
    pos <- colnames(H) == paste0(t, "_pos")
    neg <- colnames(H) == paste0(t, "_neg")
    p <- if (any(pos)) H[, pos] else 0
    n <- if (any(neg)) H[, neg] else 0
    return(p - n)
  }, numeric(nrow(H)))
  Hs <- matrix(Hs, nrow = nrow(H), dimnames = list(colnames(W), traits))
  return(list(
    W = W, membership = member, H = t(Hs),
    extra = list(K_runs = run_k, evidence = run_evid, K = k_choice, cutoff = cutoff,
                 traits_kept = res_prep$df_traits)
  ))
}


# The bnmf-clustering functions the wrapper calls, evaluated from the
# repository's scripts in their own environment (their library() calls and
# other top-level code are not run).
.bnmf_env <- function(bnmf_dir) {
  if (!nzchar(bnmf_dir) || !dir.exists(bnmf_dir)) {
    stop("Set bnmf_dir (or BNMF_CLUSTERING_DIR) to a clone of ",
         "https://github.com/gwas-partitioning/bnmf-clustering (comparison/setup_external.sh)")
  }
  wanted <- list(
    "run_bNMF_2025.R" = "BayesNMF.L2EU",
    "run_bNMF_optimized.R" = "BayesNMF.L2EU_optimized",
    "prep_bNMF_2025.R" = "prep_z_matrix",
    "post_bNMF_2025.R" = "calculate_cutoff"
  )
  imports <- new.env(parent = globalenv())
  for (pkg in c("dplyr", "tibble", "ggplot2", "magrittr", "tidyr", "readr", "stringr", "purrr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) next
    for (nm in getNamespaceExports(pkg)) {
      assign(nm, getExportedValue(pkg, nm), envir = imports)
    }
  }
  env <- new.env(parent = imports)
  for (file in names(wanted)) {
    path <- file.path(bnmf_dir, "scripts", file)
    if (!file.exists(path)) next
    exprs <- parse(path, keep.source = FALSE)
    for (e in exprs) {
      if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
            is.name(e[[2]]) && as.character(e[[2]]) %in% wanted[[file]]) {
        eval(e, envir = env)
      }
    }
  }
  missing <- setdiff(c("BayesNMF.L2EU", "prep_z_matrix", "calculate_cutoff"), ls(env))
  if (length(missing) > 0) {
    stop("Not found in ", bnmf_dir, "/scripts: ", paste(missing, collapse = ", "))
  }
  return(env)
}


.run_tdac <- function(inputs, input, settings, seed, panel, cores) {
  tiers <- .setting(settings, "tiers", c("high", "medium"))
  refit <- .setting(settings, "refit", FALSE)
  d <- inputs$decomposition
  if (input == "coloc" && !isTRUE(refit) && seed == 1 && is.null(panel) && !is.null(d)) {
    out <- .tdac_extract(d, tiers)
    out$extra$refit <- FALSE
    return(out)
  }
  obj <- .tdac_trait_object(inputs, input, panel)
  overrides <- settings[setdiff(names(settings), c("tiers", "refit"))]
  if (input != "coloc" && is.null(overrides$max_snp_fraction)) {
    overrides$max_snp_fraction <- 1
  }
  base <- if (!is.null(d$settings)) unclass(d$settings) else list()
  s <- gpmapr::gpmap_settings(base, overrides, seed = seed)
  fit <- gpmapr::decompose_trait(
    obj, settings = s, proxies = FALSE, remove_duplicates = FALSE, annotate = FALSE,
    cores = cores, verbose = FALSE
  )
  out <- .tdac_extract(fit, tiers)
  out$extra$refit <- TRUE
  return(out)
}


.tdac_extract <- function(d, tiers) {
  progs <- d$programs[d$programs$confidence_tier %in% tiers, , drop = FALSE]
  ids <- as.character(progs$program)
  loci <- colnames(d$fit$x_matrix)
  if (length(ids) == 0) {
    return(list(W = NULL, membership = NULL, H = NULL, extra = list(tiers = tiers)))
  }
  mem <- d$memberships[as.character(d$memberships$program) %in% ids, , drop = FALSE]
  W <- matrix(0, length(loci), length(ids), dimnames = list(loci, paste0("P", ids)))
  i <- match(as.character(mem$snp_id), loci)
  j <- match(as.character(mem$program), ids)
  W[cbind(i, j)] <- abs(mem$loading)
  prof <- d$profiles[as.character(d$profiles$program) %in% ids, , drop = FALSE]
  prof$w <- prof$loading * pmax(0, 1 - 2 * prof$lfsr)
  traits <- unique(as.character(prof$feature_trait_id))
  H <- matrix(0, length(traits), length(ids), dimnames = list(traits, paste0("P", ids)))
  H[cbind(match(as.character(prof$feature_trait_id), traits), match(as.character(prof$program), ids))] <- prof$w
  return(list(
    W = W, membership = W > 0, H = H,
    extra = list(tiers = tiers, tier = stats::setNames(progs$confidence_tier, paste0("P", ids)))
  ))
}


# A trait object of the shape gpmapr::decompose_trait() takes, with one row per
# observed cell of the input (z-scores on the target's risk allele, se 1) and
# one per locus for the target itself.
.tdac_trait_object <- function(inputs, input, panel) {
  m <- inputs$matrices[[input]]
  if (!is.null(panel)) m <- m[, intersect(colnames(m), as.character(panel)), drop = FALSE]
  loci <- inputs$loci
  traits <- inputs$traits
  obs <- which(!is.na(m), arr.ind = TRUE)
  rows <- data.frame(
    coloc_group_id = loci$coloc_group_id[obs[, "row"]],
    variant_id = loci$snp_id[obs[, "row"]],
    display_snp = loci$display_snp[obs[, "row"]],
    chr = loci$chr[obs[, "row"]],
    bp = loci$bp[obs[, "row"]],
    trait_id = colnames(m)[obs[, "col"]],
    beta = m[obs],
    stringsAsFactors = FALSE
  )
  target <- data.frame(
    coloc_group_id = loci$coloc_group_id, variant_id = loci$snp_id, display_snp = loci$display_snp,
    chr = loci$chr, bp = loci$bp, trait_id = inputs$target$id, beta = abs(loci$z_target),
    stringsAsFactors = FALSE
  )
  cg <- rbind(target, rows)
  info <- traits[match(cg$trait_id, traits$trait_id), , drop = FALSE]
  cg$trait_name <- ifelse(cg$trait_id == inputs$target$id, inputs$target$name, info$trait_name)
  cg$trait_category <- info$trait_category
  cg$se <- 1
  cg$min_p <- pmax(2 * stats::pnorm(-abs(cg$beta)), 1e-300)
  cg$tissue <- NA_character_
  cg$gene <- NA_character_
  cg$gene_id <- NA_character_
  cg <- cg[order(cg$coloc_group_id, cg$trait_id), , drop = FALSE]
  rownames(cg) <- NULL
  return(list(
    trait = list(id = inputs$target$id, trait = "COMPARISON", trait_name = inputs$target$name,
                 source_url = NA_character_),
    coloc_groups = cg
  ))
}
