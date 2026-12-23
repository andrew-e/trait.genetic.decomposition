# Scoring of method fits against published clusters, the same for every method.


#' @title Score a Method Fit Against a Benchmark
#' @description Compare a method's programs (or clusters) with a benchmark's
#' clusters over the loci that match a benchmark variant.
#'
#' For each program and cluster: the overlap of their loci, the fold
#' enrichment of the cluster among the program's loci, a one-sided
#' hypergeometric p-value and its BH q-value across every program and cluster
#' of the fit. Where the benchmark has trait profiles, the cosine between the
#' program's trait loadings and the cluster's profile over their shared traits.
#'
#' The one-row summary has the number of programs, their median size, the
#' share of the comparison's loci in any program and the mean number of
#' programs per assigned locus; the programs enriched for some cluster and the
#' clusters recovered by some program (q at most `q_threshold`); the mean over
#' clusters of the best fold enrichment and best profile cosine; the adjusted
#' Rand index against the benchmark's labels (loci with one cluster, each
#' locus labelled by its strongest program); and, for loci the benchmark puts
#' in two or more clusters, the share for which the method recovers at least
#' two of them. Each enriched program is matched to its most significant
#' cluster, and a locus recovers a cluster when it sits in a program matched
#' to it, so a method that gives each locus one program cannot recover two.
#' @param fit A `tgd_method_fit` from [run_comparison_method()].
#' @param benchmark A benchmark with `matches` ([match_benchmark()] or
#'   [use_benchmark_matches()]).
#' @param q_threshold q-value for an enrichment to count. Defaults to `0.05`.
#' @param min_shared_traits Fewest shared traits for a profile cosine.
#'   Defaults to `5`.
#' @return A list of `enrichment` (one row per program and cluster),
#'   `profiles` (one row per program and cluster, if the benchmark has
#'   profiles) and `summary` (one row).
#' @export
score_method_fit <- function(fit, benchmark, q_threshold = 0.05, min_shared_traits = 5L) {
  stopifnot(inherits(fit, "tgd_method_fit"), inherits(benchmark, "tgd_benchmark"))
  if (is.null(benchmark$matches)) stop("The benchmark has no matches: run match_benchmark() first")
  m <- benchmark$matches[!is.na(benchmark$matches$snp_id), , drop = FALSE]
  m <- m[m$snp_id %in% rownames(fit$membership), , drop = FALSE]
  universe <- unique(m$snp_id)
  clusters <- sort(unique(benchmark$variants$cluster))
  in_cluster <- matrix(FALSE, length(universe), length(clusters), dimnames = list(universe, clusters))
  for (cl in clusters) in_cluster[, cl] <- universe %in% m$snp_id[m$cluster == cl]
  member <- fit$membership[universe, , drop = FALSE]
  programs <- colnames(fit$membership)
  U <- length(universe)

  enrichment <- if (length(programs) == 0 || U == 0) {
    data.frame(program = character(0), cluster = character(0), n_program = integer(0),
               n_cluster = integer(0), overlap = integer(0), fold = numeric(0), p = numeric(0),
               q = numeric(0))
  } else {
    grid <- expand.grid(program = programs, cluster = clusters, stringsAsFactors = FALSE)
    grid$n_program <- colSums(member)[grid$program]
    grid$n_cluster <- colSums(in_cluster)[grid$cluster]
    grid$overlap <- mapply(function(p, cl) sum(member[, p] & in_cluster[, cl]), grid$program, grid$cluster)
    grid$fold <- ifelse(grid$n_program > 0 & grid$n_cluster > 0,
                        (grid$overlap / grid$n_program) / (grid$n_cluster / U), NA_real_)
    grid$p <- stats::phyper(grid$overlap - 1, grid$n_cluster, U - grid$n_cluster, grid$n_program,
                            lower.tail = FALSE)
    grid$p[grid$overlap == 0] <- 1
    grid$q <- stats::p.adjust(grid$p, method = "BH")
    grid
  }
  enriched <- enrichment[!is.na(enrichment$q) & enrichment$q <= q_threshold & enrichment$overlap > 0, , drop = FALSE]

  profiles <- NULL
  if (!is.null(benchmark$profiles) && length(programs) > 0) {
    prof <- benchmark$profiles
    profiles <- do.call(rbind, lapply(clusters, function(cl) {
      pc <- prof[prof$cluster == cl, , drop = FALSE]
      shared <- intersect(as.character(pc$trait_id), rownames(fit$H))
      do.call(rbind, lapply(programs, function(p) {
        if (length(shared) < min_shared_traits) {
          return(data.frame(program = p, cluster = cl, cosine = NA_real_, n_traits = length(shared)))
        }
        a <- fit$H[shared, p]
        b <- pc$value[match(shared, as.character(pc$trait_id))]
        den <- sqrt(sum(a^2) * sum(b^2))
        return(data.frame(program = p, cluster = cl, cosine = if (den > 0) sum(a * b) / den else NA_real_,
                          n_traits = length(shared)))
      }))
    }))
  }

  # each locus's label: its strongest program (or none)
  W <- fit$W[universe, , drop = FALSE] * member
  strongest <- if (length(programs) > 0) {
    ifelse(rowSums(member) > 0, programs[max.col(W, ties.method = "first")], "none")
  } else {
    rep("none", U)
  }
  single <- rowSums(in_cluster) == 1
  truth <- apply(in_cluster[single, , drop = FALSE], 1, function(r) clusters[which(r)])
  ari <- if (sum(single) > 1) .adjusted_rand_index(as.character(truth), strongest[single]) else NA_real_

  # Each enriched program is matched to one cluster, its most significant.
  # A locus recovers a cluster when it sits in a program matched to it, so
  # recovering two clusters takes two programs.
  matched <- enriched[order(enriched$q, -enriched$fold), , drop = FALSE]
  matched <- matched[!duplicated(matched$program), , drop = FALSE]
  multi <- rowSums(in_cluster) >= 2
  multi_recall <- NA_real_
  if (any(multi)) {
    recovered <- vapply(which(multi), function(i) {
      cls <- clusters[in_cluster[i, ]]
      progs <- programs[member[i, ]]
      return(sum(cls %in% matched$cluster[matched$program %in% progs]))
    }, numeric(1))
    multi_recall <- mean(recovered >= 2)
  }

  size <- colSums(fit$membership)
  best_fold <- if (nrow(enrichment) > 0) {
    tapply(enrichment$fold, enrichment$cluster, function(f) suppressWarnings(max(f, na.rm = TRUE)))
  } else {
    NA_real_
  }
  best_fold[!is.finite(best_fold)] <- NA
  best_cos <- if (!is.null(profiles) && nrow(profiles) > 0) {
    tapply(profiles$cosine, profiles$cluster, function(f) suppressWarnings(max(f, na.rm = TRUE)))
  } else {
    NA_real_
  }
  best_cos[!is.finite(best_cos)] <- NA
  assigned <- rowSums(fit$membership) > 0
  summary <- data.frame(
    method = fit$method, input = fit$input, seed = fit$seed, benchmark = benchmark$name,
    n_programs = length(programs),
    median_size = if (length(size) > 0) stats::median(size) else NA_real_,
    loci_assigned = mean(assigned),
    programs_per_assigned_locus = if (any(assigned)) mean(rowSums(fit$membership)[assigned]) else NA_real_,
    matched_loci = U,
    programs_enriched = length(unique(enriched$program)),
    clusters_recovered = length(unique(enriched$cluster)),
    clusters = length(clusters),
    mean_best_fold = mean(best_fold, na.rm = TRUE),
    mean_best_cosine = if (all(is.na(best_cos))) NA_real_ else mean(best_cos, na.rm = TRUE),
    ari = ari,
    multi_cluster_loci = sum(multi),
    multi_cluster_recall = multi_recall,
    seconds = fit$seconds,
    stringsAsFactors = FALSE
  )
  return(list(enrichment = enrichment, profiles = profiles, summary = summary))
}


#' @title Stability of a Method Across Seeds
#' @description How much a method's programs change between refits with
#' different seeds: for each pair of fits, the mean over programs of the best
#' absolute cosine between a program's trait loadings and any program of the
#' other fit (averaged both ways), and the adjusted Rand index of the loci's
#' strongest-program labels.
#' @param fits `tgd_method_fit`s of one method and input.
#' @return A data frame with one row per pair of fits.
#' @export
stability_across_seeds <- function(fits) {
  if (length(fits) < 2) return(NULL)
  pairs <- utils::combn(length(fits), 2)
  label <- function(f) {
    if (ncol(f$membership) == 0) return(rep("none", nrow(f$membership)))
    W <- f$W * f$membership
    return(ifelse(rowSums(f$membership) > 0, colnames(W)[max.col(W, ties.method = "first")], "none"))
  }
  best_cos <- function(A, B) {
    shared <- intersect(rownames(A), rownames(B))
    if (length(shared) < 2 || ncol(A) == 0 || ncol(B) == 0) return(NA_real_)
    a <- A[shared, , drop = FALSE]
    b <- B[shared, , drop = FALSE]
    na <- sqrt(colSums(a^2))
    nb <- sqrt(colSums(b^2))
    na[na == 0] <- 1
    nb[nb == 0] <- 1
    cs <- abs(crossprod(a, b)) / outer(na, nb)
    return(mean(apply(cs, 1, max)))
  }
  rows <- lapply(seq_len(ncol(pairs)), function(k) {
    a <- fits[[pairs[1, k]]]
    b <- fits[[pairs[2, k]]]
    data.frame(
      method = a$method, input = a$input, seed_a = a$seed, seed_b = b$seed,
      programs_a = ncol(a$W), programs_b = ncol(b$W),
      profile_match = mean(c(best_cos(a$H, b$H), best_cos(b$H, a$H))),
      ari = .adjusted_rand_index(label(a), label(b)),
      stringsAsFactors = FALSE
    )
  })
  return(do.call(rbind, rows))
}
