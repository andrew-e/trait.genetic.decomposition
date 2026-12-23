# Published T2D clusters used as benchmarks in the method comparison, and their
# matching to the comparison's loci.


#' @title Suzuki et al. (2024) T2D Clusters as a Benchmark
#' @description The eight non-overlapping clusters of Suzuki et al. (2024),
#' from `inst/extdata/suzuki2024`: each index SNV's cluster, and each
#' cluster's mean association profile over the 37 clustering traits, mapped to
#' GPMap trait ids where the map has the trait.
#' @param dir Folder with the Suzuki tables. Defaults to the copy installed
#'   with this package.
#' @return A `tgd_benchmark` list: `name`, `type` (`"hard"`), `variants`
#'   (`rsid`, `chr`, `pos_b38`, `cluster`, `weight` = 1) and `profiles`
#'   (`cluster`, `trait_id`, `value`: the cluster mean of the
#'   sample-size-scaled z).
#' @export
benchmark_suzuki2024 <- function(dir = system.file("extdata", "suzuki2024", package = "trait.genetic.decomposition")) {
  if (!nzchar(dir) || !dir.exists(dir)) stop("Suzuki tables not found: ", dir)
  snv <- utils::read.csv(file.path(dir, "index_snv_clusters.csv"), stringsAsFactors = FALSE)
  prof <- utils::read.csv(file.path(dir, "cluster_trait_profiles.csv"), stringsAsFactors = FALSE)
  tmap <- utils::read.csv(file.path(dir, "trait_map.csv"), stringsAsFactors = FALSE)
  tmap <- tmap[!is.na(tmap$gpmap_trait_id) & tmap$match_type != "none", , drop = FALSE]
  prof$trait_id <- as.character(tmap$gpmap_trait_id[match(prof$trait_acronym, tmap$trait_acronym)])
  prof <- prof[!is.na(prof$trait_id), , drop = FALSE]
  out <- list(
    name = "suzuki2024",
    type = "hard",
    variants = data.frame(
      rsid = snv$rsid_current, chr = as.character(snv$chr), pos_b38 = snv$pos_b38,
      cluster = snv$cluster, weight = 1, stringsAsFactors = FALSE
    ),
    profiles = data.frame(cluster = prof$cluster, trait_id = prof$trait_id, value = prof$beta,
                          stringsAsFactors = FALSE)
  )
  class(out) <- "tgd_benchmark"
  return(out)
}


#' @title Smith et al. (2024) bNMF T2D Clusters as a Benchmark
#' @description The soft bNMF clusters of Smith, Deutsch et al. (2024), from
#' the variant cluster weights published in the bnmf-clustering repository
#' (`Smith_Deutsch_NatureMedicine_2024/<ancestry>/hg38_score_info`). A variant
#' listed in a cluster's file is a member of that cluster, so a variant can
#' belong to several. The repository has no licence file, so the weights are
#' read from a local clone (`comparison/setup_external.sh`) rather than copied
#' here.
#' @param bnmf_dir Path to a clone of
#'   <https://github.com/gwas-partitioning/bnmf-clustering>.
#' @param ancestry `"MultiAncestry"` (default, the published 12 clusters) or
#'   one of the ancestry folders (`"EUR"`, `"AFR"`, `"AMR"`, `"EAS"`).
#' @return A `tgd_benchmark` list: `name`, `type` (`"soft"`), `variants`
#'   (`rsid`, `chr`, `pos_b38`, `cluster`, `weight`) and `profiles` (`NULL`;
#'   the repository has no trait profiles).
#' @export
benchmark_smith2024 <- function(bnmf_dir, ancestry = "MultiAncestry") {
  dir <- file.path(bnmf_dir, "Smith_Deutsch_NatureMedicine_2024", ancestry, "hg38_score_info")
  if (!dir.exists(dir)) stop("Smith et al. weights not found: ", dir)
  files <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  files <- files[!grepl("Total_GRS", basename(files), fixed = TRUE)]
  if (length(files) == 0) stop("No cluster weight files in ", dir)
  rows <- lapply(files, function(f) {
    w <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
    return(data.frame(
      rsid = w$RSID, chr = as.character(w$Chr), pos_b38 = w$Pos_hg38,
      cluster = sub("\\.csv$", "", basename(f)), weight = w$Weight, stringsAsFactors = FALSE
    ))
  })
  out <- list(
    name = paste0("smith2024_", tolower(ancestry)),
    type = "soft",
    variants = do.call(rbind, rows),
    profiles = NULL
  )
  class(out) <- "tgd_benchmark"
  return(out)
}


#' @export
print.tgd_benchmark <- function(x, ...) {
  n_var <- length(unique(x$variants$rsid))
  cat("<tgd_benchmark> ", x$name, " (", x$type, "): ", length(unique(x$variants$cluster)),
      " clusters, ", n_var, " variants", sep = "")
  if (!is.null(x$matches)) {
    cat(", ", length(unique(x$matches$rsid[!is.na(x$matches$snp_id)])), " matched to loci", sep = "")
  }
  cat("\n")
  return(invisible(x))
}


#' @title Match Benchmark Variants to the Comparison's Loci
#' @description Find, for each benchmark variant, the comparison locus in
#' strongest linkage disequilibrium with it. The variant's rsid is resolved to a
#' GPMap variant id ([gpmapr::variants()]); a locus whose variant is the same
#' is a match with r = 1; otherwise the GPMap's stored LD
#' ([gpmapr::ld_proxies()]) between the variant and the loci is used, and the
#' best pair with r^2 at least `min_r2` is kept. Every method is scored on the
#' same matches.
#' @param benchmark From [benchmark_suzuki2024()] or [benchmark_smith2024()].
#' @param inputs From [comparison_inputs()].
#' @param min_r2 Minimum r^2 for an LD match. Defaults to `0.8`.
#' @param variants_fn,ld_proxies_fn API functions, replaceable for tests.
#' @param chunk_size Variants per API call.
#' @return `benchmark` with `matches`: one row per benchmark variant and
#'   cluster, with `snp_id` (the matched locus, `NA` if none) and `r`.
#' @export
match_benchmark <- function(benchmark, inputs, min_r2 = 0.8,
                            variants_fn = gpmapr::variants, ld_proxies_fn = gpmapr::ld_proxies,
                            chunk_size = 50L) {
  stopifnot(inherits(benchmark, "tgd_benchmark"), inherits(inputs, "tgd_comparison_inputs"))
  rsids <- unique(stats::na.omit(benchmark$variants$rsid))
  chunks <- split(rsids, ceiling(seq_along(rsids) / chunk_size))
  resolved <- do.call(rbind, lapply(chunks, function(ids) {
    res <- tryCatch(variants_fn(variants = ids, expand = FALSE), error = function(e) NULL)
    v <- if (is.list(res) && !is.data.frame(res)) res$variants else res
    if (is.null(v) || !is.data.frame(v) || nrow(v) == 0) return(NULL)
    return(data.frame(rsid = as.character(v$rsid), gpmap_variant_id = as.character(v$id),
                      stringsAsFactors = FALSE))
  }))
  if (is.null(resolved)) {
    resolved <- data.frame(rsid = character(0), gpmap_variant_id = character(0))
  }
  resolved <- resolved[!duplicated(resolved$rsid), , drop = FALSE]

  locus_variant <- as.character(inputs$loci$variant_id)
  queries <- unique(resolved$gpmap_variant_id)
  best <- data.frame(gpmap_variant_id = queries, snp_id = NA_character_, r = NA_real_,
                     stringsAsFactors = FALSE)
  exact <- match(queries, locus_variant)
  best$snp_id[!is.na(exact)] <- inputs$loci$snp_id[exact[!is.na(exact)]]
  best$r[!is.na(exact)] <- 1

  remaining <- queries[is.na(exact)]
  if (length(remaining) > 0) {
    ids <- unique(c(remaining, locus_variant))
    id_chunks <- split(ids, ceiling(seq_along(ids) / chunk_size))
    lds <- do.call(rbind, lapply(id_chunks, function(ch) {
      res <- tryCatch(ld_proxies_fn(variant_ids = ch), error = function(e) NULL)
      l <- if (is.list(res) && !is.data.frame(res)) res$lds else res
      if (is.null(l) || !is.data.frame(l) || nrow(l) == 0) return(NULL)
      return(data.frame(a = as.character(l$lead_variant_id), b = as.character(l$proxy_variant_id),
                        r = as.numeric(l$r), stringsAsFactors = FALSE))
    }))
    if (!is.null(lds) && nrow(lds) > 0) {
      both <- rbind(lds, data.frame(a = lds$b, b = lds$a, r = lds$r))
      both <- both[both$a %in% remaining & both$b %in% locus_variant & both$r^2 >= min_r2, , drop = FALSE]
      both <- both[order(-abs(both$r)), , drop = FALSE]
      both <- both[!duplicated(both$a), , drop = FALSE]
      i <- match(both$a, best$gpmap_variant_id)
      best$snp_id[i] <- inputs$loci$snp_id[match(both$b, locus_variant)]
      best$r[i] <- both$r
    }
  }
  m <- benchmark$variants
  m$gpmap_variant_id <- resolved$gpmap_variant_id[match(m$rsid, resolved$rsid)]
  hit <- match(m$gpmap_variant_id, best$gpmap_variant_id)
  m$snp_id <- best$snp_id[hit]
  m$r <- best$r[hit]
  benchmark$matches <- m
  return(benchmark)
}


#' @title Use Saved Matches for a Benchmark
#' @description Attach matches made earlier (for example
#' `analyses/results/missing_se/suzuki_snv_match.csv`, written by
#' `runs/missing_se_sensitivity.R`), so a benchmark can be scored offline.
#' @param benchmark From [benchmark_suzuki2024()] or [benchmark_smith2024()].
#' @param matches A data frame with `rsid` (or `rsid_current`), `snp_id` and,
#'   optionally, `ld_r` or `r`.
#' @return `benchmark` with `matches`, as from [match_benchmark()].
#' @export
use_benchmark_matches <- function(benchmark, matches) {
  stopifnot(inherits(benchmark, "tgd_benchmark"))
  key <- if ("rsid_current" %in% names(matches)) matches$rsid_current else matches$rsid
  r <- if ("ld_r" %in% names(matches)) matches$ld_r else if ("r" %in% names(matches)) matches$r else NA_real_
  lookup <- data.frame(rsid = as.character(key), snp_id = as.character(matches$snp_id), r = r,
                       stringsAsFactors = FALSE)
  lookup <- lookup[!duplicated(lookup$rsid), , drop = FALSE]
  m <- benchmark$variants
  i <- match(m$rsid, lookup$rsid)
  m$snp_id <- lookup$snp_id[i]
  m$r <- lookup$r[i]
  benchmark$matches <- m
  return(benchmark)
}
