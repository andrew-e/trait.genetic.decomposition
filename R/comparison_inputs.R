# Inputs shared by every method in the method comparison (comparison/).
#
# Every method sees the same loci (the target's colocalising loci from one TDAC
# decomposition) and the same background traits, oriented on the target's risk
# allele. Two inputs fill that grid: `coloc`, the matrix TDAC factorises (a
# z-score where the trait colocalises with the locus, NA elsewhere), and
# `sumstats`, the same grid filled from summary statistics.


#' @title Shared Inputs for the Method Comparison
#' @description Collect what every method in the comparison works from, out of
#' one TDAC decomposition: the target's loci, its background traits, and the
#' colocalisation matrix TDAC factorised, oriented on the target's risk allele.
#' @param decomposition A `gpmap_decomposition` from [gpmapr::decompose_trait()].
#' @return A `tgd_comparison_inputs` list with
#'   \describe{
#'     \item{target}{`id` and `name` of the target trait.}
#'     \item{loci}{One row per locus: `snp_id` (the matrix column name),
#'       `coloc_group_id`, `variant_id`, `rsid`, `display_snp`, `chr`, `bp` and
#'       `z_target`, the target's z-score on the map's allele.}
#'     \item{traits}{One row per background trait: `trait_id`, `trait_name`,
#'       `trait_category`, `study` (the OpenGWAS id for OpenGWAS traits),
#'       `study_id` (the GPMap study id) and `sample_size`.}
#'     \item{matrices}{A list holding `coloc`, a loci x traits matrix of
#'       z-scores on the target's risk allele, `NA` where the trait does not
#'       colocalise with the locus. [add_sumstats_input()] adds `sumstats`.}
#'     \item{decomposition}{The decomposition itself, so TDAC can be scored
#'       without refitting.}
#'   }
#' @export
comparison_inputs <- function(decomposition) {
  if (!inherits(decomposition, "gpmap_decomposition")) {
    stop("decomposition must be a gpmap_decomposition from gpmapr::decompose_trait()")
  }
  fit <- decomposition$fit
  target_id <- as.character(decomposition$trait$id)
  x <- fit$x_matrix
  if (is.null(x) || !target_id %in% rownames(x)) {
    stop("The target trait is not a row of the decomposition's x_matrix")
  }
  background <- rownames(fit$ebmf_input)
  z_target <- x[target_id, ]
  if (anyNA(z_target)) {
    stop("The target has no z-score at some of its loci")
  }
  orientation <- ifelse(z_target < 0, -1, 1)

  # loci x traits; each row (locus) flipped onto the target's risk allele
  coloc <- t(x[background, , drop = FALSE]) * orientation
  dimnames(coloc) <- list(colnames(x), background)

  snp <- fit$snp_info
  loci <- snp[match(colnames(x), as.character(snp$snp_id)), , drop = FALSE]
  loci$snp_id <- as.character(loci$snp_id)
  cg <- fit$coloc_groups
  target_rows <- cg[as.character(cg$trait_id) == target_id, , drop = FALSE]
  loci$rsid <- if ("rsid" %in% names(target_rows)) {
    as.character(target_rows$rsid[match(loci$coloc_group_id, target_rows$coloc_group_id)])
  } else {
    NA_character_
  }
  loci$z_target <- as.numeric(z_target)
  rownames(loci) <- NULL

  first_row <- cg[!duplicated(as.character(cg$trait_id)), , drop = FALSE]
  first_row <- first_row[match(background, as.character(first_row$trait_id)), , drop = FALSE]
  info <- fit$trait_info[match(background, as.character(fit$trait_info$trait_id)), , drop = FALSE]
  column <- function(df, name) {
    if (name %in% names(df)) return(df[[name]])
    return(rep(NA, nrow(df)))
  }
  traits <- data.frame(
    trait_id = background,
    trait_name = as.character(info$trait_name),
    trait_category = as.character(column(first_row, "trait_category")),
    study = as.character(column(first_row, "study")),
    study_id = as.character(column(first_row, "study_id")),
    sample_size = as.numeric(column(first_row, "sample_size")),
    stringsAsFactors = FALSE
  )

  out <- list(
    target = list(id = target_id, name = .decomposition_name(decomposition)),
    loci = loci,
    traits = traits,
    matrices = list(coloc = coloc),
    decomposition = decomposition
  )
  class(out) <- "tgd_comparison_inputs"
  return(out)
}


.decomposition_name <- function(decomposition) {
  tr <- decomposition$trait
  for (field in c("name", "trait_name", "trait")) {
    if (!is.null(tr[[field]]) && length(tr[[field]]) == 1 && !is.na(tr[[field]])) {
      return(as.character(tr[[field]]))
    }
  }
  return(as.character(tr$id))
}


#' @export
print.tgd_comparison_inputs <- function(x, ...) {
  cat("<tgd_comparison_inputs> ", x$target$name, ": ", nrow(x$loci), " loci x ",
      nrow(x$traits), " background traits\n", sep = "")
  for (name in names(x$matrices)) {
    m <- x$matrices[[name]]
    cat(sprintf("  %-10s %5.1f%% of cells observed\n", name, 100 * mean(!is.na(m))))
  }
  return(invisible(x))
}


#' @title Add a Summary-Statistic Input
#' @description Fill the comparison's loci x traits grid from summary
#' statistics instead of colocalisation, for the methods that are normally run
#' on full summary statistics (bNMF, GFA) and for TDAC's input ablation.
#'
#' Associations come first from the GPMap ([gpmapr::associations()]), which
#' stores, at each coloc group's variant, the association of every study with
#' a fine-mapped signal in that LD block. Cells it does not cover belong to
#' studies with no signal at the fine-mapping threshold anywhere in the block.
#' With `opengwas = TRUE` those cells are looked up in OpenGWAS
#' (`ieugwasr::associations()`, by the locus's rsid with LD proxies), which
#' needs an OpenGWAS token (`OPENGWAS_JWT`). Any cell still missing is set to 0
#' when `fill_zero = TRUE`, as the bNMF pipeline does after its proxy search.
#'
#' OpenGWAS z-scores are put on the map's allele by matching their effect
#' allele to the alleles in the locus's `display_snp`, taking the second as
#' the map's effect allele (`map_effect_allele = "second"`). The sign
#' concordance with the colocalisation input over cells both have (`|z| > 3`)
#' is recorded in `meta`; it should be close to 1.
#' @param inputs From [comparison_inputs()].
#' @param name Name of the new input. Defaults to `"sumstats"`.
#' @param opengwas Look up the cells the GPMap does not cover in OpenGWAS.
#'   Defaults to `FALSE`.
#' @param fill_zero Set cells still missing to 0. Defaults to `TRUE`.
#' @param gpmap_fn Function `(variant_ids, study_ids)` returning associations
#'   with `variant_id`, `study_id`, `beta` and `se`. Defaults to
#'   [gpmapr::associations()]; replaceable for tests.
#' @param opengwas_fn Function `(rsids, study)` returning OpenGWAS
#'   associations of one study with `rsid`, `ea`, `nea`, `beta`, `se` (and
#'   `target_snp` when a proxy stands in). Defaults to a wrapper of
#'   `ieugwasr::associations()` with `proxies = 1, r2 = 0.8`.
#' @param map_effect_allele Which allele of `display_snp` is the map's effect
#'   allele: `"second"` (default) or `"first"`.
#' @param chunk_variants,chunk_studies Chunk sizes for the GPMap queries.
#' @param cache_dir Optional folder for one file per query, so a stopped build
#'   resumes where it stopped.
#' @param verbose Print progress.
#' @return `inputs` with `matrices[[name]]` (loci x traits, on the target's
#'   risk allele) and `meta[[name]]`: cells from each source and the sign
#'   concordance.
#' @export
add_sumstats_input <- function(inputs,
                               name = "sumstats",
                               opengwas = FALSE,
                               fill_zero = TRUE,
                               gpmap_fn = gpmapr::associations,
                               opengwas_fn = .opengwas_associations,
                               map_effect_allele = c("second", "first"),
                               chunk_variants = 100L,
                               chunk_studies = 100L,
                               cache_dir = NULL,
                               verbose = TRUE) {
  stopifnot(inherits(inputs, "tgd_comparison_inputs"))
  map_effect_allele <- match.arg(map_effect_allele)
  loci <- inputs$loci
  traits <- inputs$traits
  z <- matrix(NA_real_, nrow(loci), nrow(traits), dimnames = list(loci$snp_id, traits$trait_id))
  source <- matrix(NA_character_, nrow(loci), nrow(traits), dimnames = dimnames(z))
  if (!is.null(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. GPMap stored associations at each coloc group's variant
  variant_chunks <- split(seq_len(nrow(loci)), ceiling(seq_len(nrow(loci)) / chunk_variants))
  study_ok <- !is.na(traits$study_id)
  study_chunks <- split(which(study_ok), ceiling(seq_len(sum(study_ok)) / chunk_studies))
  n_query <- length(variant_chunks) * length(study_chunks)
  k <- 0L
  for (vi in seq_along(variant_chunks)) {
    for (si in seq_along(study_chunks)) {
      k <- k + 1L
      rows <- variant_chunks[[vi]]
      cols <- study_chunks[[si]]
      res <- .cached(cache_dir, sprintf("gpmap_%03d_%03d.rds", vi, si), function() {
        gpmap_fn(variant_ids = loci$variant_id[rows], study_ids = traits$study_id[cols])
      })
      if (verbose && (k %% 10L == 0L || k == n_query)) message("GPMap associations: ", k, " / ", n_query)
      if (is.null(res) || !is.data.frame(res) || nrow(res) == 0) next
      res <- res[is.finite(res$beta) & is.finite(res$se) & res$se > 0, , drop = FALSE]
      i <- match(as.character(res$variant_id), as.character(loci$variant_id))
      j <- match(as.character(res$study_id), as.character(traits$study_id))
      keep <- !is.na(i) & !is.na(j)
      z[cbind(i[keep], j[keep])] <- res$beta[keep] / res$se[keep]
      source[cbind(i[keep], j[keep])] <- "gpmap"
    }
  }

  # 2. OpenGWAS for the cells the GPMap does not cover
  concordance <- NA_real_
  if (isTRUE(opengwas)) {
    alleles <- .display_snp_alleles(loci$display_snp)
    map_ea <- if (map_effect_allele == "second") alleles$a2 else alleles$a1
    map_oa <- if (map_effect_allele == "second") alleles$a1 else alleles$a2
    has_study <- which(!is.na(traits$study) & nzchar(traits$study))
    for (jj in seq_along(has_study)) {
      j <- has_study[[jj]]
      need <- which(is.na(z[, j]) & !is.na(loci$rsid))
      if (length(need) == 0) next
      res <- .cached(cache_dir, paste0("opengwas_", make.names(traits$study[[j]]), ".rds"), function() {
        opengwas_fn(rsids = loci$rsid[need], study = traits$study[[j]])
      })
      if (verbose && (jj %% 25L == 0L || jj == length(has_study))) {
        message("OpenGWAS associations: ", jj, " / ", length(has_study), " studies")
      }
      if (is.null(res) || !is.data.frame(res) || nrow(res) == 0) next
      key <- if ("target_snp" %in% names(res)) dplyr::coalesce(as.character(res$target_snp), res$rsid) else res$rsid
      i <- match(key, loci$rsid)
      ok <- !is.na(i) & is.na(z[cbind(i, j)]) & is.finite(res$beta) & is.finite(res$se) & res$se > 0
      if (!any(ok)) next
      i <- i[ok]
      res <- res[ok, , drop = FALSE]
      same <- toupper(res$ea) == map_ea[i] & toupper(res$nea) == map_oa[i]
      flipped <- toupper(res$ea) == map_oa[i] & toupper(res$nea) == map_ea[i]
      # Proxies carry their own alleles; ieugwasr aligns a proxy's effect to
      # the target SNP's allele in `ea` when it can, so the same check applies.
      sign <- ifelse(same, 1, ifelse(flipped, -1, NA_real_))
      use <- !is.na(sign)
      z[cbind(i[use], j)] <- sign[use] * res$beta[use] / res$se[use]
      source[cbind(i[use], j)] <- "opengwas"
    }
  }

  # On the target's risk allele, like the colocalisation input
  orientation <- ifelse(loci$z_target < 0, -1, 1)
  z <- z * orientation

  coloc <- inputs$matrices$coloc
  both <- !is.na(z) & !is.na(coloc) & abs(z) > 3 & abs(coloc) > 3 & !is.na(source) & source == "opengwas"
  if (any(both)) {
    concordance <- mean(sign(z[both]) == sign(coloc[both]))
  }
  both_gpmap <- !is.na(z) & !is.na(coloc) & abs(z) > 3 & abs(coloc) > 3 & !is.na(source) & source == "gpmap"
  concordance_gpmap <- if (any(both_gpmap)) mean(sign(z[both_gpmap]) == sign(coloc[both_gpmap])) else NA_real_

  n_gpmap <- sum(source == "gpmap", na.rm = TRUE)
  n_opengwas <- sum(source == "opengwas", na.rm = TRUE)
  n_missing <- sum(is.na(z))
  if (isTRUE(fill_zero)) {
    source[is.na(z)] <- "zero"
    z[is.na(z)] <- 0
  }
  if (!is.na(concordance) && concordance < 0.9) {
    warning("OpenGWAS z-scores agree in sign with the colocalisation input in only ",
            round(100 * concordance), "% of strong cells: check map_effect_allele")
  }
  inputs$matrices[[name]] <- z
  if (is.null(inputs$meta)) inputs$meta <- list()
  inputs$meta[[name]] <- list(
    cells = c(gpmap = n_gpmap, opengwas = n_opengwas, missing = n_missing, total = length(z)),
    filled_zero = isTRUE(fill_zero),
    sign_concordance_gpmap = concordance_gpmap,
    sign_concordance_opengwas = concordance,
    source = source,
    map_effect_allele = map_effect_allele
  )
  return(inputs)
}


# One OpenGWAS study's associations at the given rsids, with LD proxies.
.opengwas_associations <- function(rsids, study) {
  if (!requireNamespace("ieugwasr", quietly = TRUE)) {
    stop("Package 'ieugwasr' is needed for OpenGWAS lookups: install.packages(\"ieugwasr\")")
  }
  res <- tryCatch(
    ieugwasr::associations(variants = rsids, id = study, proxies = 1, r2 = 0.8),
    error = function(e) {
      warning("OpenGWAS lookup failed for ", study, ": ", conditionMessage(e))
      return(NULL)
    }
  )
  if (is.null(res) || nrow(res) == 0) return(NULL)
  return(as.data.frame(res))
}


# "chr:pos A/G" -> the two alleles
.display_snp_alleles <- function(display_snp) {
  pair <- sub("^\\S+\\s+", "", as.character(display_snp))
  parts <- strsplit(pair, "/", fixed = TRUE)
  a1 <- vapply(parts, function(p) if (length(p) == 2) toupper(p[[1]]) else NA_character_, character(1))
  a2 <- vapply(parts, function(p) if (length(p) == 2) toupper(p[[2]]) else NA_character_, character(1))
  return(list(a1 = a1, a2 = a2))
}


# Read a cached result, or compute and cache it.
.cached <- function(cache_dir, file, compute) {
  if (is.null(cache_dir)) return(compute())
  path <- file.path(cache_dir, file)
  if (file.exists(path)) return(readRDS(path))
  value <- compute()
  saveRDS(value, path)
  return(value)
}


#' @title A Comparison Matrix
#' @description The loci x traits matrix a method is run on: one of the
#' inputs, optionally restricted to a trait panel, with missing cells set to
#' `fill` and, for the methods that take TDAC's preprocessing, compressed with
#' `s * asinh(x / s)` as [gpmapr::compress_effect_matrix()] does.
#' @param inputs From [comparison_inputs()].
#' @param input Name of the input (`"coloc"` or `"sumstats"`).
#' @param panel Optional trait ids to keep.
#' @param fill Value for missing cells (default `0`); `NA` keeps them.
#' @param compress_scale asinh scale, or `NULL` for none. Defaults to `NULL`.
#' @param min_loci Drop traits observed (non-zero) at fewer loci. Defaults to `2`.
#' @return A numeric loci x traits matrix.
#' @export
comparison_matrix <- function(inputs, input = "coloc", panel = NULL, fill = 0,
                              compress_scale = NULL, min_loci = 2L) {
  m <- inputs$matrices[[input]]
  if (is.null(m)) stop("No input called '", input, "': run add_sumstats_input() first?")
  if (!is.null(panel)) {
    m <- m[, intersect(colnames(m), as.character(panel)), drop = FALSE]
  }
  if (!is.na(fill)) m[is.na(m)] <- fill
  observed <- colSums(!is.na(m) & m != 0)
  m <- m[, observed >= min_loci, drop = FALSE]
  if (!is.null(compress_scale)) {
    m <- compress_scale * asinh(m / compress_scale)
  }
  return(m)
}
