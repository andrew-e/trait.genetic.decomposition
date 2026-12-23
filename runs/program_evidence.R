# Evidence beyond the link tiers for the programs of saved trait_correspondence() results
# (one results folder, every comparison in it). Nothing here changes a tier or a link; it is a
# diagnostic of what the tiers miss.
#
#   phi  Coverage-aware profile similarity. Plain phi compares two programs only over the
#        background traits both fits carry, so a program defined by traits the other fit never
#        sees scores about 0 whatever its biology. phi_soft compares them over the union of both
#        fits' background traits and lets related traits stand in for each other: the soft
#        cosine a'Sb / sqrt(a'Sa b'Sb), with a and b the programs' confidence-weighted trait
#        loadings and S the cosine similarity of the traits' oriented z-scores over both
#        anchors' loci. phi_strong does the same keeping only strongly related traits
#        (|S| >= min_similarity). p_soft shuffles program b's loadings over its own fit's traits
#        (as p_phi does for phi), so a pair that looks alike only because S links most traits
#        to most others is not significant. Programs of every tier but low are compared.
#   snp  SNP-level evidence for the programs phi cannot judge: single_trait programs (a
#        one-trait profile gives |phi| near 1 or 0 whatever the biology) and co-anchor programs
#        (their strongest trait is another anchor of the comparison, which phi leaves out).
#        For each such program and each program of the other traits: the claimed loci they
#        share against a hypergeometric null over the loci both traits carry (p_overlap), and
#        the summary-statistic lookup of the program's SNPs in each other uploaded trait
#        (as trait_correspondence() runs for the high- and medium-confidence programs).
#
# Run through run_evidence.sh, after the comparisons have finished:
#   bash run_evidence.sh                 # both, on the newest results/rerun_<commit>/ folder
#   bash run_evidence.sh phi|snp|all [results folder]
# Writes evidence_phi_pairs.csv, evidence_snp_pairs.csv and evidence_snp_lookup.csv into the
# results folder, and a summary in the log.

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[[1]] else "all"
stopifnot(mode %in% c("phi", "snp", "all"))

repo <- Sys.getenv("GPMAPR_REPO", path.expand("~/Documents/Projects/gpmap/gpmapr"))
analysis_dir <- Sys.getenv(
  "ANALYSIS_DIR",
  path.expand("~/Library/CloudStorage/OneDrive-UniversityofBristol/054 - Trait Decomposition/analyses")
)
results_root <- file.path(analysis_dir, "results")

n_perm <- 1000L           # permutations for p_soft and for the lookup
seed <- 1
min_similarity <- 0.5     # |S| kept by phi_strong
report_phi <- 0.8         # |phi| at which pairs are listed in the log (phi_high)

log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}

in_dir <- if (length(args) >= 2) {
  normalizePath(args[[2]], mustWork = TRUE)
} else {
  dirs <- list.files(results_root, pattern = "^rerun_", full.names = TRUE)
  dirs <- dirs[dir.exists(dirs)]
  if (length(dirs) == 0) stop("No results/rerun_<commit>/ folder: run `bash run.sh rerun` first")
  dirs[which.max(file.mtime(dirs))]
}
files <- list.files(in_dir, pattern = "^[A-Z]_[A-Za-z0-9_]+\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("No comparison results (<letter>_<name>.rds) in ", in_dir)

for (pkg in c("pkgload")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Please install.packages(\"", pkg, "\") first")
}
pkgload::load_all(repo, quiet = TRUE, export_all = FALSE)
log_msg("gpmapr from ", repo, "; mode ", mode, "; results in ", in_dir, ": ",
        paste(basename(files), collapse = ", "))

conf <- function(lfsr) {
  return(gpmapr:::.confidence_factor(lfsr))
}

write_csv <- function(df, name) {
  path <- file.path(in_dir, name)
  utils::write.csv(df, path, row.names = FALSE)
  log_msg("wrote ", path)
}

# --- programs ------------------------------------------------------------------------
# Every program of at least min_module_size SNPs (every tier), with its sign-oriented SNP and
# trait loadings, as extract_program_loadings() gives the high- and medium-confidence ones.
all_programs <- function(d) {
  ex <- extract_program_loadings(d$fit, d$summary, valid_only = FALSE)
  keep <- d$programs$program
  for (part in c("loadings", "profiles", "programs")) {
    ex[[part]] <- ex[[part]][ex[[part]]$program %in% keep, , drop = FALSE]
  }
  return(ex)
}

# One row per program: label ("MDD P7"), tier, its three strongest traits, and whether phi
# cannot judge it (single_trait, or its strongest trait is another anchor: coanchor).
program_info <- function(x, progs, names_map) {
  keys <- stats::setNames(x$run_info$keys, x$run_info$guids)
  anchors <- names(x$decompositions)
  rows <- lapply(anchors, function(t) {
    d <- x$decompositions[[t]]
    pr <- progs[[t]]$profiles
    pr$weighted <- pr$loading * conf(pr$lfsr)
    p <- d$programs
    out <- lapply(seq_len(nrow(p)), function(i) {
      pid <- paste0(t, ":", p$program[i])
      s <- pr[pr$program_id == pid, , drop = FALSE]
      s <- s[order(-abs(s$weighted)), , drop = FALSE]
      top <- utils::head(s, 3)
      top_id <- if (nrow(s) > 0) as.character(s$feature_trait_id[1]) else NA_character_
      tier <- as.character(p$confidence_tier[i])
      coanchor <- !is.na(top_id) && top_id %in% setdiff(anchors, t)
      kind <- if (coanchor) "coanchor" else if (tier == "single_trait") "single_trait" else ""
      return(data.frame(
        program_id = pid, trait_id = t, label = paste0(keys[[t]], " P", p$program[i]),
        tier = tier, effective_n_traits = round(p$effective_n_traits[i], 2),
        n_snps = p$n_snps_filtered[i], kind = kind,
        top_traits = paste(sprintf("%s %+.1f", substr(names_map[as.character(top$feature_trait_id)], 1, 40),
                                   top$weighted), collapse = "; "),
        stringsAsFactors = FALSE
      ))
    })
    return(do.call(rbind, out))
  })
  return(do.call(rbind, rows))
}

# Trait id -> name over every fit of a comparison.
trait_names <- function(x) {
  info <- do.call(rbind, lapply(x$decompositions, function(d) d$fit$trait_info[, c("trait_id", "trait_name")]))
  info <- info[!duplicated(info$trait_id), , drop = FALSE]
  return(stats::setNames(as.character(info$trait_name), as.character(info$trait_id)))
}

# The package's phi_traits and tier of each scored pair, keyed both ways round.
package_pairs <- function(x) {
  pr <- x$pairs
  key <- c(paste(pr$program_id_a, pr$program_id_b), paste(pr$program_id_b, pr$program_id_a))
  return(list(
    phi = stats::setNames(rep(pr$phi_traits, 2), key),
    tier = stats::setNames(rep(as.character(pr$tier), 2), key)
  ))
}

# --- phi -----------------------------------------------------------------------------
# programs x traits matrix of confidence-weighted, sign-oriented trait loadings.
weighted_matrix <- function(profiles, programs, feats) {
  m <- matrix(0, length(programs), length(feats), dimnames = list(programs, feats))
  p <- profiles[profiles$program_id %in% programs & profiles$feature_trait_id %in% feats, , drop = FALSE]
  if (nrow(p) > 0) {
    m[cbind(p$program_id, as.character(p$feature_trait_id))] <- p$loading * conf(p$lfsr)
  }
  return(m)
}

# Cosine similarity of the traits' oriented, compressed z-scores over both anchors' loci (a
# trait not in a fit contributes zeros there). Flipping a locus's allele flips every trait at
# it, so each pair's similarity does not depend on which anchor a locus is oriented to.
trait_similarity <- function(da, db, feats) {
  block <- function(d) {
    m <- d$fit$ebmf_input
    out <- matrix(0, length(feats), ncol(m), dimnames = list(feats, NULL))
    rows <- intersect(feats, rownames(m))
    v <- m[rows, , drop = FALSE]
    v[!is.finite(v)] <- 0
    out[rows, ] <- v
    return(out)
  }
  n <- cbind(block(da), block(db))
  norm <- sqrt(rowSums(n^2))
  norm[norm == 0] <- 1
  n <- n / norm
  s <- tcrossprod(n)
  diag(s) <- 1
  return(s)
}

# (Soft) cosine between the rows of A and of B; S = NULL is the plain cosine.
row_cosine <- function(A, B, S = NULL) {
  if (is.null(S)) {
    num <- A %*% t(B)
    na <- rowSums(A^2)
    nb <- rowSums(B^2)
  } else {
    AS <- A %*% S
    num <- AS %*% t(B)
    na <- rowSums(AS * A)
    nb <- rowSums((B %*% S) * B)
  }
  na[!(na > 0)] <- NA
  nb[!(nb > 0)] <- NA
  out <- num / sqrt(outer(na, nb))
  out[!is.finite(out)] <- NA
  return(out)
}

# Two-sided permutation p of phi_soft: each program of B's loadings shuffled over B's own traits
# (the same shuffles for every program of the trait pair).
soft_permutation_p <- function(A, B, S, obs, b_traits, n_perm) {
  idx <- match(b_traits, colnames(B))
  p <- matrix(NA_real_, nrow(A), nrow(B), dimnames = dimnames(obs))
  if (length(idx) < 2) return(p)
  perms <- replicate(n_perm, sample.int(length(idx)))
  na <- rowSums((A %*% S) * A)
  na[!(na > 0)] <- NA
  for (j in seq_len(nrow(B))) {
    bj <- B[j, idx]
    if (all(bj == 0)) next
    Bp <- matrix(0, n_perm, ncol(B))
    Bp[, idx] <- t(matrix(bj[perms], nrow = length(idx)))
    BpS <- Bp %*% S
    nb <- rowSums(BpS * Bp)
    nb[!(nb > 0)] <- NA
    null <- (BpS %*% t(A)) / sqrt(outer(nb, na))
    o <- abs(obs[, j]) - 1e-12
    exceed <- colSums(abs(null) >= matrix(o, n_perm, nrow(A), byrow = TRUE), na.rm = TRUE)
    p[, j] <- ifelse(is.finite(obs[, j]), (1 + exceed) / (n_perm + 1), NA_real_)
  }
  return(p)
}

# The three trait pairs carrying the most of phi_soft's numerator, as "trait ~ trait 34%".
soft_drivers <- function(a, b, S, names_map, top = 3) {
  contrib <- outer(a, b) * S
  total <- sum(abs(contrib))
  if (!(total > 0)) return(NA_character_)
  o <- order(-abs(contrib))[seq_len(min(top, sum(contrib != 0)))]
  ij <- arrayInd(o, dim(contrib))
  feats <- colnames(S)
  return(paste(sprintf("%s ~ %s %.0f%%",
                       substr(names_map[feats[ij[, 1]]], 1, 30), substr(names_map[feats[ij[, 2]]], 1, 30),
                       100 * contrib[o] / total), collapse = "; "))
}

phi_evidence <- function(x, name, progs, info, names_map) {
  ids <- names(x$decompositions)
  pkg <- package_pairs(x)
  compared <- info$program_id[info$tier != "low"]
  rows <- list()
  for (pair in utils::combn(ids, 2, simplify = FALSE)) {
    ta <- pair[[1]]
    tb <- pair[[2]]
    da <- x$decompositions[[ta]]
    db <- x$decompositions[[tb]]
    drop <- c(ta, tb, da$exclude_trait_ids, db$exclude_trait_ids)
    fa <- setdiff(unique(as.character(progs[[ta]]$profiles$feature_trait_id)), drop)
    fb <- setdiff(unique(as.character(progs[[tb]]$profiles$feature_trait_id)), drop)
    feats <- union(fa, fb)
    shared <- intersect(fa, fb)
    pa <- intersect(unique(progs[[ta]]$profiles$program_id), compared)
    pb <- intersect(unique(progs[[tb]]$profiles$program_id), compared)
    if (length(pa) == 0 || length(pb) == 0 || length(feats) < 2) next
    A <- weighted_matrix(progs[[ta]]$profiles, pa, feats)
    B <- weighted_matrix(progs[[tb]]$profiles, pb, feats)
    S <- trait_similarity(da, db, feats)
    strong <- S
    strong[abs(strong) < min_similarity] <- 0
    phi <- if (length(shared) >= 2) row_cosine(A[, shared, drop = FALSE], B[, shared, drop = FALSE]) else NA * A %*% t(B)
    soft <- row_cosine(A, B, S)
    phi_strong <- row_cosine(A, B, strong)
    p_soft <- soft_permutation_p(A, B, S, soft, fb, n_perm)
    cov_a <- rowSums(A[, shared, drop = FALSE]^2) / rowSums(A^2)
    cov_b <- rowSums(B[, shared, drop = FALSE]^2) / rowSums(B^2)
    grid <- expand.grid(i = seq_along(pa), j = seq_along(pb))
    key <- paste(pa[grid$i], pb[grid$j])
    drivers <- rep(NA_character_, nrow(grid))
    show <- which(abs(soft[cbind(grid$i, grid$j)]) >= 0.5)
    for (r in show) drivers[r] <- soft_drivers(A[grid$i[r], ], B[grid$j[r], ], S, names_map)
    ia <- match(pa[grid$i], info$program_id)
    ib <- match(pb[grid$j], info$program_id)
    rows[[length(rows) + 1]] <- data.frame(
      comparison = name,
      program_a = info$label[ia], tier_a = info$tier[ia], kind_a = info$kind[ia],
      program_b = info$label[ib], tier_b = info$tier[ib], kind_b = info$kind[ib],
      link_tier = unname(pkg$tier[key]),
      phi = round(phi[cbind(grid$i, grid$j)], 3),
      phi_package = round(unname(pkg$phi[key]), 3),
      phi_soft = round(soft[cbind(grid$i, grid$j)], 3),
      p_soft = p_soft[cbind(grid$i, grid$j)],
      phi_strong = round(phi_strong[cbind(grid$i, grid$j)], 3),
      coverage_a = round(cov_a[grid$i], 3), coverage_b = round(cov_b[grid$j], 3),
      n_shared_traits = length(shared), n_union_traits = length(feats),
      soft_drivers = drivers,
      top_traits_a = info$top_traits[ia], top_traits_b = info$top_traits[ib],
      stringsAsFactors = FALSE
    )
  }
  return(do.call(rbind, rows))
}

summarise_phi <- function(tab) {
  valid <- tab$tier_a %in% c("high", "medium") & tab$tier_b %in% c("high", "medium")
  checked <- is.finite(tab$phi_package) & is.finite(tab$phi)
  log_msg("check: plain phi vs the package's phi_traits over ", sum(checked), " scored pairs, max |difference| ",
          signif(max(abs(tab$phi[checked] - tab$phi_package[checked]), 0), 3), " (should be about 0)")
  count <- function(v) sum(abs(v) >= report_phi, na.rm = TRUE)
  log_msg("high/medium x high/medium pairs with |phi| >= ", report_phi, ": plain ", count(tab$phi[valid]),
          ", soft ", count(tab$phi_soft[valid]), " (", count(tab$phi_soft[valid] * (tab$q_soft[valid] < 0.05)),
          " with q_soft < 0.05), strong ", count(tab$phi_strong[valid]), "; pairs with undefined plain phi: ",
          sum(valid & !is.finite(tab$phi)))
  full <- valid & tab$coverage_a >= 0.8 & tab$coverage_b >= 0.8 & is.finite(tab$phi) & abs(tab$phi) < 0.3
  log_msg("inflation check: of ", sum(full), " high/medium pairs whose traits the other fit mostly carries ",
          "(coverage >= 0.8 both) and plain |phi| < 0.3, ", count(tab$phi_soft[full]), " reach |phi_soft| >= ",
          report_phi, " and ", count(tab$phi_strong[full]), " |phi_strong| >= ", report_phi)
  new <- tab[(abs(tab$phi_soft) >= report_phi | abs(tab$phi_strong) >= report_phi) &
               !(abs(tab$phi) >= report_phi & is.finite(tab$phi)) & tab$q_soft < 0.05 &
               !is.na(tab$phi_soft), , drop = FALSE]
  new <- new[order(-abs(new$phi_soft)), , drop = FALSE]
  cols <- c("comparison", "program_a", "tier_a", "program_b", "tier_b", "phi", "phi_soft", "q_soft",
            "phi_strong", "coverage_a", "coverage_b", "soft_drivers")
  log_msg("pairs that reach |phi| >= ", report_phi, " only with coverage-aware phi (q_soft < 0.05):\n",
          paste(utils::capture.output(print(new[, cols], row.names = FALSE)), collapse = "\n"))
}

# --- snp -----------------------------------------------------------------------------
snp_evidence <- function(x, name, progs, info) {
  ids <- names(x$decompositions)
  bridges <- x$bridges
  locus_of <- lapply(stats::setNames(ids, ids), function(t) {
    si <- x$decompositions[[t]]$fit$snp_info
    return(stats::setNames(canonical_locus_ids(si$coloc_group_id, t, bridges), as.character(si$snp_id)))
  })
  claimed <- lapply(stats::setNames(ids, ids), function(t) {
    l <- progs[[t]]$loadings
    l <- l[l$high_confidence %in% TRUE, , drop = FALSE]
    return(lapply(split(as.character(l$snp_id), l$program_id), function(s) unique(stats::na.omit(locus_of[[t]][s]))))
  })
  candidates <- info[info$kind != "", , drop = FALSE]
  partners <- info[info$tier %in% c("high", "medium", "single_trait"), , drop = FALSE]
  if (nrow(candidates) == 0) {
    log_msg(name, ": no single_trait or co-anchor programs")
    return(NULL)
  }

  # The lookup of the candidates' SNPs in every other uploaded trait.
  decomps <- x$decompositions
  for (t in ids) {
    ex <- progs[[t]]
    ex$loadings <- ex$loadings[ex$loadings$program_id %in% candidates$program_id, , drop = FALSE]
    decomps[[t]]$extraction <- ex
  }
  lookup <- tryCatch(
    gpmapr:::.summary_stat_lookup(decomps, n_perm = n_perm, seed = seed, verbose = TRUE),
    error = function(e) {
      log_msg(name, ": lookup failed (", conditionMessage(e), ")")
      return(NULL)
    }
  )
  keys <- stats::setNames(x$run_info$keys, x$run_info$guids)
  if (!is.null(lookup) && nrow(lookup) > 0) {
    lookup$comparison <- name
    lookup$program <- info$label[match(lookup$program_id, info$program_id)]
    lookup$partner_trait <- unname(keys[lookup$partner_trait_id])
  }

  rows <- list()
  for (r in seq_len(nrow(candidates))) {
    cand <- candidates[r, ]
    t <- cand$trait_id
    for (u in setdiff(ids, t)) {
      universe <- intersect(unique(stats::na.omit(locus_of[[t]])), unique(stats::na.omit(locus_of[[u]])))
      mine <- intersect(claimed[[t]][[cand$program_id]], universe)
      lk <- if (!is.null(lookup) && nrow(lookup) > 0) {
        lookup[lookup$program_id == cand$program_id & lookup$partner_trait_id == u, , drop = FALSE]
      } else {
        NULL
      }
      for (q in partners$program_id[partners$trait_id == u]) {
        theirs <- intersect(claimed[[u]][[q]], universe)
        k <- length(intersect(mine, theirs))
        p <- if (k == 0) 1 else stats::phyper(k - 1, length(mine), length(universe) - length(mine),
                                               length(theirs), lower.tail = FALSE)
        iq <- match(q, info$program_id)
        rows[[length(rows) + 1]] <- data.frame(
          comparison = name, program = cand$label, kind = cand$kind, tier = cand$tier,
          top_traits = cand$top_traits,
          partner = info$label[iq], partner_tier = info$tier[iq], partner_top_traits = info$top_traits[iq],
          n_universe = length(universe), n_claimed = length(mine), n_claimed_partner = length(theirs),
          n_shared_loci = k, p_overlap = p,
          lookup_n = if (!is.null(lk) && nrow(lk) == 1) lk$n_snps else NA_integer_,
          lookup_score = if (!is.null(lk) && nrow(lk) == 1) round(lk$score, 2) else NA_real_,
          lookup_p = if (!is.null(lk) && nrow(lk) == 1) lk$p else NA_real_,
          lookup_q = if (!is.null(lk) && nrow(lk) == 1) lk$q else NA_real_,
          lookup_reason = if (!is.null(lk) && nrow(lk) == 1) lk$reason else NA_character_,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  return(list(pairs = do.call(rbind, rows), lookup = lookup))
}

# phi, phi_soft and q_soft of each SNP-evidence pair, from the phi table.
join_phi <- function(snp, phi_tab) {
  k1 <- paste(phi_tab$comparison, phi_tab$program_a, phi_tab$program_b)
  k2 <- paste(phi_tab$comparison, phi_tab$program_b, phi_tab$program_a)
  key <- paste(snp$comparison, snp$program, snp$partner)
  i <- ifelse(is.na(match(key, k1)), match(key, k2), match(key, k1))
  snp$phi <- phi_tab$phi[i]
  snp$phi_soft <- phi_tab$phi_soft[i]
  snp$q_soft <- phi_tab$q_soft[i]
  return(snp)
}

summarise_snp <- function(tab) {
  tab$q_overlap <- stats::p.adjust(tab$p_overlap, method = "BH")
  best <- do.call(rbind, lapply(split(tab, paste(tab$comparison, tab$program)), function(s) {
    s <- s[order(s$p_overlap, -s$n_shared_loci), , drop = FALSE]
    return(s[1, , drop = FALSE])
  }))
  cols <- c("comparison", "program", "kind", "partner", "partner_tier", "n_claimed", "n_claimed_partner",
            "n_shared_loci", "p_overlap", "q_overlap", "lookup_score", "lookup_q")
  if ("phi" %in% names(best)) cols <- c(cols, "phi", "phi_soft")
  log_msg("each single_trait / co-anchor program's best partner by shared loci:\n",
          paste(utils::capture.output(print(best[, cols], row.names = FALSE)), collapse = "\n"))
  lk <- unique(tab[is.finite(tab$lookup_p), c("comparison", "program", "kind", "lookup_n", "lookup_score",
                                               "lookup_p", "lookup_q")])
  log_msg("lookups run: ", nrow(lk), ", with q < 0.05: ", sum(lk$lookup_q < 0.05, na.rm = TRUE))
  return(tab)
}

# --- run -------------------------------------------------------------------------------
phi_all <- list()
snp_all <- list()
lookup_all <- list()
for (f in files) {
  name <- sub("\\.rds$", "", basename(f))
  log_msg("=== ", name)
  x <- readRDS(f)
  names_map <- trait_names(x)
  progs <- lapply(x$decompositions, all_programs)
  info <- program_info(x, progs, names_map)
  log_msg(nrow(info), " programs; single_trait or co-anchor: ",
          paste(info$label[info$kind != ""], " (", info$kind[info$kind != ""], ")", sep = "", collapse = ", "))
  set.seed(seed)
  phi_tab <- NULL
  if (mode %in% c("phi", "all")) {
    phi_tab <- tryCatch(phi_evidence(x, name, progs, info, names_map), error = function(e) {
      log_msg(name, ": phi evidence failed (", conditionMessage(e), ")")
      return(NULL)
    })
    phi_all[[name]] <- phi_tab
  }
  if (mode %in% c("snp", "all")) {
    res <- tryCatch(snp_evidence(x, name, progs, info), error = function(e) {
      log_msg(name, ": SNP evidence failed (", conditionMessage(e), ")")
      return(NULL)
    })
    if (!is.null(res)) {
      snp_all[[name]] <- res$pairs
      lookup_all[[name]] <- res$lookup
    }
  }
}

phi_tab <- NULL
if (length(phi_all) > 0) {
  phi_tab <- do.call(rbind, phi_all)
  phi_tab$q_soft <- NA_real_
  ok <- is.finite(phi_tab$p_soft)
  phi_tab$q_soft[ok] <- stats::p.adjust(phi_tab$p_soft[ok], method = "BH")
  rownames(phi_tab) <- NULL
  write_csv(phi_tab, "evidence_phi_pairs.csv")
  summarise_phi(phi_tab)
}
if (length(snp_all) > 0) {
  tab <- do.call(rbind, snp_all)
  if (!is.null(phi_tab)) tab <- join_phi(tab, phi_tab)
  tab <- summarise_snp(tab)
  rownames(tab) <- NULL
  write_csv(tab, "evidence_snp_pairs.csv")
  lk <- do.call(rbind, lookup_all)
  if (!is.null(lk) && nrow(lk) > 0) {
    rownames(lk) <- NULL
    write_csv(lk, "evidence_snp_lookup.csv")
  }
}
log_msg("all done")
