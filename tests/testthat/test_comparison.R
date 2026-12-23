# The method-comparison framework on a small simulated trait: inputs, every
# method's standard output, scoring against the planted modules, and the API
# steps with stand-in functions.

comparison_fixture <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      sim <- simulate_trait(
        n_coloc_groups = 80, K = 3, module_sizes = c(15, 15, 15), n_background_snps = 35,
        n_traits_per_module = 5, n_background_traits = 25, effect_size = 6, noise_sd = 0.5,
        seed = 4
      )
      d <- gpmapr::decompose_trait(
        sim$trait_object,
        settings = gpmapr::gpmap_settings(similarity_n_perm = 200, n_rep = 0, n_perm = 400),
        proxies = FALSE, remove_duplicates = FALSE, annotate = FALSE, cores = 1, verbose = FALSE
      )
      inputs <- comparison_inputs(d)
      truth <- sim$ground_truth$module_memberships  # SNP names per planted module
      planted <- do.call(rbind, lapply(seq_along(truth), function(k) {
        data.frame(rsid = paste0("rs", truth[[k]]), snp_id = truth[[k]],
                   cluster = paste0("M", k), stringsAsFactors = FALSE)
      }))
      bench <- structure(list(
        name = "planted", type = "hard",
        variants = data.frame(rsid = planted$rsid, chr = "1", pos_b38 = NA_real_,
                              cluster = planted$cluster, weight = 1, stringsAsFactors = FALSE),
        profiles = NULL
      ), class = "tgd_benchmark")
      bench <- use_benchmark_matches(bench, planted)
      cache <<- list(sim = sim, d = d, inputs = inputs, bench = bench)
    }
    return(cache)
  }
})

test_that("comparison_inputs orients the colocalisation matrix on the target", {
  fx <- comparison_fixture()
  inp <- fx$inputs
  expect_s3_class(inp, "tgd_comparison_inputs")
  x <- fx$d$fit$x_matrix
  expect_equal(nrow(inp$loci), ncol(x))
  expect_equal(colnames(inp$matrices$coloc), rownames(fx$d$fit$ebmf_input))
  flip <- sign(x[inp$target$id, ])
  j <- colnames(inp$matrices$coloc)[1]
  expect_equal(unname(inp$matrices$coloc[, j]), unname(x[j, ] * flip))
  expect_output(print(inp), "loci x")
})

test_that("each generic method returns one row per locus and recovers planted modules", {
  fx <- comparison_fixture()
  for (m in c("kmeans", "hclust", "louvain", "tsvd")) {
    f <- run_comparison_method(m, fx$inputs, "coloc", settings = list(k = 3))
    expect_s3_class(f, "tgd_method_fit")
    expect_equal(rownames(f$membership), fx$inputs$loci$snp_id)
    expect_equal(dim(f$W), dim(f$membership))
    expect_equal(colnames(f$H), colnames(f$W))
    if (m != "tsvd") expect_true(all(rowSums(f$membership) <= 1))
    s <- score_method_fit(f, fx$bench)$summary
    expect_equal(s$clusters, 3)
    if (m %in% c("kmeans", "hclust")) expect_gte(s$clusters_recovered, 2)
  }
})

test_that("TDAC is scored from the stored fit, and a refit from the matrix matches it", {
  fx <- comparison_fixture()
  stored <- run_comparison_method("tdac", fx$inputs, "coloc")
  expect_false(stored$extra$refit)
  expect_true(all(stored$extra$tier %in% c("high", "medium")))
  refit <- run_comparison_method("tdac", fx$inputs, "coloc", settings = list(refit = TRUE))
  expect_true(refit$extra$refit)
  expect_equal(ncol(refit$W), ncol(stored$W))
  expect_equal(unname(colSums(refit$membership)), unname(colSums(stored$membership)))
  s <- score_method_fit(stored, fx$bench)$summary
  expect_gte(s$clusters_recovered, 2)
})

test_that("add_sumstats_input fills the grid from the GPMap and orients it", {
  fx <- comparison_fixture()
  inp <- fx$inputs
  set.seed(1)
  raw <- t(fx$d$fit$x_matrix[colnames(inp$matrices$coloc), , drop = FALSE])
  noise <- matrix(stats::rnorm(length(raw)), nrow(raw), dimnames = dimnames(raw))
  full <- ifelse(is.na(raw), noise, raw)
  # every trait has a GPMap study id here
  inp$traits$study_id <- paste0("s", seq_len(nrow(inp$traits)))
  fake_gpmap <- function(variant_ids, study_ids) {
    i <- match(as.character(variant_ids), as.character(inp$loci$variant_id))
    j <- match(study_ids, inp$traits$study_id)
    g <- expand.grid(i = i, j = j)
    g <- g[-seq(1, nrow(g), by = 7), ]  # leave some cells to fill
    return(data.frame(variant_id = inp$loci$variant_id[g$i], study_id = inp$traits$study_id[g$j],
                      beta = full[cbind(g$i, g$j)], se = 1))
  }
  out <- add_sumstats_input(inp, gpmap_fn = fake_gpmap, chunk_variants = 30, chunk_studies = 20,
                            verbose = FALSE)
  z <- out$matrices$sumstats
  expect_equal(dim(z), dim(inp$matrices$coloc))
  expect_false(anyNA(z))
  meta <- out$meta$sumstats
  expect_gt(meta$cells[["gpmap"]], 0)
  expect_equal(unname(meta$cells[["total"]]), length(z))
  observed <- !is.na(inp$matrices$coloc) & meta$source == "gpmap"
  expect_equal(z[observed], inp$matrices$coloc[observed])
  expect_equal(meta$sign_concordance_gpmap, 1)
})

test_that("OpenGWAS z-scores are aligned on the map's allele", {
  fx <- comparison_fixture()
  inp <- fx$inputs
  inp$loci$rsid <- paste0("rs", seq_len(nrow(inp$loci)))
  inp$loci$display_snp <- paste0("1:", seq_len(nrow(inp$loci)), " A/G")
  inp$traits$study <- paste0("ebi-a-", seq_len(nrow(inp$traits)))
  inp$traits$study_id <- NA
  coloc <- inp$matrices$coloc
  raw <- coloc * ifelse(inp$loci$z_target < 0, -1, 1)
  fake_opengwas <- function(rsids, study) {
    j <- match(study, inp$traits$study)
    i <- match(rsids, inp$loci$rsid)
    v <- raw[i, j]
    keep <- !is.na(v)
    flip <- seq_along(i)[keep] %% 2 == 0
    # half reported on the other allele
    return(data.frame(rsid = rsids[keep], ea = ifelse(flip, "A", "G"), nea = ifelse(flip, "G", "A"),
                      beta = ifelse(flip, -v[keep], v[keep]), se = 1))
  }
  out <- add_sumstats_input(inp, opengwas = TRUE, fill_zero = FALSE, gpmap_fn = function(...) NULL,
                            opengwas_fn = fake_opengwas, verbose = FALSE)
  z <- out$matrices$sumstats
  ok <- !is.na(coloc)
  expect_equal(z[ok], coloc[ok])
  expect_equal(out$meta$sumstats$sign_concordance_opengwas, 1)
})

test_that("match_benchmark matches exact variants and LD proxies", {
  fx <- comparison_fixture()
  inp <- fx$inputs
  loci <- inp$loci$variant_id[1:3]
  bench <- structure(list(
    name = "toy", type = "soft",
    variants = data.frame(rsid = c("rsA", "rsB", "rsC", "rsB"), chr = "1", pos_b38 = 1:4,
                          cluster = c("x", "x", "y", "y"), weight = 1),
    profiles = NULL
  ), class = "tgd_benchmark")
  fake_variants <- function(variants, expand) {
    return(list(variants = data.frame(rsid = c("rsA", "rsB", "rsC"),
                                      id = c(loci[1], "900001", "900002"))))
  }
  fake_ld <- function(variant_ids) {
    return(list(lds = data.frame(lead_variant_id = c("900001", loci[3]),
                                 proxy_variant_id = c(loci[2], "900002"),
                                 r = c(0.95, -0.7))))
  }
  out <- match_benchmark(bench, inp, variants_fn = fake_variants, ld_proxies_fn = fake_ld)
  m <- out$matches
  expect_equal(m$snp_id[m$rsid == "rsA"], inp$loci$snp_id[1])
  expect_equal(unique(m$snp_id[m$rsid == "rsB"]), inp$loci$snp_id[2])
  expect_true(is.na(m$snp_id[m$rsid == "rsC"]))  # r^2 = 0.49 < 0.8
  expect_output(print(out), "matched to loci")
})

test_that("scoring counts loci recovered in more than one cluster", {
  fx <- comparison_fixture()
  bench <- fx$bench
  # put the first five loci of M1 also in M2
  extra <- bench$matches[bench$matches$cluster == "M1", ][1:5, ]
  extra$cluster <- "M2"
  bench$matches <- rbind(bench$matches, extra)
  bench$variants <- rbind(bench$variants, extra[, names(bench$variants)])
  hard <- run_comparison_method("kmeans", fx$inputs, "coloc", settings = list(k = 3))
  s <- score_method_fit(hard, bench)$summary
  expect_equal(s$multi_cluster_loci, 5)
  expect_equal(s$multi_cluster_recall, 0)
})

test_that("stability_across_seeds compares refits", {
  fx <- comparison_fixture()
  fits <- lapply(1:2, function(s) run_comparison_method("kmeans", fx$inputs, "coloc",
                                                         settings = list(k = 3), seed = s))
  st <- stability_across_seeds(fits)
  expect_equal(nrow(st), 1)
  expect_gt(st$profile_match, 0.9)
})

test_that("GFA runs on a summary-statistic input", {
  skip_if_not_installed("GFA")
  fx <- comparison_fixture()
  inp <- fx$inputs
  set.seed(2)
  z <- inp$matrices$coloc
  z[is.na(z)] <- stats::rnorm(sum(is.na(z)))
  inp$matrices$sumstats <- z
  inp$traits$sample_size <- 1e5
  expect_error(run_comparison_method("gfa", inp, "coloc"), "summary statistics only")
  f <- run_comparison_method("gfa", inp, "sumstats")
  expect_s3_class(f, "tgd_method_fit")
  expect_gt(ncol(f$W), 0)
  expect_equal(rownames(f$membership), inp$loci$snp_id)
})

test_that("bNMF runs through the bnmf-clustering pipeline functions", {
  dir <- Sys.getenv("BNMF_CLUSTERING_DIR")
  skip_if(!nzchar(dir) || !dir.exists(dir), "BNMF_CLUSTERING_DIR is not set")
  fx <- comparison_fixture()
  inp <- fx$inputs
  inp$traits$sample_size <- 1e5
  f <- run_comparison_method("bnmf", inp, "coloc", settings = list(n_reps = 3), bnmf_dir = dir)
  expect_s3_class(f, "tgd_method_fit")
  expect_gt(ncol(f$W), 0)
  expect_true(all(rownames(f$H) %in% colnames(inp$matrices$coloc)))
  s <- score_method_fit(f, fx$bench)$summary
  expect_gte(s$clusters_recovered, 1)
})
