# Regenerate the simulated test fixtures that gpmapr's tests read
# (gpmapr/tests/testthat/fixtures/simulated_trait_*.rds). gpmapr no longer
# carries the simulators, so the fixtures are written from here.
#
# Usage, from this repository's root:
#   Rscript data-raw/simulated_fixtures.R /path/to/gpmapr
#
# The calls and seeds match what gpmapr's tests used before the split, so the
# fixtures reproduce the objects those tests were written against.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript data-raw/simulated_fixtures.R /path/to/gpmapr")
}
fixture_dir <- file.path(args[[1]], "tests", "testthat", "fixtures")
if (!dir.exists(fixture_dir)) {
  stop("Not a gpmapr checkout (no tests/testthat/fixtures): ", args[[1]])
}
pkgload::load_all(".", quiet = TRUE)

pair <- simulate_trait_pair(seed = 1)
saveRDS(pair, file.path(fixture_dir, "simulated_trait_pair_seed1.rds"), version = 3, compress = "xz")

sim11 <- simulate_trait(
  n_coloc_groups = 40, K = 2, module_sizes = c(10, 10), n_background_snps = 20,
  n_traits_per_module = 4, n_background_traits = 12, log_se_sd = 0.5, seed = 11
)
saveRDS(sim11, file.path(fixture_dir, "simulated_trait_seed11.rds"), version = 3, compress = "xz")
message("Wrote the simulated fixtures to ", fixture_dir)
