# Tests of the shared analysis settings file (vignettes/_ebmf_settings.yml) and
# the helpers that read it. They moved here from gpmapr with the vignettes.

# _ebmf_settings.yml lives in vignettes/, which R CMD check does not keep.
skip_if_no_settings_file <- function() {
  found <- tryCatch(nzchar(ebmf_settings_path()), error = function(e) return(FALSE))
  return(skip_if_not(found, "vignettes/_ebmf_settings.yml is not available"))
}

test_that("gpmap_settings defaults match the shared settings file", {
  skip_if_no_settings_file()
  s <- gpmap_settings()
  shared <- read_ebmf_settings()
  for (key in names(shared)) {
    expect_equal(s[[key]], shared[[key]], ignore_attr = TRUE, label = paste("gpmap_settings()$", key))
  }
})

test_that("gpmap_settings accepts a resolved settings file", {
  skip_if_no_settings_file()
  expect_equal(gpmap_settings(resolve_ebmf_settings())$ebmf_prior, "point_laplace")
})

test_that("resolve_ebmf_settings merges overrides over the shared file", {
  skip_if_no_settings_file()
  defaults <- read_ebmf_settings()
  expect_true(all(
    c("ebmf_prior", "ebmf_magnitude_threshold", "min_module_size",
      "similarity_q", "high_similarity_q", "high_connectedness",
      "min_effective_traits",
      "include_trans", "ebmf_missing_se", "high_similarity_z") %in% names(defaults)
  ))
  expect_equal(defaults$ebmf_missing_se, 1)
  expect_false(any(c("coherence_q", "coherence_n_perm", "strength_q",
                     "min_excess_similarity", "min_excess_connectedness") %in%
                     names(defaults)))

  resolved <- resolve_ebmf_settings(list(
    ebmf_magnitude_threshold = 0.75,
    target_trait_id = 1992,
    ebmf_prior = NULL
  ))
  expect_equal(resolved$ebmf_magnitude_threshold, 0.75)
  # run-specific params do not leak into the shared set
  expect_false("target_trait_id" %in% names(resolved))
  # NULL falls back to the shared value
  expect_equal(resolved$ebmf_prior, defaults$ebmf_prior)
  expect_equal(sort(names(resolved)), sort(names(defaults)))
})

test_that("ebmf_settings_signature is stable and order-independent", {
  skip_if_no_settings_file()
  a <- resolve_ebmf_settings()
  b <- a[rev(names(a))]
  expect_equal(ebmf_settings_signature(a), ebmf_settings_signature(b))
  changed <- a
  changed$ebmf_magnitude_threshold <- 0.9
  expect_false(identical(
    ebmf_settings_signature(a), ebmf_settings_signature(changed)
  ))
})

test_that("every key in the settings file is a gpmap_settings() key", {
  skip_if_no_settings_file()
  expect_true(all(names(read_ebmf_settings()) %in% names(gpmap_settings())))
})
