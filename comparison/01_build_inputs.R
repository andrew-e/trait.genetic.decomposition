# Step 1 of the method comparison: the shared inputs and the benchmark matches.
#
#   Rscript comparison/01_build_inputs.R
#
# Reads the TDAC result named in comparison/config.yml, builds the
# colocalisation input from it and the summary-statistic input from the GPMap
# (and OpenGWAS), and matches the Suzuki and Smith benchmark variants to its
# loci. Needs the GPMap API, and OPENGWAS_JWT when sumstats$opengwas is true.
# API results are cached in <output_dir>/cache, so a stopped run resumes.
# Writes <output_dir>/inputs.rds and benchmarks.rds.
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "_common.R"))

log_msg("Reading ", cfg$result)
x <- readRDS(path.expand(cfg$result))
d <- if (inherits(x, "gpmap_decomposition")) {
  x
} else {
  keys <- x$run_info$keys
  i <- match(cfg$target, keys)
  if (is.na(i)) stop("No decomposition with key '", cfg$target, "' (keys: ", paste(keys, collapse = ", "), ")")
  x$decompositions[[i]]
}
inputs <- comparison_inputs(d)
log_msg("Colocalisation input: ", nrow(inputs$loci), " loci x ", nrow(inputs$traits), " traits")

log_msg("Summary-statistic input (OpenGWAS: ", isTRUE(cfg$sumstats$opengwas), ")")
inputs <- add_sumstats_input(
  inputs,
  opengwas = isTRUE(cfg$sumstats$opengwas),
  fill_zero = !isFALSE(cfg$sumstats$fill_zero),
  map_effect_allele = cfg$sumstats$map_effect_allele %||% "second",
  cache_dir = file.path(out_dir, "cache")
)
meta <- inputs$meta$sumstats
log_msg("Cells: ", paste(names(meta$cells), meta$cells, sep = " ", collapse = ", "),
        "; sign concordance with coloc: GPMap ", round(meta$sign_concordance_gpmap, 3),
        ", OpenGWAS ", round(meta$sign_concordance_opengwas, 3))
saveRDS(inputs, inputs_path)

benchmarks <- list()
suzuki <- benchmark_suzuki2024()
saved <- cfg$benchmarks$suzuki2024$saved_matches
if (!is.null(saved) && nzchar(saved)) {
  suzuki <- use_benchmark_matches(suzuki, utils::read.csv(path.expand(saved)))
} else {
  suzuki <- match_benchmark(suzuki, inputs, min_r2 = cfg$min_r2)
}
benchmarks$suzuki2024 <- suzuki
if (dir.exists(bnmf_dir)) {
  smith <- benchmark_smith2024(bnmf_dir, ancestry = cfg$benchmarks$smith2024$ancestry %||% "MultiAncestry")
  benchmarks$smith2024 <- match_benchmark(smith, inputs, min_r2 = cfg$min_r2)
} else {
  log_msg("No ", bnmf_dir, ": run comparison/setup_external.sh for the Smith et al. benchmark")
}
for (b in benchmarks) print(b)
saveRDS(benchmarks, benchmarks_path)
log_msg("Wrote ", inputs_path, " and ", benchmarks_path)
