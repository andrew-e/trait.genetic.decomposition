# Step 3 of the method comparison: score every fit against every benchmark.
#
#   Rscript comparison/03_score.R
#
# Writes to <output_dir>/scores/: summary.csv (one row per fit and benchmark),
# enrichment.csv (program x cluster), profiles.csv (program x Suzuki cluster
# profile cosines) and stability.csv (pairs of seeds within an arm).
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "_common.R"))

benchmarks <- readRDS(benchmarks_path)
files <- list.files(file.path(out_dir, "fits"), pattern = "\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("No fits in ", file.path(out_dir, "fits"), ": run 02_run_methods.R first")
fits <- lapply(files, readRDS)
log_msg("Scoring ", length(fits), " fits against ", length(benchmarks), " benchmarks")

summary <- list()
enrichment <- list()
profiles <- list()
for (f in fits) {
  for (b in benchmarks) {
    s <- score_method_fit(f, b)
    tag <- data.frame(arm = f$arm, seed = f$seed, benchmark = b$name, stringsAsFactors = FALSE)
    summary[[length(summary) + 1]] <- cbind(arm = f$arm, panel = f$panel %||% "all", s$summary)
    if (nrow(s$enrichment) > 0) enrichment[[length(enrichment) + 1]] <- cbind(tag, s$enrichment)
    if (!is.null(s$profiles) && nrow(s$profiles) > 0) profiles[[length(profiles) + 1]] <- cbind(tag, s$profiles)
  }
}
by_arm <- split(fits, vapply(fits, function(f) f$arm, character(1)))
stability <- do.call(rbind, lapply(names(by_arm), function(a) {
  st <- stability_across_seeds(by_arm[[a]])
  if (is.null(st)) return(NULL)
  return(cbind(arm = a, st))
}))

write <- function(x, name) {
  if (is.null(x) || length(x) == 0) return(invisible(NULL))
  if (is.list(x) && !is.data.frame(x)) x <- do.call(rbind, x)
  utils::write.csv(x, file.path(out_dir, "scores", name), row.names = FALSE)
}
write(summary, "summary.csv")
write(enrichment, "enrichment.csv")
write(profiles, "profiles.csv")
write(stability, "stability.csv")
log_msg("Wrote the scores to ", file.path(out_dir, "scores"))
