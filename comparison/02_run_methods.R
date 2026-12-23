# Step 2 of the method comparison: run every arm at every seed.
#
#   Rscript comparison/02_run_methods.R              # all arms in config.yml
#   Rscript comparison/02_run_methods.R tdac_coloc   # named arms only
#
# One file per fit in <output_dir>/fits/<arm>_seed<k>.rds; a fit whose file
# exists is skipped, so a stopped run resumes. An arm that fails is logged and
# the others carry on.
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "_common.R"))

only <- commandArgs(trailingOnly = TRUE)
if (length(only) > 0) {
  unknown <- setdiff(only, names(arms))
  if (length(unknown) > 0) stop("Unknown arm(s): ", paste(unknown, collapse = ", "))
  arms <- arms[only]
}
inputs <- readRDS(inputs_path)

for (arm in arms) {
  panel <- panel_ids(arm$panel, inputs)
  for (seed in arm$seeds) {
    path <- fit_path(arm$name, seed)
    if (file.exists(path)) {
      log_msg("skip ", arm$name, " seed ", seed, " (exists)")
      next
    }
    log_msg("run ", arm$name, " seed ", seed)
    fit <- tryCatch(
      run_comparison_method(arm$method, inputs, input = arm$input, settings = arm$settings,
                            seed = seed, panel = panel, bnmf_dir = bnmf_dir,
                            cores = cfg$cores %||% 1L),
      error = function(e) {
        log_msg("FAILED ", arm$name, " seed ", seed, ": ", conditionMessage(e))
        return(NULL)
      }
    )
    if (is.null(fit)) next
    fit$arm <- arm$name
    fit$panel <- arm$panel
    saveRDS(fit, path)
    log_msg("done ", arm$name, " seed ", seed, ": ", ncol(fit$W), " programs, ", round(fit$seconds), " s")
  }
}
log_msg("All arms done")
