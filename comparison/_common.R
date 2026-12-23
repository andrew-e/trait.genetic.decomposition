# Shared by the comparison steps: load gpmapr and this package, read the
# settings, and name the output files. Sourced by 01-03 after they set
# `script_dir`.
repo_root <- normalizePath(file.path(script_dir, ".."))
setwd(repo_root)
suppressPackageStartupMessages({
  if (nzchar(Sys.getenv("GPMAPR_PATH"))) {
    pkgload::load_all(Sys.getenv("GPMAPR_PATH"), export_all = FALSE, quiet = TRUE)
  }
  pkgload::load_all(repo_root, export_all = FALSE, quiet = TRUE)
})

`%||%` <- function(a, b) if (is.null(a)) b else a  # base R has it from 4.4.0

config_path <- Sys.getenv("COMPARISON_CONFIG", file.path(repo_root, "comparison", "config.yml"))
cfg <- yaml::read_yaml(config_path)
resolve <- function(path) {
  path <- path.expand(path)
  if (!grepl("^/", path)) path <- file.path(repo_root, path)
  return(path)
}
out_dir <- resolve(cfg$output_dir)
external_dir <- resolve(cfg$external_dir)
bnmf_dir <- file.path(external_dir, "bnmf-clustering")
dir.create(file.path(out_dir, "fits"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "scores"), recursive = TRUE, showWarnings = FALSE)
inputs_path <- file.path(out_dir, "inputs.rds")
benchmarks_path <- file.path(out_dir, "benchmarks.rds")
fit_path <- function(arm, seed) file.path(out_dir, "fits", sprintf("%s_seed%d.rds", arm, seed))

log_msg <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", ..., "\n", sep = "")
}

arms <- lapply(cfg$arms, function(a) {
  a <- utils::modifyList(list(settings = list(), panel = NULL, seeds = cfg$seeds), a)
  a$seeds <- as.integer(unlist(a$seeds))
  return(a)
})
names(arms) <- vapply(arms, function(a) a$name, character(1))

# Trait ids of a named panel
panel_ids <- function(panel, inputs) {
  if (is.null(panel)) return(NULL)
  if (identical(panel, "suzuki37")) {
    tmap <- utils::read.csv(system.file("extdata", "suzuki2024", "trait_map.csv",
                                        package = "trait.genetic.decomposition"))
    ids <- as.character(tmap$gpmap_trait_id[!is.na(tmap$gpmap_trait_id) & tmap$match_type != "none"])
    return(intersect(ids, inputs$traits$trait_id))
  }
  stop("Unknown panel: ", panel)
}
