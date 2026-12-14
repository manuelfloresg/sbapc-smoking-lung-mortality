# Aggregate joint mortality draws; no model fitting or new simulation datasets.
options(encoding = "UTF-8", warn = 1)
args <- commandArgs(trailingOnly = TRUE)
this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
root <- normalizePath(file.path(dirname(this), ".."), winslash = "/", mustWork = TRUE)
value <- function(flag, default = NULL) {
  at <- match(flag, args)
  if (is.na(at)) return(default)
  if (at == length(args)) stop("Missing value for ", flag)
  args[[at + 1L]]
}
lib <- Sys.getenv("BAPC_R_LIB", unset = "")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
stopifnot(requireNamespace("jsonlite", quietly = TRUE), requireNamespace("INLA", quietly = TRUE))
config <- normalizePath(value("--config", file.path(root, "configs/conditional_bands.json")), winslash = "/", mustWork = TRUE)
cfg <- jsonlite::fromJSON(config)
out <- value("--output-dir", file.path(root, "run_outputs", cfg$run_id))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/", mustWork = TRUE)
source_file <- file.path(root, "code/conditional_mortality.R")
source(source_file, encoding = "UTF-8")
source_cache <- value("--source-cache", file.path(root, "run_outputs", cfg$source_run_id, "cache/application_results.rds"))
stopifnot(file.exists(source_cache))
dependencies <- list(config_md5 = unname(tools::md5sum(config)),
  sampler_md5 = unname(tools::md5sum(source_file)),
  entry_md5 = unname(tools::md5sum(this)), source_cache_md5 = unname(tools::md5sum(source_cache)))
fingerprint_file <- file.path(out, "dependency_fingerprint.json")
if (file.exists(fingerprint_file)) {
  previous <- jsonlite::fromJSON(fingerprint_file)
  if (!identical(previous, dependencies)) stop("Dependencies changed. Use a new output directory/run ID.")
} else {
  if (file.exists(file.path(out, "job_contracts.csv"))) stop("Prepared jobs lack a dependency fingerprint. Use a new output directory.")
  jsonlite::write_json(dependencies, fingerprint_file, auto_unbox = TRUE, pretty = TRUE)
}
jsonlite::write_json(cfg, file.path(out, "executed_config.json"), auto_unbox = TRUE, pretty = TRUE)
if (!file.exists(file.path(out, "job_contracts.csv"))) {
  prepare_joint_mortality_jobs(source_cache, out, cfg)
}
if ("--prepare-only" %in% args) quit("no", status = 0L)
if (!"--aggregate-only" %in% args) {
  jobs <- list.files(file.path(out, "jobs"), pattern = "[.]rds$", full.names = TRUE)
  completed <- list.files(file.path(out, "draws"), pattern = "[.]rds$", full.names = FALSE)
  jobs <- jobs[!basename(jobs) %in% completed]
  if (length(jobs)) {
    workers <- min(as.integer(value("--workers", cfg$workers)), length(jobs))
    cluster <- parallel::makePSOCKcluster(workers)
    parallel::clusterExport(cluster, c("lib", "source_file", "cfg", "out"), envir = environment())
    parallel::clusterEvalQ(cluster, {
      if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
      stopifnot(requireNamespace("INLA", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
      source(source_file, encoding = "UTF-8")
      NULL
    })
    result <- tryCatch(parallel::parLapplyLB(cluster, jobs, function(job) sample_joint_mortality_job(job, out, cfg)),
      finally = parallel::stopCluster(cluster))
    print(result)
  }
}
aggregate_joint_mortality(out, cfg)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
message("JOINT_CONDITIONAL_MORTALITY_COMPLETE; no model refits or upstream propagation")
