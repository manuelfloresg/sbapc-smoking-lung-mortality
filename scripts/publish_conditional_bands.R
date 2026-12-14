# Publish completed conditional mortality intervals. No posterior sampling or fitting.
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
for (pkg in c("jsonlite", "digest")) if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg)
run_dir <- normalizePath(value("--run-dir", file.path(root, "run_outputs", "conditional_bands")),
                         winslash = "/", mustWork = TRUE)
cfg_file <- file.path(run_dir, "executed_config.json")
cfg <- jsonlite::fromJSON(cfg_file)
state <- jsonlite::fromJSON(file.path(run_dir, "execution_status.json"))
stopifnot(isTRUE(state$precision_pass), identical(state$status, "complete"),
          isFALSE(state$upstream_uncertainty_propagated), isFALSE(state$Poisson_observation_draws))
source(file.path(root, "code", "conditional_mortality.R"), encoding = "UTF-8")
source(file.path(root, "scripts", "render_conditional_bands.R"), encoding = "UTF-8")
existing_svg <- file.path(root, "output", "figures", "section5", "fig_uruguay_lung_mortality_by_sex.svg")
if (file.exists(existing_svg) && !requireNamespace("svglite", quietly = TRUE))
  stop("Install svglite before refreshing an existing SVG; stale interval displays are not retained.")
summary_file <- file.path(run_dir, "joint_annual_summaries.csv")
joint <- read.csv(summary_file, stringsAsFactors = FALSE)
stopifnot(all(c("cause", "sex", "period", "scenario", "point", "lower", "upper") %in% names(joint)))
key <- function(d) paste(d$cause, d$sex, as.integer(d$period), d$scenario, sep = "|")
stopifnot(!anyDuplicated(key(joint)))
generated <- file.path(run_dir, "generated")
dir.create(generated, recursive = TRUE, showWarnings = FALSE)

# Pair independent conditional sex draws before computing each cause total.
sex_totals <- list(); count <- 0L
causes <- sort(unique(joint$cause[joint$cause != "ALL"]))
for (cause in causes) {
  files <- list.files(file.path(run_dir, "draws"), pattern = paste0("^", cause, "_[MF][.]rds$"), full.names = TRUE)
  stopifnot(length(files) %in% 1:2)
  annual <- NULL; sexes <- character()
  for (file in files) {
    z <- readRDS(file)
    stopifnot(identical(z$cause, cause), z$sex %in% c("M", "F"), !z$sex %in% sexes)
    sexes <- c(sexes, z$sex)
    if (is.null(annual)) annual <- z$annual else {
      stopifnot(identical(dim(annual), dim(z$annual)), identical(dimnames(annual), dimnames(z$annual)))
      annual <- annual + z$annual
    }
    rm(z)
  }
  stopifnot((cause == "cervix" && identical(sexes, "F")) || setequal(sexes, c("M", "F")),
            dim(annual)[[2L]] == as.integer(cfg$draws))
  for (scenario in dimnames(annual)[[3L]]) for (year in dimnames(annual)[[1L]]) {
    points <- joint[joint$cause == cause & joint$sex %in% sexes &
                      joint$period == as.integer(year) & joint$scenario == scenario, "point"]
    stopifnot(length(points) == length(sexes))
    count <- count + 1L
    sex_totals[[count]] <- cbind(data.frame(cause = cause, sex = "T", period = as.integer(year), scenario),
      joint_interval_summary(annual[year, , scenario], sum(points), cfg))
  }
  rm(annual)
  invisible(gc())
}
keep <- setdiff(names(joint), c("old_lower", "old_upper"))
joint <- joint[, keep, drop = FALSE]
combined <- do.call(rbind, sex_totals)
stopifnot(setequal(names(combined), names(joint)))
combined <- combined[, names(joint), drop = FALSE]
joint <- rbind(joint, combined)
joint$sex[joint$sex == "B"] <- "T"
stopifnot(!anyDuplicated(key(joint)))
joint <- joint[order(joint$cause, joint$sex, joint$scenario, joint$period), , drop = FALSE]
gate <- joint$period <= cfg$publication_last_year
passing <- joint$relative_mean_MCSE <= cfg$max_relative_mean_MCSE &
  joint$max_endpoint_MC_halfwidth_fraction <= cfg$max_endpoint_MC_halfwidth_fraction
precision <- list(status = if (all(passing[gate])) "complete" else "precision_review_required",
  publication_last_year = cfg$publication_last_year, publication_rows = sum(gate),
  publication_max_relative_mean_MCSE = max(joint$relative_mean_MCSE[gate]),
  publication_max_endpoint_MC_halfwidth_fraction = max(joint$max_endpoint_MC_halfwidth_fraction[gate]),
  site_total_rows_added = nrow(combined), all_publication_rows_pass = all(passing[gate]),
  point_estimates_preserved = TRUE, model_refits = 0L, posterior_samples_generated = 0L)
write.csv(joint, file.path(generated, "joint_annual_summaries.csv"), row.names = FALSE)
jsonlite::write_json(precision, file.path(run_dir, "publication_status.json"), auto_unbox = TRUE, pretty = TRUE)
if (!isTRUE(precision$all_publication_rows_pass)) {
  write.csv(joint[gate & !passing, ], file.path(generated, "publication_precision_failures.csv"), row.names = FALSE)
  stop("Conditional site/sex-total precision needs review. No canonical outputs were changed.")
}

# Change only the primary mortality interval columns; all point means stay fixed.
table_file <- file.path(root, "output", "tables", "analysis", "all_sites_policy_projections.csv")
projection <- read.csv(table_file, stringsAsFactors = FALSE)
original_projection <- projection
selected <- which(projection$metric == "mortality" & projection$series == "M|I|P" & projection$period >= cfg$first_year)
table_keys <- paste(projection$cause_id[selected], projection$sex[selected], projection$period[selected], projection$scenario[selected], sep = "|")
at <- match(table_keys, key(joint))
stopifnot(!anyNA(at))
relative <- abs(projection$mean[selected] - joint$point[at]) / pmax(1, abs(projection$mean[selected]))
stopifnot(all(is.finite(relative)), max(relative) <= 1e-8)
projection$lwr[selected] <- joint$lower[at]
projection$upr[selected] <- joint$upper[at]
stopifnot(identical(projection$mean, original_projection$mean),
          identical(projection[, setdiff(names(projection), c("lwr", "upr"))],
                    original_projection[, setdiff(names(original_projection), c("lwr", "upr"))]))
unselected <- setdiff(seq_len(nrow(projection)), selected)
stopifnot(identical(projection[unselected, ], original_projection[unselected, ]))
precision$projection_interval_rows_updated <- length(selected)
precision$max_relative_existing_point_difference <- max(relative)

# The only changed manuscript display is the original lung ribbon figure.
rendered <- render_joint_bands(root, file.path(generated, "joint_annual_summaries.csv"),
                               file.path(generated, "section5"))

# Check every public provenance file before changing canonical outputs.
metadata <- c("executed_config.json", "execution_status.json", "publication_status.json",
              "dependency_fingerprint.json", "job_contracts.csv", "seeds.csv", "sampling_times.csv", "session_info.txt")
for (name in metadata) {
  from <- file.path(run_dir, name)
  stopifnot(file.exists(from))
  text <- readLines(from, warn = FALSE)
  if (any(grepl("[A-Za-z]:[/\\\\]|/Users/|/home/", text)))
    stop("Machine-specific path found in public metadata: ", name)
}
if (requireNamespace("svglite", quietly = TRUE))
  stopifnot(file.exists(file.path(generated, "section5", "fig_uruguay_lung_mortality_by_sex.svg")))
destinations <- character()
for (extension in c("pdf", "png", "svg")) {
  source_plot <- file.path(generated, "section5", paste0("fig_uruguay_lung_mortality_by_sex.", extension))
  if (!file.exists(source_plot)) next
  destination <- file.path(root, "output", "figures", "section5", basename(source_plot))
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(source_plot, destination, overwrite = TRUE))
  destinations <- c(destinations, destination)
}
plot_data <- file.path(generated, "section5", "fig_uruguay_lung_mortality_by_sex_data.csv")
destination_data <- file.path(root, "output", "supporting", "section5", basename(plot_data))
stopifnot(file.copy(plot_data, destination_data, overwrite = TRUE))
destinations <- c(destinations, destination_data)
table_dir <- file.path(root, "output", "tables", "conditional_bands")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
joint_destination <- file.path(table_dir, "joint_annual_summaries.csv")
write.csv(joint, joint_destination, row.names = FALSE)
write.csv(projection, table_file, row.names = FALSE)
destinations <- c(destinations, joint_destination, table_file)

# Public audit evidence contains hashes, relative filenames and numerical records.
provenance <- file.path(root, "output", "provenance", cfg$run_id)
dir.create(provenance, recursive = TRUE, showWarnings = FALSE)
for (name in metadata) {
  from <- file.path(run_dir, name)
  stopifnot(file.copy(from, file.path(provenance, name), overwrite = TRUE))
}
style_record <- file.path(generated, "section5", "joint_band_figure_provenance.json")
stopifnot(file.copy(style_record, file.path(provenance, basename(style_record)), overwrite = TRUE))
precision$publisher <- "scripts/publish_conditional_bands.R"
precision$source_run_id <- cfg$source_run_id
precision$run_id <- cfg$run_id
jsonlite::write_json(precision, file.path(provenance, "publication_checks.json"), auto_unbox = TRUE, pretty = TRUE)

relative_file <- function(path) substring(normalizePath(path, winslash = "/", mustWork = TRUE), nchar(root) + 2L)
generator <- "scripts/publish_conditional_bands.R"
manifest_rows <- data.frame(artifact = vapply(destinations, relative_file, character(1)), generator,
  generator_hash = paste0("md5:", unname(tools::md5sum(file.path(root, generator)))),
  config = "configs/conditional_bands.json", run_id = cfg$run_id, md5 = unname(tools::md5sum(destinations)))
manifest_file <- file.path(root, "output", "artifact_manifest.csv")
if (file.exists(manifest_file)) {
  prior <- read.csv(manifest_file, stringsAsFactors = FALSE)
  manifest_rows <- rbind(prior[!prior$artifact %in% manifest_rows$artifact, names(manifest_rows), drop = FALSE], manifest_rows)
}
write.csv(manifest_rows, manifest_file, row.names = FALSE)
assets_file <- file.path(root, "output", "manuscript_assets.csv")
assets <- read.csv(assets_file, stringsAsFactors = FALSE)
affected <- assets$package_file %in% vapply(destinations, relative_file, character(1))
assets$generator[affected] <- generator
assets$sha256[affected] <- vapply(file.path(root, assets$package_file[affected]),
                                function(file) digest::digest(readBin(file, "raw", n = file.info(file)$size), algo = "sha256", serialize = FALSE), character(1))
write.csv(assets, assets_file, row.names = FALSE)
jsonlite::write_json(precision, file.path(run_dir, "publication_status.json"), auto_unbox = TRUE, pretty = TRUE)
stopifnot(file.copy(file.path(run_dir, "publication_status.json"),
                    file.path(provenance, "publication_status.json"), overwrite = TRUE))
message("JOINT_CONDITIONAL_MORTALITY_PUBLISHED_LOCALLY; original point estimates preserved")
