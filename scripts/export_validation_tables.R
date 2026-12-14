# Replication implementation. Effective settings are supplied by configs/.

options(encoding = "UTF-8", warn = 1)
if (.Platform$OS.type == "windows") try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE)
args <- commandArgs(trailingOnly = TRUE)
value <- function(flag, default) {
  k <- match(flag, args)
  if (is.na(k)) return(default)
  if (k == length(args)) stop("Missing value for ", flag)
  args[[k + 1L]]
}
extra_lib <- value("--library", Sys.getenv("BAPC_R_LIB", unset = ""))
if (nzchar(extra_lib)) .libPaths(unique(c(extra_lib, .libPaths())))
for (p in c("jsonlite", "ggplot2")) if (!requireNamespace(p, quietly = TRUE)) stop("Missing package: ", p)
this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
this <- normalizePath(this, winslash = "/", mustWork = TRUE)
root <- normalizePath(file.path(dirname(this), ".."), winslash = "/", mustWork = TRUE)
relative <- function(path) substring(normalizePath(path, winslash = "/", mustWork = TRUE), nchar(root) + 2L)
inside <- function(path) {
  resolved <- normalizePath(if (grepl("^[A-Za-z]:|^/", path)) path else file.path(root, path),
    winslash = "/", mustWork = TRUE)
  if (!startsWith(paste0(resolved, "/"), paste0(root, "/"))) stop("Path outside package: ", path)
  resolved
}
read <- function(path) read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8")
sources <- c(this)
checked_runs <- list()
read_run <- function(config_path, require_complete = TRUE) {
  config_path <- inside(config_path)
  cfg <- jsonlite::fromJSON(config_path)
  stopifnot(cfg$schema_version == 1L, grepl("^[A-Za-z0-9_-]+$", cfg$run_id))
  directory <- file.path(root, "run_outputs", cfg$run_id)
  status_path <- file.path(directory, "metadata/execution_status.json")
  sources <<- unique(c(sources, config_path))
  if (!file.exists(status_path)) {
    if (require_complete) stop("Missing completed run status: ", cfg$run_id)
    return(list(config = cfg, config_path = config_path, directory = directory, complete = FALSE))
  }
  status <- jsonlite::fromJSON(status_path)
  sources <<- unique(c(sources, status_path))
  if (!identical(status$status, "complete")) {
    if (require_complete) stop("Run is not complete: ", cfg$run_id)
    return(list(config = cfg, config_path = config_path, directory = directory, complete = FALSE))
  }
  executed_path <- file.path(directory, "metadata/executed_config.json")
  executed <- jsonlite::fromJSON(executed_path)
  if (!isTRUE(all.equal(cfg, executed, check.attributes = FALSE))) stop("Current config differs from completed run: ", cfg$run_id)
  fingerprint_path <- file.path(directory, "metadata/input_code_fingerprint.csv")
  fingerprints <- read(fingerprint_path)
  paths <- vapply(fingerprints$file, inside, character(1))
  current <- unname(tools::md5sum(paths))
  stopifnot(!anyNA(current), identical(as.character(fingerprints$md5), current))
  sources <<- unique(c(sources, executed_path, fingerprint_path))
  checked_runs[[cfg$run_id]] <<- list(status = "complete", source_fingerprint_matches = TRUE)
  list(config = cfg, config_path = config_path, directory = directory, complete = TRUE)
}
validation <- read_run(value("--config", "configs/validation_2016.json"))
origin <- as.integer(validation$config$history_end)
end <- as.integer(validation$config$projection_ceiling)
stopifnot(origin == 2016L, end == 2021L)
out <- file.path(validation$directory, "generated/validation")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source_csv <- function(run, filename) {
  path <- file.path(run$directory, "tables", filename)
  stopifnot(file.exists(path))
  sources <<- unique(c(sources, path))
  read(path)
}
m <- source_csv(validation, "mortality_scores_35_84.csv")
i <- source_csv(validation, "incidence_scores_35_84.csv")
annual <- source_csv(validation, "mortality_assessment_annual_35_84.csv")
groups <- source_csv(validation, "incidence_assessment_blocks_35_84.csv")
rule_order <- c("freeze", "cohort_continuation", "cohort_continuation_damped",
                "cohort_curvature", "apc_continuation", "autonomous")
labels <- c(freeze = "Frozen age profile", cohort_continuation = "CC constant tail",
            cohort_continuation_damped = "CC damped tail", cohort_curvature = "Cohort curvature",
            apc_continuation = "APC continuation", autonomous = "Autonomous BAPC")
stopifnot(all(m$rule %in% names(labels)), all(i$rule %in% names(labels)),
          all(m$trend %in% c("freeze", "continue")), all(m$n_years == 5L))
keys <- function(d, fields) do.call(paste, c(d[fields], sep = "|"))
assert_metrics <- function(score, details, fields, unit) {
  pieces <- split(details, keys(details, fields))
  stopifnot(!anyDuplicated(keys(score, fields)))
  for (n in seq_len(nrow(score))) {
    d <- pieces[[keys(score[n, , drop = FALSE], fields)]]
    stopifnot(!is.null(d), nrow(d) == if (unit == "annual") 5L else 10L,
              all(is.finite(d$prediction)), all(is.finite(d$observed)))
    mae <- mean(abs(d$prediction - d$observed))
    rmse <- sqrt(mean((d$prediction - d$observed)^2))
    expected <- c(mae, rmse, sum(d$prediction), sum(d$observed), 100 * (sum(d$prediction) / sum(d$observed) - 1))
    columns <- c(if (unit == "annual") c("MAE", "RMSE") else c("MAE_by_group", "RMSE_by_group"),
                 "predicted_total", "observed_total", "cumulative_bias_pct")
    stopifnot(max(abs(as.numeric(score[n, columns]) - expected)) < 1e-7)
  }
}
assert_metrics(m, annual, c("rule", "sex", "model", "trend"), "annual")
assert_metrics(i, groups, c("rule", "sex"), "group")
stopifnot(!anyDuplicated(keys(groups, c("rule", "sex", "age_group"))),
          identical(sort(unique(as.integer(groups$age_group))), seq.int(35L, 80L, by = 5L)))
number <- function(x, digits = 2L, signed = FALSE) {
  text <- formatC(x, format = "f", digits = digits, big.mark = "\\,", decimal.mark = ".")
  if (signed) text <- ifelse(x > 0, paste0("+", text), text)
  text
}
sex_label <- c(M = "Male", F = "Female")
ordered <- function(d, include_rule = TRUE) {
  if (include_rule) d[order(match(d$sex, c("M", "F")), match(d$rule, rule_order), match(d$trend %||% "freeze", c("freeze", "continue"))), , drop = FALSE]
  else d[order(match(d$sex, c("M", "F")), d$start_year, match(d$trend, c("continue", "freeze"))), , drop = FALSE]
}
`%||%` <- function(x, y) if (is.null(x)) y else x
artifacts <- character()
write_body <- function(filename, columns, header, rows_by_sex, notes) {
  lines <- c("% Generated by scripts/export_validation_tables.R; no fits or automatic ranking.",
    "\\begingroup", "\\footnotesize", "\\renewcommand{\\arraystretch}{1.05}",
    "\\setlength{\\tabcolsep}{3.5pt}", paste0("\\begin{tabular}{", columns, "}"),
    "\\toprule", paste0(header, " \\\\"), "\\midrule")
  for (sx in c("M", "F")) {
    if (sx == "F") lines <- c(lines, "\\midrule")
    lines <- c(lines, paste0("\\multicolumn{", nchar(columns), "}{l}{\\textit{", sex_label[[sx]], "}} \\\\"), rows_by_sex[[sx]])
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\par\\smallskip",
    paste0("\\parbox{0.98\\linewidth}{\\scriptsize\\textit{Notes:} ", notes, "}"), "\\endgroup")
  path <- file.path(out, filename)
  writeLines(lines, path, useBytes = TRUE)
  artifacts <<- c(artifacts, path)
}
observed_summary <- function(d) {
  v <- unique(d[c("sex", "observed_total")])
  stopifnot(nrow(v) == 2L, !anyDuplicated(v$sex))
  paste(paste0(sex_label[v$sex], ": ", number(v$observed_total, 0L)), collapse = "; ")
}
m <- ordered(m)
rows <- lapply(c("M", "F"), function(sx) {
  d <- m[m$sex == sx, ]
  paste0(unname(labels[d$rule]), " & ", ifelse(d$trend == "freeze", "F", "C"), " & ",
    number(d$MAE), " & ", number(d$RMSE), " & ", number(d$cumulative_bias_pct, signed = TRUE),
    " & ", number(d$predicted_total, 0L), " \\\\")
}); names(rows) <- c("M", "F")
write_body("tab_temporal_validation_mortality.tex", "llrrrr",
  "Prevalence rule/model & $\\kappa$ & MAE & RMSE & Bias (\\%) & Pred. total", rows,
  paste0("Train through 2016; test 2017--2021; ages 35--84. MAE (mean absolute error) and RMSE (root mean square error) use annual death counts over five years per sex; totals sum those five years. Observed totals: ",
    observed_summary(m), ". $\\kappa$: F = frozen, C = continued residual mortality trend. Bias is 100 times (predicted/observed total minus 1). Totals are rounded for display; metrics use unrounded values. Pred. total denotes predicted five-year deaths. CC, cohort continuation; APC, age--period--cohort; BAPC, Bayesian age--period--cohort."))
write.csv(m, file.path(out, "tab_temporal_validation_mortality.csv"), row.names = FALSE, fileEncoding = "UTF-8")
artifacts <- c(artifacts, file.path(out, "tab_temporal_validation_mortality.csv"))

main <- m[(m$rule %in% c("freeze","cohort_continuation") & m$trend=="freeze") |
            (m$rule=="autonomous" & m$trend=="continue"),]
stopifnot(nrow(main)==6L)
rows <- lapply(c("M","F"),function(sx) {
  d <- main[main$sex==sx,]
  paste0(unname(labels[d$rule])," & ",number(d$RMSE)," & ",
    number(d$cumulative_bias_pct,signed=TRUE)," \\\\")
});names(rows)<-c("M","F")
write_body("tab_temporal_validation_main.tex","lrr","Reference/model & RMSE & Bias (\\%)",rows,
  "Train 1998--2016; test 2017--2021; lung-cancer deaths at ages 35--84. RMSE (root mean square error) uses five annual totals per sex. Bias compares predicted and observed five-year totals. CC denotes cohort continuation. SBAPC (sequential Bayesian age--period--cohort) rows freeze the residual mortality trend; autonomous BAPC (Bayesian age--period--cohort) continues its trend. Current external inputs and population are used; this is not a source-vintage reconstruction.")
write.csv(main,file.path(out,"tab_temporal_validation_main.csv"),row.names=FALSE,fileEncoding="UTF-8")
artifacts<-c(artifacts,file.path(out,"tab_temporal_validation_main.csv"))
i <- i[order(match(i$sex, c("M", "F")), match(i$rule, rule_order)), ]
rows <- lapply(c("M", "F"), function(sx) {
  d <- i[i$sex == sx, ]
  paste0(unname(labels[d$rule]), " & ", number(d$MAE_by_group), " & ", number(d$RMSE_by_group),
    " & ", number(d$cumulative_bias_pct, signed = TRUE), " & ", number(d$predicted_total, 0L), " \\\\")
}); names(rows) <- c("M", "F")
write_body("tab_temporal_validation_incidence.tex", "lrrrr",
  "Prevalence rule & MAE$_g$ & RMSE$_g$ & Bias (\\%) & Pred. total", rows,
  paste0("Test 2017--2021; closed age groups 35--39,...,80--84. Each sex/rule has 10 observations: one five-year case total per age group, not five independently observed annual series. MAE$_g$ and RMSE$_g$ denote mean absolute error and root mean square error in those block-level group counts; $g$ indexes age group; totals sum all 10 groups. Observed totals: ",
    observed_summary(i), ". The open 85+ group is excluded. Training incidence was reconstructed using only registry blocks closed by 2016. Pred. total denotes predicted five-year cases. CC denotes cohort continuation; APC denotes age--period--cohort. Metrics use unrounded values."))
write.csv(i, file.path(out, "tab_temporal_validation_incidence.csv"), row.names = FALSE, fileEncoding = "UTF-8")
artifacts <- c(artifacts, file.path(out, "tab_temporal_validation_incidence.csv"))

short <- read_run(value("--short-config", "configs/mortality_window_1998.json"), require_complete = FALSE)
long <- read_run(value("--long-config", "configs/mortality_window_1952.json"), require_complete = FALSE)
window_status <- "pending_until_both_window_runs_complete"
if (short$complete && long$complete) {
  sw <- source_csv(short, "mortality_scores_35_84.csv")
  lw <- source_csv(long, "mortality_scores_35_84.csv")
  sa <- source_csv(short, "mortality_assessment_annual_35_84.csv")
  la <- source_csv(long, "mortality_assessment_annual_35_84.csv")
  stopifnot(short$config$history_start == 1998L, long$config$history_start == 1952L,
    short$config$history_end == origin, long$config$history_end == origin,
    short$config$projection_ceiling == end, long$config$projection_ceiling == end,
    all(sw$n_years == 5L), all(lw$n_years == 5L))
  assert_metrics(sw, sa, c("rule", "sex", "model", "trend", "start_year"), "annual")
  assert_metrics(lw, la, c("rule", "sex", "model", "trend", "start_year"), "annual")
  w <- ordered(rbind(sw, lw), include_rule = FALSE)
  rows <- lapply(c("M", "F"), function(sx) {
    d <- w[w$sex == sx, ]
    paste0(d$start_year, "--2016 & ", ifelse(d$trend == "freeze", "F", "C"), " & ",
      number(d$MAE), " & ", number(d$RMSE), " & ", number(d$cumulative_bias_pct, signed = TRUE),
      " & ", number(d$predicted_total, 0L), " \\\\")
  }); names(rows) <- c("M", "F")
  write_body("tab_temporal_validation_mortality_windows.tex", "llrrrr",
    "Mortality training window & $\\kappa$ & MAE & RMSE & Bias (\\%) & Pred. total", rows,
    paste0("APC denotes age--period--cohort. Autonomous mortality models only; no prevalence/incidence offsets. Both windows predict 2017--2021 and are assessed on five annual grouped-death totals at ages 35--84 per sex, with the same priors and supplied population. Observed totals: ",
      observed_summary(w), ". $\\kappa$: C = continued (primary autonomous convention), F = frozen sensitivity. Earlier ICD harmonisation and imputed 1973/2011 remain source limitations; this is not a source-vintage reconstruction. MAE, mean absolute error; RMSE, root mean square error; Pred. total, predicted five-year deaths; ICD, International Classification of Diseases."))
  write.csv(w, file.path(out, "tab_temporal_validation_mortality_windows.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  artifacts <- c(artifacts, file.path(out, "tab_temporal_validation_mortality_windows.csv"))
  window_status <- "exported_from_two_complete_runs"
} else if (file.exists(file.path(out, "tab_temporal_validation_mortality_windows.tex"))) {
  stop("A previous window table exists, but both configured window runs are not complete; refusing a stale export.")
}

plot_data <- annual[annual$model == "informed" & annual$trend == "freeze", ]
stopifnot(all(plot_data$rule %in% rule_order[1:5]))
plot_data$reference <- factor(unname(labels[plot_data$rule]), levels = unname(labels[rule_order[1:5]]))
plot_data$sex <- factor(plot_data$sex, levels = c("M", "F"))
observed <- unique(plot_data[c("sex", "period", "observed")])
hold <- plot_data[plot_data$rule == "cohort_continuation", c("sex", "period", "prediction")]
damped <- plot_data[plot_data$rule == "cohort_continuation_damped", c("sex", "period", "prediction")]
overlap <- merge(hold, damped, by = c("sex", "period"), suffixes = c(".constant", ".damped"))
stopifnot(nrow(overlap) == 10L)
cc_max_difference <- max(abs(overlap$prediction.constant - overlap$prediction.damped))
cc_coincide <- cc_max_difference < 1e-8
overlap_note <- if (cc_coincide) "CC constant tail and CC damped tail coincide over 2017-2021." else
  "CC constant tail and CC damped tail are shown separately; they do not coincide in these outputs."
caption <- paste("Points: observed grouped deaths summed over ages 35-84. Lines: full-chain projections with the residual mortality trend frozen.",
  overlap_note, "Fits use data through 2016 and current external inputs/population; not a source-vintage reconstruction.", sep = "\n")
colours <- c("Frozen age profile" = "#0072B2", "CC constant tail" = "#009E73",
  "CC damped tail" = "#E69F00", "Cohort curvature" = "#CC79A7", "APC continuation" = "#D55E00")
linetypes <- c("Frozen age profile" = "solid", "CC constant tail" = "longdash",
  "CC damped tail" = "dotted", "Cohort curvature" = "dotdash", "APC continuation" = "twodash")
g <- ggplot2::ggplot(plot_data, ggplot2::aes(period, prediction, colour = reference, linetype = reference)) +
  ggplot2::geom_line(linewidth = 0.75) +
  ggplot2::geom_point(data = observed, ggplot2::aes(period, observed), inherit.aes = FALSE,
    colour = "black", shape = 16, size = 1.9) +
  ggplot2::facet_wrap(~sex, scales = "free_y", labeller = ggplot2::as_labeller(c(M = "Male", F = "Female"))) +
  ggplot2::scale_colour_manual(values = colours, drop = FALSE) +
  ggplot2::scale_linetype_manual(values = linetypes, drop = FALSE) +
  ggplot2::scale_x_continuous(breaks = seq.int(origin + 1L, end)) +
  ggplot2::labs(x = "Year", y = "Lung cancer deaths, ages 35-84", colour = "Prevalence rule", linetype = "Prevalence rule", caption = caption) +
  ggplot2::theme_bw(base_size = 10, base_family = "sans") +
  ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_blank(),
    legend.key.width = grid::unit(1.0, "cm"), legend.text = ggplot2::element_text(size = 9),
    plot.caption = ggplot2::element_text(hjust = 0, size = 8.4, lineheight = 1.1),
    panel.grid.minor = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold")) +
  ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
    linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE))
for (extension in c("png", "pdf")) {
  path <- file.path(out, paste0("fig_temporal_validation.", extension))
  device <- if (extension == "pdf") {if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf} else "png"
  ggplot2::ggsave(path, g, width = 9, height = 5.4, dpi = 200, device = device, bg = "white")
  artifacts <- c(artifacts, path)
}
writeLines(caption, file.path(out, "fig_temporal_validation_caption.txt"), useBytes = TRUE)
artifacts <- c(artifacts, file.path(out, "fig_temporal_validation_caption.txt"))
metadata_dir <- file.path(validation$directory, "metadata")
sources <- sort(unique(sources))
source_manifest <- data.frame(file = vapply(sources, relative, character(1)), md5 = unname(tools::md5sum(sources)))
write.csv(source_manifest, file.path(metadata_dir, "validation_export_sources.csv"), row.names = FALSE)
artifact_manifest <- data.frame(artifact = vapply(artifacts, relative, character(1)),
  generator = relative(this), configuration = relative(validation$config_path),
  validation_run_id = validation$config$run_id, md5 = unname(tools::md5sum(artifacts)))
write.csv(artifact_manifest, file.path(metadata_dir, "validation_export_artifacts.csv"), row.names = FALSE)
jsonlite::write_json(list(status = "complete", exporter = relative(this), exporter_md5 = unname(tools::md5sum(this)),
  configuration = relative(validation$config_path), configuration_md5 = unname(tools::md5sum(validation$config_path)),
  generated_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), estimation_executed = FALSE,
  checked_completed_runs = checked_runs, mortality_n_annual_observations_per_sex = 5L,
  incidence_n_group_observations_per_sex = 10L, closed_ages = c(35L, 84L),
  window_comparison = window_status, automatic_winner_selection = FALSE,
  figure_CC_constant_damped_coincide = cc_coincide, figure_CC_max_abs_difference = cc_max_difference,
  R = R.version.string, ggplot2 = as.character(utils::packageVersion("ggplot2"))),
  file.path(metadata_dir, "validation_export_status.json"), auto_unbox = TRUE, pretty = TRUE)
cat("VALIDATION_TABLES_AND_FIGURE_EXPORTED_WITHOUT_ESTIMATION\n", window_status, "\n")
