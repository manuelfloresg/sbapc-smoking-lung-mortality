# Replication implementation. Effective settings are supplied by configs/.

args <- commandArgs(trailingOnly = TRUE)
this <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])
root <- normalizePath(file.path(dirname(this), ".."), winslash = "/", mustWork = TRUE)
source(file.path(root, "scripts/_bootstrap.R"), encoding = "UTF-8")
config <- if (length(args)) normalizePath(args[[1]], winslash = "/", mustWork = TRUE) else
  file.path(root, "configs/mortality_window_1952.json")
run <- configure_analysis_run(root, config)
fingerprint <- begin_run_record(run)
origin <- as.integer(run$config$history_end)
end <- as.integer(run$config$projection_ceiling)
start <- as.integer(run$config$history_start)
stopifnot(start %in% c(1952L, 1998L), origin == 2016L, end == 2021L,
  !USE_WEIGHTED_COHORT, !EDGE_WEIGHTING_ON, !BT_ENABLE,
  MORT_TREND_DEGREE == 1, COHORT_FC_METHOD == "freeze",
  MORT_BAPC_TREND_SCENARIO == "continue",
  length(MORT_PERIOD_SHOCK_YEARS) == 0, length(MORT_DOWNWEIGHT_YEARS_F) == 0)
tables <- file.path(run$run_dir, "tables")
cache_dir <- file.path(run$run_dir, "cache")
dir.create(tables, showWarnings = FALSE)
dir.create(cache_dir, showWarnings = FALSE)
options(error = function() {
  try(jsonlite::write_json(list(status = "failed", message = geterrmessage()),
    file.path(run$run_dir, "metadata/execution_status.json"), auto_unbox = TRUE, pretty = TRUE), silent = TRUE)
  q("no", status = 1L)
})

.inla_dump_on_error <- function(tag, error) {
  safe <- gsub("[^A-Za-z0-9_-]", "_", tag)
  failure_dir <- file.path(run$run_dir, "metadata", paste0("failure_", safe))
  try({
    dir.create(failure_dir, showWarnings = FALSE)
    writeLines(c(conditionMessage(error), paste("temporary_directory:", run$tmp), capture.output(sys.calls())),
      file.path(failure_dir, "message_and_calls.txt"))
    logs <- list.files(run$tmp, pattern = "(log|stderr|stdout|\\.err$)", recursive = TRUE,
      full.names = TRUE, ignore.case = TRUE)
    logs <- logs[file.info(logs)$isdir %in% FALSE]
    for (i in seq_along(logs)) file.copy(logs[[i]], file.path(failure_dir, paste0(i, "_", basename(logs[[i]]))))
  }, silent = TRUE)
  stop(sprintf("[%s] %s", tag, conditionMessage(error)), call. = FALSE)
}
cause <- dplyr::filter(causes, cause_id == "lung")
stopifnot(nrow(cause) == 1L)
history <- load_mortality_by_cause(run$paths$mortality, cause$mort_regex[[1]], pop_all, cause_id = "lung") |>
  dplyr::filter(period >= start, period <= origin, age >= 35, age <= 89) |>
  dplyr::select(sex, age, period, deaths, exposure, cohort) |>
  dplyr::arrange(sex, period, age)
population <- pop_all |>
  dplyr::filter(period >= start, period <= end, age >= 35, age <= 89) |>
  dplyr::select(sex, age, period, exposure)
stopifnot(min(history$period) == start, max(history$period) == origin,
  !anyNA(history), !anyDuplicated(history[c("sex", "age", "period")]),
  all(is.finite(population$exposure) & population$exposure > 0),
  !anyDuplicated(population[c("sex", "age", "period")]))
predictions <- list(); metadata <- list(); coefficients <- list()
for (sx in c("M", "F")) {
  hist <- dplyr::filter(history, sex == sx)
  future <- population |> dplyr::filter(sex == sx, period > origin) |>
    dplyr::mutate(deaths = NA_real_, cohort = period - age)
  lev_age <- sort(unique(hist$age)); lev_per <- sort(unique(hist$period))
  lev_coh <- sort(unique(hist$cohort)); mu_perM <- mean(hist$period)
  Xconstr_per_M <- make_slope_constr(lev_per, mu_perM)
  df_bapc <- dplyr::bind_rows(hist, future) |>
    dplyr::mutate(age_id = match(age, lev_age),
      period_id = match(pmin(period, max(lev_per)), lev_per),
      cohort_true = cohort,
      cohort_clamped = pmin(pmax(cohort, min(lev_coh)), max(lev_coh)),
      cohort_id_bapc = match(cohort_clamped, lev_coh),
      y = ifelse(is.na(deaths), NA_integer_, as.integer(round(deaths))),
      E = pmax(as.numeric(exposure), 1e-12), logE = log(E),
      mort_bapc_trend_t = period - mu_perM, mort_bapc_tech_offset = 0)
  stopifnot(!anyNA(df_bapc[c("age_id", "period_id", "cohort_id_bapc", "E")]),
    max(lev_coh) == 1981L, nrow(hist) == (origin - start + 1L) * 55L,
    all(df_bapc$period[!is.na(df_bapc$y)] <= origin))
  hyper_age <- pc_hyper(MORT_AGE_PC_U, MORT_AGE_PC_A)
  hyper_per <- pc_hyper(MORT_PER_PC_U, MORT_PER_PC_A)
  hyper_coh_bapc <- pc_hyper(MORT_COH_PC_U, MORT_COH_PC_A)

  form_bapc <- y ~ 1 + mort_bapc_trend_t +
    f(age_id, model = MORT_AGE_MODEL, constr = TRUE, scale.model = TRUE, hyper = hyper_age) +
    f(period_id, model = MORT_PER_MODEL, constr = TRUE, extraconstr = Xconstr_per_M, scale.model = TRUE, hyper = hyper_per) +
    f(cohort_id_bapc, model = MORT_COH_MODEL, constr = TRUE, scale.model = TRUE, hyper = hyper_coh_bapc) +
    offset(logE + mort_bapc_tech_offset)
  prior_mean <- if (sx == "F") MORT_TREND_PRIOR_MEAN_F else MORT_TREND_PRIOR_MEAN_M
  prior_sd <- if (sx == "F") MORT_TREND_PRIOR_SD_F else MORT_TREND_PRIOR_SD_M
  ctrl_fixed_bapc <- list(mean = list(mort_bapc_trend_t = prior_mean),
    prec = list(mort_bapc_trend_t = 1 / prior_sd^2))
  cache <- file.path(cache_dir, paste0("fit_mortality_autonomous_", sx, ".rds"))
  if (file.exists(cache)) {
    stored <- readRDS(cache)
    stopifnot(identical(stored$start, start), identical(stored$origin, origin),
      identical(stored$end, end), isTRUE(all.equal(stored$data, df_bapc, check.attributes = TRUE)))
    fit <- stored$fit
  } else {
    fit <- inla_tag(paste0("MORT-WINDOW-", start, "-", sx), formula = form_bapc,
      family = "poisson", data = df_bapc, weights = rep(1, nrow(df_bapc)),
      control.fixed = ctrl_fixed_bapc, control.predictor = list(compute = TRUE),
      control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
      control.inla = list(diagonal = 1e-5))
    fit <- clean_res_inla(fit)
    saveRDS(list(start = start, origin = origin, end = end, data = df_bapc, fit = fit), cache)
  }
  beta <- as.numeric(fit$summary.fixed["mort_bapc_trend_t", "mean"])
  coefficients[[sx]] <- data.frame(sex = sx, start_year = start, kappa = beta,
    kappa_sd = fit$summary.fixed["mort_bapc_trend_t", "sd"])
  for (trend in c("continue", "freeze")) {
    multiplier <- exp(-beta * pmax(0, df_bapc$period - origin) * as.integer(trend == "freeze"))
    predictions[[paste(sx, trend)]] <- data.frame(rule = "autonomous", sex = sx, model = "BAPC",
      trend, start_year = start, age = df_bapc$age, period = df_bapc$period,
      prediction = exp(fit$summary.linear.predictor$mean) * multiplier)
  }
  metadata[[sx]] <- data.frame(sex = sx, first_training_year = start, last_training_year = origin,
    projection_end = end, n_training = nrow(hist), n_future = nrow(future), age_min = 35, age_max = 89,
    first_cohort = min(lev_coh), last_cohort = max(lev_coh), trend_center = mu_perM,
    age_model = MORT_AGE_MODEL, period_model = MORT_PER_MODEL, cohort_model = MORT_COH_MODEL,
    age_PC_u = MORT_AGE_PC_U, age_PC_alpha = MORT_AGE_PC_A,
    period_PC_u = MORT_PER_PC_U, period_PC_alpha = MORT_PER_PC_A,
    cohort_PC_u = MORT_COH_PC_U, cohort_PC_alpha = MORT_COH_PC_A,
    kappa_prior_mean = prior_mean, kappa_prior_sd = prior_sd,
    period_future = "clamp_2016", cohort_future = "clamp_training_support",
    kappa_main = "continue", kappa_sensitivity = "freeze_posthoc",
    shocks = FALSE, cohort_weights = FALSE, edge_weights = FALSE, observation_weights = "all_one",
    incidence_prevalence_fitted_or_used_as_offsets = FALSE)
  writeLines(c(deparse(form_bapc), capture.output(str(ctrl_fixed_bapc)), capture.output(str(Xconstr_per_M))),
    file.path(run$run_dir, "metadata", paste0("formula_and_constraints_", sx, ".txt")))
}
cells <- dplyr::filter(dplyr::bind_rows(predictions), period > origin, period <= end)
raw <- readr::read_csv(run$paths$mortality_holdout, show_col_types = FALSE)
year <- intersect(c("a\u00f1o", "anio", "year", "period"), names(raw))[1]
stopifnot(!is.na(year))
observed <- raw |>
  dplyr::transmute(period = as.integer(.data[[year]]), sex = ifelse(mujer == 1, "F", "M"),
    age_group = as.integer(edad_gr), observed = d) |>
  dplyr::filter(period > origin, period <= end, age_group >= 35, age_group <= 80)
stopifnot(!anyDuplicated(observed[c("sex", "period", "age_group")]), nrow(observed) == 100L)
assessment <- cells |> dplyr::filter(age >= 35, age <= 84) |>
  dplyr::mutate(age_group = (age %/% 5) * 5) |>
  dplyr::group_by(rule, sex, model, trend, start_year, period, age_group) |>
  dplyr::summarise(prediction = sum(prediction), .groups = "drop") |>
  dplyr::left_join(observed, by = c("sex", "period", "age_group"))
stopifnot(!anyNA(assessment$observed), !anyNA(assessment$prediction))
annual <- assessment |> dplyr::group_by(rule, sex, model, trend, start_year, period) |>
  dplyr::summarise(prediction = sum(prediction), observed = sum(observed), .groups = "drop")
scores <- annual |> dplyr::group_by(rule, sex, model, trend, start_year) |>
  dplyr::summarise(n_years = dplyr::n(), MAE = mean(abs(prediction - observed)),
    RMSE = sqrt(mean((prediction - observed)^2)), predicted_total = sum(prediction), observed_total = sum(observed),
    cumulative_bias_pct = 100 * (sum(prediction) / sum(observed) - 1), .groups = "drop")
readr::write_csv(cells, file.path(tables, "mortality_predictions_cells.csv"))
readr::write_csv(assessment, file.path(tables, "mortality_assessment_age_groups.csv"))
readr::write_csv(annual, file.path(tables, "mortality_assessment_annual_35_84.csv"))
readr::write_csv(scores, file.path(tables, "mortality_scores_35_84.csv"))
readr::write_csv(dplyr::bind_rows(metadata), file.path(tables, "component_metadata.csv"))
readr::write_csv(dplyr::bind_rows(coefficients), file.path(tables, "trend_coefficients_training.csv"))

comparison_id <- run$config$comparison_validation_run_id
stopifnot(grepl("^[a-zA-Z0-9_-]+$", comparison_id))
comparison_dir <- file.path(root, "run_outputs", comparison_id, "tables")
comparison_paths <- file.path(comparison_dir, c("mortality_predictions_cells.csv", "mortality_scores_35_84.csv"))
comparison_status <- "validation_outputs_not_yet_available"
if (all(file.exists(comparison_paths))) {
  ref_scores <- readr::read_csv(comparison_paths[[2]], show_col_types = FALSE) |>
    dplyr::filter(model == "BAPC") |>
    dplyr::mutate(start_year = 1998L, source = "BAPC_from_full_chain_validation")
  readr::write_csv(dplyr::bind_rows(dplyr::mutate(scores, source = paste0("autonomous_window_", start)), ref_scores),
    file.path(tables, "comparison_with_validation_BAPC_scores.csv"))
  ref_cells <- readr::read_csv(comparison_paths[[1]], show_col_types = FALSE) |>
    dplyr::filter(model == "BAPC") |>
    dplyr::select(sex, trend, age, period, validation_prediction = prediction)
  comparison <- cells |>
    dplyr::left_join(ref_cells, by = c("sex", "trend", "age", "period")) |>
    dplyr::mutate(difference = prediction - validation_prediction,
      relative_difference = difference / pmax(abs(validation_prediction), 1e-12))
  stopifnot(!anyNA(comparison$validation_prediction), nrow(comparison) == nrow(cells))
  readr::write_csv(comparison, file.path(tables, "comparison_with_validation_BAPC_cells.csv"))
  readr::write_csv(comparison |> dplyr::group_by(sex, trend) |>
      dplyr::summarise(n = dplyr::n(), max_abs_difference = max(abs(difference)),
        max_relative_difference = max(abs(relative_difference)), .groups = "drop"),
    file.path(tables, "comparison_with_validation_BAPC_summary.csv"))
  readr::write_csv(data.frame(file = substring(comparison_paths, nchar(root) + 2),
    md5 = unname(tools::md5sum(comparison_paths))), file.path(run$run_dir, "metadata/comparison_source_hashes.csv"))
  comparison_status <- "comparison_exported"
}
jsonlite::write_json(list(scope = "autonomous_mortality_only", first_training_year = start,
  last_training_year = origin, test_years = c(origin + 1L, end), outcome_ages = c(35L, 84L),
  population = "current_population_source_not_vintage", upstream_P_I_fitted = FALSE,
  imputed2011_uses2010_2012_both_within_training = TRUE,
  earlier_ICD_harmonisation_and_imputed1973_are_source_limitations = TRUE,
  comparison_run_id = comparison_id, comparison_status = comparison_status),
  file.path(run$run_dir, "metadata/assessment_scope.json"), auto_unbox = TRUE, pretty = TRUE)
finish_run_record(run, fingerprint)
message("MORTALITY_WINDOW_REPLICATION_COMPLETED ", run$run_dir)
