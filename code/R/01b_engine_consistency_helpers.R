# Replication implementation. Effective settings are supplied by configs/.

make_engine_method_policy <- function(...) {
  policy <- list(...)
  policy$prevalence_period_gap_rule <- "linear_interpolation_of_fitted_residual"
  cfg <- if (is.null(policy$prev_cfg)) make_prev_config() else policy$prev_cfg
  policy$prevalence_scenario <- cfg$scenario
  policy$cc_controls_operative <- isTRUE(cfg$cc_controls_operative)
  policy$cc_window <- cfg$cc_window
  policy$cc_damping <- cfg$cc_damping
  policy$cc_convention <- cfg$cc_convention
  policy$cc_tail_controls_configured_for_rule <- cfg$scenario %in%
    c("cohort_continuation_damped","cohort_curvature","apc_continuation")
  policy$prevalence_completion_mode <- PREV_EDGE_COMPLETION_MODE
  policy$prevalence_tail_method_argument <- policy$gammaP_method
  policy$prevalence_completion_can_override_tail_argument <- TRUE

  policy$incidence_conditional_cohort_method <- policy$gammaP_method
  policy$incidence_autonomous_cohort_method <- INC_COEF_FC_METHOD
  policy$mortality_cohort_method <- COHORT_FC_METHOD
  policy$quit_rule <- "instantaneous_current_prevalence_zero"
  policy$quit_mode_operative_in_main_scenario <- FALSE
  policy$excess_risk_reversal_fallback_half_life <- QUIT_HALF_LIFE
  policy$single_stage_backtest_scope <- "single_stage_response_holdout"
  policy$single_stage_backtest_is_full_chain_validation <- FALSE
  policy
}

engine_method_policy_table <- function(policy) {
  if (is.null(policy) || !length(policy)) return(tibble::tibble(key=character(),value=character()))
  tibble::tibble(key=names(policy),value=vapply(policy,function(v) {
    if (length(v)==1L && (is.atomic(v) || is.null(v))) as.character(v) else
      paste(utils::capture.output(str(v,max.level=1,give.attr=FALSE)),collapse=" ")
  },character(1)))
}

engine_require_stock_former_policy <- function(beta_mode,
                                               prev_cfg,
                                               prev_inc_channel_mode = PREV_INC_CHANNEL_MODE) {
  ok <- identical(beta_mode, "fixed_rr_offset") &&
    identical(prev_inc_channel_mode, "stock_former") &&
    identical(prev_cfg$axis, "period")
  if (!isTRUE(ok)) {
    stop(
      paste0(
        "Motor policy violation: la ruta operativa exige ",
        "beta_mode='fixed_rr_offset', PREV_INC_CHANNEL_MODE='stock_former', ",
        "PREV_INC_DIRECT_AGE_SURFACE=FALSE and prev_cfg$axis='period'."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

summarise_annual_prediction <- function(pred_df) {
  if (!is.data.frame(pred_df) || !nrow(pred_df)) {
    return(tibble::tibble(
      sex = character(), period = numeric(),
      deaths_hat = numeric(), deaths_lwr = numeric(), deaths_upr = numeric()
    ))
  }
  pred_df %>%
    dplyr::group_by(sex, period) %>%
    dplyr::summarise(
      deaths_hat = sum(mu_hat, na.rm = TRUE),
      deaths_lwr = sum(mu_lwr, na.rm = TRUE),
      deaths_upr = sum(mu_upr, na.rm = TRUE),
      .groups = "drop"
    )
}

summarise_annual_external <- function(pred_df) {
  if (!is.data.frame(pred_df) || !nrow(pred_df)) {
    return(tibble::tibble(
      sex = character(), period = numeric(),
      deaths_ext = numeric(), log_mort_ext_mean = numeric(), offset_total_mean = numeric()
    ))
  }
  pred_df %>%
    dplyr::mutate(.w_ext = pmax(dplyr::coalesce(as.numeric(mort_ext_deaths), 0), 1e-12)) %>%
    dplyr::group_by(sex, period) %>%
    dplyr::summarise(
      deaths_ext = sum(mort_ext_deaths, na.rm = TRUE),
      log_mort_ext_mean = stats::weighted.mean(log_mort_ext, w = .w_ext, na.rm = TRUE),
      offset_total_mean = stats::weighted.mean(offset_total, w = .w_ext, na.rm = TRUE),
      .groups = "drop"
    )
}
