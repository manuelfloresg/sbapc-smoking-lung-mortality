# Replication implementation. Effective settings are supplied by configs/.

recover_demographic_keys <- function(df) {
  if (is.null(df)) return(NULL)
  df <- tibble::as_tibble(df)

  if (!"period" %in% names(df)) stop("Missing 'period' column in demographic recovery.")

  ch_col <- intersect(c("cohort", "cohort_true", "cohort_ref"), names(df))[1]

  if (!is.na(ch_col)) {

    df$cohort <- as.integer(as.character(df[[ch_col]]))
    if (!"age" %in% names(df)) {
      df$age <- as.integer(df$period - df$cohort)
    }
  } else if ("age" %in% names(df)) {

    df$age <- as.integer(as.character(df$age))
    df$cohort <- as.integer(df$period - df$age)
  } else {
    stop("Cannot recover demographic keys: missing both age and cohort.")
  }

  return(df)
}

get_mortality_kernel_weights <- function(p01, p13, p35) {

  w <- numeric(6)
  w[1] <- 0.5 * p01
  w[2] <- 0.5 * p01 + 0.25 * p13
  w[3] <- 0.5 * p13
  w[4] <- 0.25 * p13 + 0.25 * p35
  w[5] <- 0.5 * p35
  w[6] <- 0.25 * p35
  return(w)
}

get_incidence_sensitivity_coef <- function(beta_mode = "fixed_rr_offset", beta_P_eff = NULL) {
  return(1.0)
}

apply_incidence_scenario_shift <- function(base_rate,
                                           off_scen,
                                           off_base,
                                           bz_hat = 1.0) {

  delta_off <- .safe_num(off_scen) - .safe_num(off_base)
  log_ratio <- exp(bz_hat * delta_off)

  new_rate <- pmax(base_rate * log_ratio, 1e-12)
  return(new_rate)
}

rebuild_expected_deaths_surface <- function(inc_df, weights) {

  if (is.null(inc_df) || nrow(inc_df) == 0) return(NULL)

  inc_df <- recover_demographic_keys(inc_df)

  conv_list <- list()
  for (l in 0:5) {
    w_l <- weights[l+1]
    if (w_l <= 0) next

    shifted <- inc_df %>%
      dplyr::mutate(
        age = age + l,
        period = period + l
      ) %>%
      dplyr::mutate(cases_w = cases_hat * w_l) %>%
      dplyr::select(sex, age, period, cases_w)

    conv_list[[l+1]] <- shifted
  }

  D_at <- dplyr::bind_rows(conv_list) %>%
    dplyr::group_by(sex, age, period) %>%
    dplyr::summarise(mort_ext_deaths = sum(cases_w, na.rm = TRUE), .groups = "drop")

  return(D_at)
}
