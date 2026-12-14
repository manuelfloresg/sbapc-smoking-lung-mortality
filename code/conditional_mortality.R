# Joint mortality-stage summaries conditional on fixed upstream inputs.
# Functions in this file never fit a model or generate new simulation data.

joint_prediction_key <- function(x) {
  stopifnot(all(c("period", "cohort_true") %in% names(x)))
  age <- as.integer(x$period - x$cohort_true)
  key <- paste(as.integer(x$period), age, sep = ":")
  stopifnot(!anyDuplicated(key), !anyNA(key))
  key
}

prepare_joint_mortality_jobs <- function(application_file, output_dir, cfg) {
  stopifnot(file.exists(application_file))
  dir.create(file.path(output_dir, "jobs"), recursive = TRUE, showWarnings = FALSE)
  app <- readRDS(application_file)
  stopifnot(is.list(app$policy), length(app$policy) == 9L)
  jobs <- list(); index <- 0L
  for (cause in sort(names(app$policy))) {
    policies <- app$policy[[cause]]
    stopifnot(all(cfg$scenarios %in% names(policies)))
    for (sex in c("M", "F")) {
      base <- policies$freeze$res[[paste0("res", sex)]]
      if (is.null(base)) next
      index <- index + 1L
      d <- as.data.frame(base$mort_anchor_data_cond)
      fit <- base$fit_anchor
      stopifnot(!is.null(fit$misc$configs$contents), nrow(d) > 0L)
      dkey <- joint_prediction_key(d)
      stopifnot(identical(as.integer(d$age), as.integer(d$period - d$cohort_true)))
      keep <- d$period >= cfg$first_year & d$period <= cfg$last_year
      offsets <- matrix(NA_real_, nrow(d), length(cfg$scenarios), dimnames = list(NULL, cfg$scenarios))
      points <- list(); cell_points <- offsets
      for (scenario in cfg$scenarios) {
        r <- policies[[scenario]]$res[[paste0("res", sex)]]
        pred <- as.data.frame(r$mort_anchor_pred_detail)
        at <- match(dkey, joint_prediction_key(pred))
        stopifnot(!anyNA(at), nrow(pred) == nrow(d))
        pred <- pred[at, , drop = FALSE]
        offsets[, scenario] <- pred$offset_total
        cell_points[, scenario] <- pred$mu_hat
        a <- as.data.frame(r$annual_anchor)
        a <- a[a$period >= cfg$first_year & a$period <= cfg$last_year, , drop = FALSE]
        points[[scenario]] <- data.frame(cause, sex, period = as.integer(a$period), scenario,
          point = a$deaths_hat, old_lower = a$deaths_lwr, old_upper = a$deaths_upr)
        # Scenario reconstruction must preserve the historical likelihood/offset.
        historical <- d$period <= cfg$history_end
        stopifnot(max(abs(offsets[historical, scenario] - offsets[historical, "freeze"])) < 1e-10)
      }
      stopifnot(all(is.finite(offsets)), all(is.finite(cell_points)), all(cell_points > 0),
        max(abs(offsets[, "freeze"] - (d$log_mort_ext + d$mort_anchor_tech_offset))) < 1e-10)
      fixed <- fit$summary.fixed
      random_mean <- function(tag, ids) {
        tab <- fit$summary.random[[tag]]
        at <- match(ids, tab$ID); stopifnot(!anyNA(at)); tab$mean[at]
      }
      eta <- fixed["(Intercept)", "mean"] + fixed["mort_anchor_trend_t", "mean"] * d$mort_anchor_trend_t +
        random_mean("age_id", d$age_id) + random_mean("period_id", d$period_id) +
        random_mean("cohort_id_anchor", d$cohort_id_anchor)
      future <- d$period > cfg$history_end
      errors <- vapply(cfg$scenarios, function(s) max(abs(exp(eta[future] + offsets[future, s]) /
        cell_points[future, s] - 1)), numeric(1))
      stopifnot(all(is.finite(errors)), max(errors) < 1e-8,
        length(unique(d$mort_anchor_trend_t[future])) == 1L)
      job <- list(cause = cause, sex = sex, index = index, fit = fit, data = d[keep, , drop = FALSE],
        offsets = offsets[keep, , drop = FALSE], points = do.call(rbind, points),
        age_range = range(d$age), future_point_max_relative_difference = max(errors))
      file <- file.path(output_dir, "jobs", paste0(cause, "_", sex, ".rds"))
      saveRDS(job, file, compress = FALSE)
      jobs[[index]] <- data.frame(cause, sex, index, file = basename(file),
        age_min = min(d$age), age_max = max(d$age), rows = sum(keep),
        max_relative_point_difference = max(errors))
    }
  }
  jobs <- do.call(rbind, jobs)
  stopifnot(nrow(jobs) == 17L, sum(jobs$sex == "M") == 8L, sum(jobs$sex == "F") == 9L)
  write.csv(jobs, file.path(output_dir, "job_contracts.csv"), row.names = FALSE)
  invisible(jobs)
}

joint_interval_summary <- function(x, point, cfg) {
  stopifnot(length(x) >= 1000L, all(is.finite(x)))
  n <- length(x); q <- as.numeric(quantile(x, c(.025, .5, .975), type = 7L))
  sorted <- sort(x)
  mc <- vapply(c(.025, .975), function(p) {
    lo <- max(1L, as.integer(qbinom(.025, n, p)))
    hi <- min(n, as.integer(qbinom(.975, n, p)) + 1L)
    (sorted[hi] - sorted[lo]) / 2
  }, numeric(1))
  width <- q[3L] - q[1L]
  mean_mcse <- sd(x) / sqrt(n)
  data.frame(point = point, posterior_mean = mean(x), posterior_median = q[2L],
    lower = q[1L], upper = q[3L], draws = n, mean_MCSE = mean_mcse,
    relative_mean_MCSE = mean_mcse / max(abs(mean(x)), .Machine$double.eps),
    max_endpoint_MC_halfwidth_fraction = max(mc) / max(width, .Machine$double.eps))
}

sample_joint_mortality_job <- function(job_file, output_dir, cfg) {
  started <- proc.time()[[3L]]
  job <- readRDS(job_file); d <- job$data; fit <- job$fit
  contents <- as.data.frame(fit$misc$configs$contents)
  stopifnot(setequal(contents$tag, c("Predictor", "age_id", "period_id", "cohort_id_anchor",
    "(Intercept)", "mort_anchor_trend_t")),
    setequal(rownames(fit$summary.fixed), c("(Intercept)", "mort_anchor_trend_t")),
    setequal(names(fit$summary.random), c("age_id", "period_id", "cohort_id_anchor")))
  node <- function(tag, index = 1L) {
    z <- contents[contents$tag == tag, , drop = FALSE]
    stopifnot(nrow(z) == 1L, all(index >= 1L), all(index <= z$length))
    as.integer(z$start) + as.integer(index) - 1L
  }
  stopifnot(cfg$draws %% cfg$batch_size == 0L)
  years <- sort(unique(d$period)); scenarios <- cfg$scenarios
  annual <- array(NA_real_, c(length(years), cfg$draws, length(scenarios)),
    dimnames = list(as.character(years), NULL, scenarios))
  seed_log <- list()
  native <- Sys.getenv("BAPC_TASK_TMP", unset = file.path(tempdir(), "joint_m"))
  tmp <- file.path(native, paste0("m", job$index))
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  Sys.setenv(INLA_TMPDIR = tmp, TMPDIR = tmp, TMP = tmp, TEMP = tmp,
    OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  for (batch in seq_len(cfg$draws %/% cfg$batch_size)) {
    # Unique, recorded R and native streams; policies share each joint draw.
    r_seed <- as.integer(cfg$seed + job$index * 10000L + batch * 3L)
    native_seed <- r_seed + 1L
    set.seed(r_seed)
    samples <- INLA::inla.posterior.sample(cfg$batch_size, result = fit,
      seed = native_seed, num.threads = "1:1", add.names = FALSE, use.improved.mean = TRUE)
    # Native output may be grouped by hyperparameter configuration. Shuffle
    # independently per fit before pairing columns across independent sites.
    samples <- samples[sample.int(length(samples))]
    latent <- do.call(cbind, lapply(samples, function(x) as.numeric(x$latent)))
    lp <- latent[node("age_id", d$age_id), , drop = FALSE] +
      latent[node("period_id", d$period_id), , drop = FALSE] +
      latent[node("cohort_id_anchor", d$cohort_id_anchor), , drop = FALSE] +
      matrix(latent[node("(Intercept)"), ], nrow(d), cfg$batch_size, byrow = TRUE) +
      tcrossprod(d$mort_anchor_trend_t, latent[node("mort_anchor_trend_t"), ])
    columns <- (batch - 1L) * cfg$batch_size + seq_len(cfg$batch_size)
    for (scenario in scenarios) {
      mu <- exp(sweep(lp, 1L, job$offsets[, scenario], "+"))
      stopifnot(all(is.finite(mu)), all(mu > 0))
      annual[, columns, scenario] <- rowsum(mu, group = factor(d$period, levels = years), reorder = TRUE)
    }
    seed_log[[batch]] <- data.frame(cause = job$cause, sex = job$sex, batch, r_seed, native_seed,
      draws = cfg$batch_size)
    rm(samples, latent, lp, mu); invisible(gc())
  }
  summaries <- list(); count <- 0L
  for (scenario in scenarios) for (year in years) {
    count <- count + 1L
    p <- job$points[job$points$period == year & job$points$scenario == scenario, ]
    stopifnot(nrow(p) == 1L)
    summaries[[count]] <- cbind(data.frame(cause = job$cause, sex = job$sex, period = year, scenario),
      joint_interval_summary(annual[as.character(year), , scenario], p$point, cfg),
      old_lower = p$old_lower, old_upper = p$old_upper)
  }
  result <- list(cause = job$cause, sex = job$sex, annual = annual,
    summary = do.call(rbind, summaries), seeds = do.call(rbind, seed_log),
    elapsed_seconds = proc.time()[[3L]] - started,
    future_point_max_relative_difference = job$future_point_max_relative_difference,
    age_range = job$age_range)
  dir.create(file.path(output_dir, "draws"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, file.path(output_dir, "draws", paste0(job$cause, "_", job$sex, ".rds")))
  list(cause = job$cause, sex = job$sex, elapsed_seconds = result$elapsed_seconds)
}

aggregate_joint_mortality <- function(output_dir, cfg) {
  files <- list.files(file.path(output_dir, "draws"), pattern = "[.]rds$", full.names = TRUE)
  stopifnot(length(files) == 17L)
  summaries <- list(); seeds <- list(); totals <- list(); all_points <- list(); timings <- list()
  for (i in seq_along(files)) {
    z <- readRDS(files[[i]])
    stopifnot(dim(z$annual)[2L] == cfg$draws,
      identical(dimnames(z$annual)[[1L]], as.character(seq.int(cfg$first_year, cfg$last_year))),
      identical(dimnames(z$annual)[[3L]], cfg$scenarios),
      all(z$summary$draws == cfg$draws))
    summaries[[i]] <- z$summary; seeds[[i]] <- z$seeds
    timings[[i]] <- data.frame(cause = z$cause, sex = z$sex, elapsed_seconds = z$elapsed_seconds)
    if (is.null(totals[[z$sex]])) totals[[z$sex]] <- z$annual else totals[[z$sex]] <- totals[[z$sex]] + z$annual
    all_points[[i]] <- z$summary[, c("sex", "period", "scenario", "point")]
  }
  stopifnot(sum(vapply(summaries, function(x) x$sex[[1L]] == "M", logical(1))) == 8L,
    sum(vapply(summaries, function(x) x$sex[[1L]] == "F", logical(1))) == 9L,
    !anyDuplicated(vapply(summaries, function(x) paste(x$cause[[1L]], x$sex[[1L]]), character(1))))
  # Explicit conditional independence between separate site/sex mortality fits.
  totals$B <- totals$M + totals$F
  point_rows <- do.call(rbind, all_points)
  points <- aggregate(point ~ sex + period + scenario, point_rows, sum)
  both <- aggregate(point ~ period + scenario, points, sum); both$sex <- "B"
  points <- rbind(points, both[, names(points)])
  aggregate_rows <- list(); k <- 0L
  for (sex in names(totals)) for (scenario in cfg$scenarios) for (year in dimnames(totals[[sex]])[[1L]]) {
    p <- points[points$sex == sex & points$scenario == scenario & points$period == as.integer(year), ]
    stopifnot(nrow(p) == 1L)
    k <- k + 1L
    aggregate_rows[[k]] <- cbind(data.frame(cause = "ALL", sex, period = as.integer(year), scenario),
      joint_interval_summary(totals[[sex]][year, , scenario], p$point, cfg),
      old_lower = NA_real_, old_upper = NA_real_)
  }
  result <- rbind(do.call(rbind, summaries), do.call(rbind, aggregate_rows))
  write.csv(result, file.path(output_dir, "joint_annual_summaries.csv"), row.names = FALSE)
  seed_rows <- do.call(rbind, seeds)
  stopifnot(!anyDuplicated(c(seed_rows$r_seed, seed_rows$native_seed)))
  write.csv(seed_rows, file.path(output_dir, "seeds.csv"), row.names = FALSE)
  write.csv(do.call(rbind, timings), file.path(output_dir, "sampling_times.csv"), row.names = FALSE)
  gate <- result$period <= cfg$publication_last_year
  passed <- all(result$relative_mean_MCSE[gate] <= cfg$max_relative_mean_MCSE &
    result$max_endpoint_MC_halfwidth_fraction[gate] <= cfg$max_endpoint_MC_halfwidth_fraction)
  jsonlite::write_json(list(status = if(passed) "complete" else "precision_review_required",
    draws_per_fit = cfg$draws, mortality_fits = 17L, model_refits = 0L,
    max_relative_mean_MCSE = max(result$relative_mean_MCSE),
    max_endpoint_MC_halfwidth_fraction = max(result$max_endpoint_MC_halfwidth_fraction),
    publication_last_year = cfg$publication_last_year,
    publication_max_relative_mean_MCSE = max(result$relative_mean_MCSE[gate]),
    publication_max_endpoint_MC_halfwidth_fraction = max(result$max_endpoint_MC_halfwidth_fraction[gate]),
    upstream_uncertainty_propagated = FALSE, future_latent_innovations = FALSE,
    Poisson_observation_draws = FALSE, point_estimates_preserved = TRUE,
    interval_type = "pointwise approximate joint mortality-stage posterior, conditional on fixed upstream inputs",
    precision_pass = passed), file.path(output_dir, "execution_status.json"), auto_unbox = TRUE, pretty = TRUE)
  invisible(result)
}
