# Replication implementation. Effective settings are supplied by configs/.

install_reference_prevalence_scenarios <- function(envir=.GlobalEnv) {
  base_builder <- get("build_prev_current_surface_for_inc",envir=envir)
  if(isTRUE(attr(base_builder,"reference_scenarios_installed"))) return(invisible(base_builder))
  extended <- function(target_grid,fit_prev,prev_inla=NULL,sex_sel=NULL,
    gammaP_method=GAMMAP_METHOD,trend_type=TREND_TYPE,prev_cfg=NULL,...) {
    if(is.null(prev_cfg)) prev_cfg <- make_prev_config()
    scenario <- prev_cfg$scenario
    cc_names <- c("cohort_continuation","cohort_continuation_damped","cohort_curvature","apc_continuation")
    if(!scenario %in% cc_names) return(base_builder(target_grid=target_grid,fit_prev=fit_prev,
      prev_inla=prev_inla,sex_sel=sex_sel,gammaP_method=gammaP_method,trend_type=trend_type,prev_cfg=prev_cfg,...))
    if(is.null(prev_inla)) prev_inla <- fit_prev$.args$data
    origin <- as.integer(prev_cfg$base_year)
    frozen <- prev_cfg; frozen$scenario <- "freeze"; frozen$backbone <- "freeze"
    common <- list(fit_prev=fit_prev,prev_inla=prev_inla,sex_sel=sex_sel,
      gammaP_method=gammaP_method,trend_type=trend_type,prev_cfg=frozen,...)
    out <- do.call(base_builder,c(list(target_grid=target_grid),common))
    refs <- unique(as.data.frame(target_grid[,intersect(c("sex","age"),names(target_grid)),drop=FALSE]))
    if(!"sex" %in% names(refs)) refs$sex <- sex_sel
    refs$period <- origin; refs$cohort <- origin-refs$age
    reference <- do.call(base_builder,c(list(target_grid=refs),common))
    p0 <- reference$p_cur[match(paste(out$sex,out$age),paste(reference$sex,reference$age))]
    levels <- sort(unique(as.integer(prev_inla$cohort)))
    g <- .prev_extract_random_mean(fit_prev$summary.random$cohort_id,levels)
    g <- data.frame(cohort=g$value,gamma=g$eff); g <- g[order(g$cohort),]
    if(scenario=="cohort_curvature") g$gamma <- residuals(stats::lm(gamma~cohort,data=g))
    extend <- function(query) {
      value <- stats::approx(g$cohort,g$gamma,xout=query,rule=2)$y
      high <- query>max(g$cohort)
      if(scenario!="cohort_continuation" && any(high)) {
        k <- min(as.integer(prev_cfg$cc_window),nrow(g))
        slope <- unname(stats::coef(stats::lm(gamma~cohort,data=tail(g,k)))[2])
        if(!is.finite(slope)) slope <- 0
        h <- query[high]-max(g$cohort);rho <- prev_cfg$cc_damping
        increment <- if(rho==1) h else (1-rho^h)/(1-rho)
        value[high] <- tail(g$gamma,1)+slope*increment
      }
      value
    }
    change <- extend(out$period-out$age)-extend(origin-out$age)
    if(scenario=="apc_continuation") {
      sf <- fit_prev$summary.fixed
      beta <- if("prev_trend_t" %in% rownames(sf)) sf["prev_trend_t","mean"] else 0
      change <- change+as.numeric(beta)*(out$period-origin)
    }
    future <- out$period>origin
    stopifnot(all(is.finite(p0[future])))
    out$p_cur[future] <- plogis(qlogis(pmin(pmax(p0[future],1e-12),1-1e-12))+change[future])
    out$prev_scenario_name[future] <- scenario;out$prev_scenario_applied[future] <- TRUE
    stopifnot(all(is.finite(out$p_cur)),all(out$p_cur>=0 & out$p_cur<=1))
    out
  }
  attr(extended,"reference_scenarios_installed") <- TRUE
  assign("build_prev_current_surface_for_inc",extended,envir=envir)
  invisible(base_builder)
}
