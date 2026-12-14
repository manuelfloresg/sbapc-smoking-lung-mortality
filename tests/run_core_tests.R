# Replication implementation. Effective settings are supplied by configs/.

options(encoding="UTF-8")
try(Sys.setlocale("LC_CTYPE","English_United States.utf8"),silent=TRUE)
args <- commandArgs(trailingOnly=TRUE)
if(!length(args)) stop("Supply the replication directory as the first argument.")
root <- normalizePath(args[[1]],winslash="/",mustWork=TRUE)
lib <- Sys.getenv("BAPC_R_LIB",unset="")
if(nzchar(lib)) .libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(tibble)})
`%||%` <- function(x,y) if(is.null(x)) y else x
project_root <- file.path(root,"code")
source(file.path(project_root,"R","00_defaults.R"),encoding="UTF-8")
source(file.path(project_root,"R","01_core_helpers.R"),encoding="UTF-8")
source(file.path(project_root,"R","01b_engine_consistency_helpers.R"),encoding="UTF-8")
source(file.path(project_root,"R","01c_prediction_rebuild_helpers.R"),encoding="UTF-8")
source(file.path(project_root,"R","02_stage_models.R"),encoding="UTF-8")
tests <- list()
ok <- function(name,passed) {
  tests[[length(tests)+1L]] <<- data.frame(test=name,passed=isTRUE(passed))
  if(!isTRUE(passed)) stop("FAILED: ",name)
}
near <- function(a,b,tol=1e-12) length(a)==length(b) && all(is.finite(c(a,b))) && max(abs(a-b))<tol
expect_error <- function(expr,pattern) {
  msg <- tryCatch({force(expr);"NO_ERROR"},error=function(e)conditionMessage(e))
  grepl(pattern,msg,fixed=TRUE)
}

z <- data.frame(period=c(2001,2006,2007,2022),period_eff=c(-.2,.1,.05,-.1))
a <- complete_prev_period_effect(z)
ok("period_effect_survey_nodes_unchanged",identical(a$period_eff[match(z$period,a$period)],z$period_eff))
ok("period_effect_linear_in_calendar_year",near(a$period_eff[a$period==2003],-.08))
ok("period_effect_exterior_not_added",min(a$period)==2001 && max(a$period)==2022)
for(seed in 1:5) {
  set.seed(seed)
  z <- data.frame(period=1998:2022,period_eff=rnorm(25))
  a <- complete_prev_period_effect(z)
  ok(paste0("annual_period_support_identity_seed",seed),identical(a$period_eff,z$period_eff))
}
ok("missing_future_age_is_explicit_error",expect_error(
  assert_future_incidence_age_support(data.frame(age=c(35,86),period=c(2023,2023)),35:85,35,89,2022),
  "future incidence ages absent from historical support: 86"))
ok("complete_future_age_support_allowed",isTRUE(assert_future_incidence_age_support(
  data.frame(age=35:89,period=2023),35:89,35,89,2022)))

inla_calls <- 0L
inla_tag <- function(...) {inla_calls <<- inla_calls+1L;stop("UNEXPECTED_FIT")}
inc <- data.frame(sex="M",age=35,period=2000,cases=2)
pop <- data.frame(sex="M",age=c(35,35,36),period=c(2000,2001,2001),exposure=100)
ok("autonomous_age_guard_precedes_any_fit",expect_error(fit_apc_incidence(
  inc,pop,age_min_i=35,age_max_i=36,period_min_i=2000,period_max_i=2000),
  "future incidence ages absent from historical support: 36") && inla_calls==0L)
fake_prev <- list(summary.random=list(cohort_id=data.frame(ID=1,mean=0)),
                  .args=list(data=data.frame(cohort=1965)))
ok("conditional_age_guard_precedes_any_fit",expect_error(fit_apc_incidence_cond_prev(
  inc_hist=inc,pop_all=pop,fit_prev=fake_prev,age_min_i=35,age_max_i=36,
  period_min_i=2000,period_max_i=2000,rr_inc=2,cause_id="lung"),
  "future incidence ages absent from historical support: 36") && inla_calls==0L)

dat <- data.frame(period=c(2001,2004,2000,2002,2005,2003),y=c(0,2,1,3,4,5))
held <- c(2L,5L)
fit <- list(summary.fitted.values=data.frame(mean=c(.5,2.5,1.5,3.5,4.5,5.5)),
             marginals.fitted.values=NULL)
masked_correctly <- FALSE; poisson_link_set <- FALSE
inla_tag <- function(tag,formula,family,data,control.predictor,...) {
  inla_calls <<- inla_calls+1L
  masked_correctly <<- identical(which(is.na(data$y)),held)
  poisson_link_set <<- identical(control.predictor$link,1L)
  fit
}
expected <- sum(dpois(dat$y[held],fit$summary.fitted.values$mean[held],log=TRUE))
b <- backtest_inla_poisson(y~1,dat,train_end=2003,tag="TEST")
ok("backtest_masks_only_held_responses",masked_correctly)
ok("held_NA_predictions_use_Poisson_link",poisson_link_set)
ok("plugin_LPD_matches_direct_Poisson",near(b$BT_LPD,expected))
ok("RMSE_uses_same_held_cells",near(b$BT_RMSE,.5))
ok("backtest_scope_is_not_full_chain",identical(b$full_chain_validation,FALSE) && identical(b$upstream_offsets_reestimated,FALSE))
ok("plugin_method_is_recorded",identical(b$BT_LPD_method,"plugin_Poisson_mean") && b$n==2L)
marg <- cbind(c(1,2,3),c(.2,.5,.3))
fit$marginals.fitted.values <- rep(list(marg),nrow(dat))
b <- backtest_inla_poisson(y~1,dat,2003,"TEST")
expected_marg <- sum(vapply(dat$y[held],function(y)log(sum(c(.2,.5,.3)*dpois(y,c(1,2,3)))),numeric(1)))
ok("predictive_LPD_matches_Poisson_mixture",near(b$BT_LPD,expected_marg))
ok("predictive_method_is_recorded",identical(b$BT_LPD_method,"posterior_predictive_marginal"))
fit$marginals.fitted.values[held[2]] <- list(NULL)
b <- backtest_inla_poisson(y~1,dat,2003,"TEST")
ok("partial_marginals_do_not_drop_held_cells",near(b$BT_LPD,expected) && b$n==2L && identical(b$BT_LPD_method,"plugin_Poisson_mean"))
fit$summary.fitted.values$mean[held[1]] <- NA_real_
ok("invalid_held_means_fail_instead_of_zero_score",expect_error(
  backtest_inla_poisson(y~1,dat,2003,"TEST"),"refusing to score incomplete predictions"))
calls_before <- inla_calls
b <- backtest_inla_poisson(y~1,dat,3000,"TEST")
ok("no_holdout_does_not_call_fit",b$n==0L && inla_calls==calls_before)

cfg <- make_prev_config(scenario="quit")
ok("quit_metadata_is_instantaneous",identical(cfg$quit_rule,"instantaneous_current_prevalence_zero") && !cfg$quit_mode_operative_in_main_scenario)
ok("fallback_risk_reversal_half_life_retained",near(get_risk_reversal_w("unknown_site","M",years_since_quit=c(0,2,4),half_life=2),c(1,.5,.25)))
policy <- make_engine_method_policy(gammaP_method="freeze",trend_type="level")
ok("metadata_reports_executed_method_coupling",identical(policy$incidence_conditional_cohort_method,"freeze") && identical(policy$incidence_autonomous_cohort_method,INC_COEF_FC_METHOD))
cc <- make_prev_config(scenario="cohort_continuation_damped")
ok("CC_config_is_first_class",identical(cc$scenario,"cohort_continuation_damped") && cc$cc_controls_operative && identical(cc$cc_window,5L) && near(cc$cc_damping,.8))
curv <- make_prev_config(scenario="cohort_curvature")
ok("curvature_convention_is_explicit",identical(curv$cc_convention,"curvature_equal_cohort_OLS"))
ok("incompatible_CC_convention_is_rejected",expect_error(make_prev_config(scenario="cohort_curvature",cc_convention="fitted_gamma"),"cohort convention must match"))
ok("old_canonical_scenario_sets_unchanged",identical(SCENARIOS_REAL_9SITES,c("freeze","up1pc","down1pc","quit")) && identical(SCENARIOS_METHOD_LUNG,c("freeze","up1pc","down1pc","quit")))
source(file.path(project_root,"adapters","build_inputs_sim.R"),encoding="UTF-8")
ok("simulation_DGP_rejects_unimplemented_CC_truth",expect_error(simulate_PIM_data(scenario_name="cohort_continuation"),"should be one of"))

files <- list.files(file.path(root,"code"),"[.]R$",recursive=TRUE,full.names=TRUE)
for(file in files) parse(file,encoding="UTF-8")
ok("all_distributed_R_sources_parse",TRUE)
result <- do.call(rbind,tests)
dir.create(file.path(root,"tests","results"),recursive=TRUE,showWarnings=FALSE)
write.csv(result,file.path(root,"tests","results","core_tests.csv"),row.names=FALSE)
cat("CORE_TESTS_PASSED ",nrow(result),"/",nrow(result),"; NO INLA ESTIMATION EXECUTED\n",sep="")
