# Replication implementation. Effective settings are supplied by configs/.

args <- commandArgs(trailingOnly=TRUE)
this <- sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))][1])
root <- normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"scripts","_bootstrap.R"),encoding="UTF-8")
config <- if(length(args)) normalizePath(args[[1]],winslash="/",mustWork=TRUE) else file.path(root,"configs/validation_2016.json")
run <- configure_analysis_run(root,config)
fingerprint <- begin_run_record(run)
origin <- as.integer(run$config$history_end); end <- as.integer(run$config$projection_ceiling)
output_dir <- file.path(run$run_dir,"tables");dir.create(output_dir,showWarnings=FALSE)
dir.create(file.path(run$run_dir,"cache"),showWarnings=FALSE)
options(error=function() {
  jsonlite::write_json(list(status="failed",message=geterrmessage()),file.path(run$run_dir,"metadata/execution_status.json"),auto_unbox=TRUE,pretty=TRUE)
  q("no",status=1L)
})
cfg <- dplyr::filter(causes,cause_id=="lung")
cfg$PERIOD_P_MIN <- run$config$history_start;cfg$PERIOD_P_MAX <- origin
inputs <- build_inputs_real_cause(cfg)
inputs$mort_hist_tbl <- dplyr::filter(inputs$mort_hist_tbl,period<=origin)
inputs$inc_hist_tbl <- dplyr::filter(inputs$inc_hist_tbl,period<=origin)
inputs$pop_all_tbl <- dplyr::filter(inputs$pop_all_tbl,period<=end)
cache <- file.path(run$run_dir,"cache/fit_frozen_2016.rds")
base <- if(file.exists(cache)) readRDS(cache) else run_pipeline_both_from_inputs(
  inputs=inputs,cfg_row=cfg,prev_cfg=get_prev_config(scenario="freeze",base_year=origin),
  gammaP_method="freeze",trend_type="level",sd_theta_IP=2,emit_prev_diag_console=FALSE,emit_prev_diag_write=FALSE)
if(!file.exists(cache)) saveRDS(compact_fit_cache(base),cache)
checks <- lapply(c("M","F"),function(sx) {
  r <- base[[paste0("res",sx)]]
  stopifnot(max(r$fit_prev$.args$data$period)<=origin,r$inc_fit$last_year_inc==origin,
    r$diag$last_hist_year==origin,all(r$mort_anchor_data_cond$period[!is.na(r$mort_anchor_data_cond$y)]<=origin),
    !anyNA(r$inc_fit$rates_all_full$age_id))
  data.frame(sex=sx,last_P=max(r$fit_prev$.args$data$period),last_I=r$inc_fit$last_year_inc,
    last_M=r$diag$last_hist_year,min_inc_age=min(r$inc_fit$lev_inc$age),max_inc_age=max(r$inc_fit$lev_inc$age))
})
readr::write_csv(dplyr::bind_rows(checks),file.path(output_dir,"checks_training_windows.csv"))
inc_cells <- list();mort_cells <- list();coefs <- list()
for(rule in run$config$reference_scenarios) {
  message("VALIDATION_SCENARIO ",rule)
  result <- if(rule=="freeze") base else .rebuild_scenario_freeze_benchmark(
    res_base=base,inputs=inputs,cfg_row=cfg,prev_cfg_scen=get_prev_config(scenario=rule,base_year=origin,
      cc_window=run$config$cc_window,cc_damping=run$config$cc_damping),overwrite_main=TRUE)$res_scen
  for(sx in c("M","F")) {
    r <- result[[paste0("res",sx)]]
    ip <- dplyr::left_join(r$inc_fit$rates_all,dplyr::select(inputs$pop_all_tbl,sex,age,period,exposure),by=c("sex","age","period"))
    inc_cells[[paste(rule,sx)]] <- dplyr::transmute(ip,rule,sex=as.character(sex),age,period,prediction=rate_hat*exposure)
    d <- r$mort_anchor_data_cond;p <- r$mort_anchor_pred_detail
    stopifnot(nrow(d)==nrow(p),identical(as.integer(d$period),as.integer(p$period)))
    beta <- r$fit_anchor$summary.fixed["mort_anchor_trend_t","mean"]
    for(trend in c("freeze","continue")) {
      multiplier <- exp(beta*pmax(0,d$period-origin)*as.integer(trend=="continue"))
      mort_cells[[paste(rule,sx,trend)]] <- data.frame(rule,sex=sx,model="informed",trend,age=d$age,period=d$period,prediction=p$mu_hat*multiplier)
    }
    if(rule=="freeze") {
      db <- r$diag$df_all
      pb <- apply_mort_cohort_fc_posthoc(data.frame(mu_hat=exp(r$fit_bapc$summary.linear.predictor$mean),hist_flag=!is.na(db$y)),
        r$fit_bapc$summary.random$cohort_id_bapc,r$lev_mort$cohort,db$cohort_true,db$cohort_clamped)
      beta_b <- r$fit_bapc$summary.fixed["mort_bapc_trend_t","mean"]
      for(trend in c("freeze","continue")) {
        multiplier <- exp(-beta_b*pmax(0,db$period-origin)*as.integer(trend=="freeze"))
        mort_cells[[paste("bapc",sx,trend)]] <- data.frame(rule="autonomous",sex=sx,model="BAPC",trend,age=db$age,period=db$period,prediction=pb$mu_hat*multiplier)
      }
      coefs[[sx]] <- data.frame(sex=sx,beta_informed=beta,beta_autonomous=beta_b)
    }
  }
}
ic <- dplyr::filter(dplyr::bind_rows(inc_cells),period>origin,period<=end)
mc <- dplyr::filter(dplyr::bind_rows(mort_cells),period>origin,period<=end)
readr::write_csv(ic,file.path(output_dir,"incidence_predictions_cells.csv"))
readr::write_csv(mc,file.path(output_dir,"mortality_predictions_cells.csv"))
readr::write_csv(dplyr::bind_rows(coefs),file.path(output_dir,"trend_coefficients_training.csv"))
raw <- readr::read_csv(run$paths$mortality_holdout,show_col_types=FALSE)
year <- intersect(c("a\u00f1o","anio","year","period"),names(raw))[1]
obs_m <- dplyr::transmute(raw,period=as.integer(.data[[year]]),sex=ifelse(mujer==1,"F","M"),age_group=edad_gr,observed=d)
mp <- mc |> dplyr::filter(age>=35,age<=84) |> dplyr::mutate(age_group=(age%/%5)*5) |>
  dplyr::group_by(rule,sex,model,trend,period,age_group) |> dplyr::summarise(prediction=sum(prediction),.groups="drop") |>
  dplyr::left_join(dplyr::filter(obs_m,age_group>=35,age_group<=80),by=c("sex","period","age_group"))
stopifnot(!anyNA(mp$observed))
annual <- mp |> dplyr::group_by(rule,sex,model,trend,period) |>
  dplyr::summarise(prediction=sum(prediction),observed=sum(observed),.groups="drop")
scores <- annual |> dplyr::group_by(rule,sex,model,trend) |>
  dplyr::summarise(n_years=dplyr::n(),MAE=mean(abs(prediction-observed)),RMSE=sqrt(mean((prediction-observed)^2)),
    predicted_total=sum(prediction),observed_total=sum(observed),cumulative_bias_pct=100*(sum(prediction)/sum(observed)-1),.groups="drop")
registry <- readr::read_csv(run$paths$incidence_holdout,show_col_types=FALSE)
registry$age_group <- as.integer(sub("^([0-9]+).*$","\\1",registry$age_group))
obs_i <- registry |> dplyr::filter(cause_id=="lung",year_start>origin,year_end<=end,age_group>=35,age_group<=80) |>
  dplyr::group_by(mujer,age_group) |> dplyr::summarise(observed=sum(cases),.groups="drop") |> dplyr::mutate(sex=ifelse(mujer==1,"F","M"))
ip <- ic |> dplyr::filter(age>=35,age<=84) |> dplyr::mutate(age_group=(age%/%5)*5) |>
  dplyr::group_by(rule,sex,age_group) |> dplyr::summarise(prediction=sum(prediction),.groups="drop") |>
  dplyr::left_join(dplyr::select(obs_i,sex,age_group,observed),by=c("sex","age_group"))
stopifnot(!anyNA(ip$observed))
iscores <- ip |> dplyr::group_by(rule,sex) |>
  dplyr::summarise(MAE_by_group=mean(abs(prediction-observed)),RMSE_by_group=sqrt(mean((prediction-observed)^2)),
    predicted_total=sum(prediction),observed_total=sum(observed),cumulative_bias_pct=100*(sum(prediction)/sum(observed)-1),.groups="drop")
for(nm in c("mortality_assessment_age_groups","mortality_assessment_annual_35_84","mortality_scores_35_84",
            "incidence_assessment_blocks_35_84","incidence_scores_35_84")) {
  value <- switch(nm,mortality_assessment_age_groups=mp,mortality_assessment_annual_35_84=annual,
    mortality_scores_35_84=scores,incidence_assessment_blocks_35_84=ip,incidence_scores_35_84=iscores)
  readr::write_csv(value,file.path(output_dir,paste0(nm,".csv")))
}
plot_dir <- file.path(run$run_dir,"generated/validation");dir.create(plot_dir,recursive=TRUE,showWarnings=FALSE)
observed <- dplyr::distinct(annual,sex,period,observed)
plot_data <- dplyr::filter(annual,model=="informed",trend=="freeze")
p <- ggplot2::ggplot(plot_data,ggplot2::aes(period,prediction,colour=rule))+ggplot2::geom_line()+
  ggplot2::geom_point(data=observed,ggplot2::aes(period,observed),inherit.aes=FALSE,colour="black")+
  ggplot2::facet_wrap(~sex,scales="free_y")+ggplot2::labs(x="Year",y="Lung cancer deaths, ages 35–84",colour="Prevalence rule")+
  ggplot2::theme_bw(base_size=10)
for(ext in c("png","pdf")) ggplot2::ggsave(file.path(plot_dir,paste0("fig_temporal_validation.",ext)),p,width=9,height=4.5,dpi=180)
finish_run_record(run,fingerprint)
message("ANALYSIS_VALIDATION_COMPLETED ",run$run_dir)
