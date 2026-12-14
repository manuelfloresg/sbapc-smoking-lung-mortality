# Replication implementation. Effective settings are supplied by configs/.

args <- commandArgs(trailingOnly=TRUE)
this_file <- sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))][1])
root <- normalizePath(file.path(dirname(this_file),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"scripts","_bootstrap.R"),encoding="UTF-8")
config_file <- if(length(args)) normalizePath(args[[1]],winslash="/",mustWork=TRUE) else file.path(root,"configs","application.json")
run <- configure_analysis_run(root,config_file)
source(file.path(project_root,"runs","uruguay_products.R"),encoding="UTF-8")

for(name in names(run$config$model_settings)) assign(name,run$config$model_settings[[name]],envir=.GlobalEnv)
PERIOD_M_MIN <- as.integer(run$config$history_start); PERIOD_M_MAX <- as.integer(run$config$history_end)
PREV_BASE_YEAR <- PERIOD_M_MAX; PROJ_TO <- as.integer(run$config$projection_ceiling)
URUGUAY_SCENARIOS <- run$config$policy_scenarios
fingerprint <- begin_run_record(run)
dir.create(file.path(run$run_dir,"cache"),showWarnings=FALSE)
dir.create(file.path(run$run_dir,"tables"),showWarnings=FALSE)
options(error=function() {
  jsonlite::write_json(list(status="failed",message=geterrmessage(),time_utc=format(Sys.time(),tz="UTC",usetz=TRUE)),
    file.path(run$run_dir,"metadata","execution_status.json"),auto_unbox=TRUE,pretty=TRUE)
  q("no",status=1L)
})

pack_run <- function(result,cfg,scenario) {
  cause <- cfg$cause_id[[1]];label <- cfg$label[[1]]
  attr(result,"cause_id") <- cause;attr(result,"label") <- label;attr(result,"scenario") <- scenario
  list(scenario=scenario,cause_id=cause,label=label,res=result,
    params_tbl=dplyr::mutate(pack_params(result,cause,label),scenario=scenario,.before=1),
    proj_tbl=dplyr::mutate(pack_proj(result,cause,label),scenario=scenario,.before=1),
    horizon_tbl=dplyr::mutate(pack_horizon(result,cause,label),scenario=scenario,.before=1))
}
prev_config <- function(scenario) get_prev_config(scenario=scenario,
  base_year=run$config$history_end,cc_window=run$config$cc_window,cc_damping=run$config$cc_damping)

all_policy <- list();lung_references <- NULL;site_status <- list();method_rows <- list()
for(i in seq_len(nrow(causes))) {
  cfg <- causes[i,];id <- cfg$cause_id[[1]]
  message("ANALYSIS_SITE_START ",id," ",format(Sys.time(),usetz=TRUE))
  inputs <- build_inputs_real_cause(cfg)
  expected_sexes <- sort(unique(as.character(inputs$inc_hist_tbl$sex)))
  cache <- file.path(run$run_dir,"cache",paste0(id,"_frozen.rds"))
  started <- Sys.time()
  if(file.exists(cache)) {
    baseline <- readRDS(cache)
    cache_used <- TRUE
  } else {
    baseline <- if(length(expected_sexes)==1L) run_pipeline_single_sex_from_inputs(
      inputs=inputs,cfg_row=cfg,sex_sel=expected_sexes[[1]],prev_cfg=prev_config("freeze"),
      gammaP_method="freeze",trend_type="level",sd_theta_IP=2,emit_prev_diag_console=FALSE) else
      run_pipeline_both_from_inputs(inputs=inputs,cfg_row=cfg,prev_cfg=prev_config("freeze"),
      gammaP_method="freeze",trend_type="level",sd_theta_IP=2,emit_prev_diag_console=FALSE,emit_prev_diag_write=FALSE)
    for(sx in expected_sexes) stopifnot(!is.null(baseline[[paste0("res",sx)]]))
    baseline <- compact_fit_cache(baseline)
    saveRDS(baseline,cache)
    cache_used <- FALSE
  }
  base_pack <- pack_run(baseline,cfg,"freeze")
  policies <- list(freeze=base_pack)
  for(scenario in setdiff(URUGUAY_SCENARIOS,"freeze")) {
    result <- .rebuild_scenario_freeze_benchmark(res_base=baseline,inputs=inputs,cfg_row=cfg,
      prev_cfg_scen=prev_config(scenario),overwrite_main=TRUE)$res_scen
    policies[[scenario]] <- pack_run(result,cfg,scenario)
  }
  all_policy[[id]] <- policies[URUGUAY_SCENARIOS]
  if(id=="lung") {
    lung_references <- list(freeze=base_pack)
    for(scenario in run$config$lung_reference_scenarios) {
      result <- .rebuild_scenario_freeze_benchmark(res_base=baseline,inputs=inputs,cfg_row=cfg,
        prev_cfg_scen=prev_config(scenario),overwrite_main=TRUE)$res_scen
      lung_references[[scenario]] <- pack_run(result,cfg,scenario)
    }
  }
  for(sx in expected_sexes) {
    one <- baseline[[paste0("res",sx)]]
    stopifnot(one$diag$last_hist_year==run$config$history_end,
      one$inc_fit$last_year_inc==run$config$history_end,
      !anyNA(one$inc_fit$rates_all_full$age_id))
    method_rows[[paste(id,sx)]] <- dplyr::mutate(one$diag$method_policy_table,cause_id=id,sex=sx,.before=1)
  }
  site_status[[id]] <- data.frame(cause_id=id,sexes=paste(expected_sexes,collapse=","),
    cache_used=cache_used,elapsed_seconds=as.numeric(difftime(Sys.time(),started,units="secs")),status="complete")
  readr::write_csv(dplyr::bind_rows(site_status),file.path(run$run_dir,"metadata","site_status.csv"))
  message("ANALYSIS_SITE_END ",id)
  gc(verbose=FALSE)
}
stopifnot(setequal(names(all_policy),causes$cause_id),!is.null(lung_references))
readr::write_csv(dplyr::bind_rows(method_rows),file.path(run$run_dir,"metadata","operative_model_policy.csv"))
readr::write_csv(multisite_projection_long(all_policy),file.path(run$run_dir,"tables","all_sites_policy_projections.csv"))
readr::write_csv(multisite_horizon_long(all_policy),file.path(run$run_dir,"tables","all_sites_horizons.csv"))
reference_long <- dplyr::bind_rows(lapply(names(lung_references),function(nm)lung_references[[nm]]$proj_tbl))
readr::write_csv(reference_long,file.path(run$run_dir,"tables","lung_reference_projections.csv"))

export_uruguay_fit_diagnostics_compact <- function(run_list,
  csv_out=file.path(OUT_APPENDIXD,"tab_uruguay_fit_diagnostics_compact.csv"),
  tex_out=file.path(OUT_APPENDIXD,"tab_uruguay_fit_diagnostics_compact.tex")) {
  fs <- dplyr::select(build_uruguay_fit_diagnostics_compact(run_list),-BT_RMSE)
  readr::write_csv(fs,csv_out)
  row_end <- paste0(intToUtf8(92),intToUtf8(92))
  lines <- c(latex_open("lllrrr"),paste("Sex & Layer & Estimator & $\\Delta$WAIC & $\\Delta$DIC & dLCPO",row_end),"\\midrule")
  for(j in seq_len(nrow(fs))) {
    z <- fs[j,]
    lines <- c(lines,paste(sprintf("%s & %s & %s & %s & %s & %s",latex_escape(z$sex_label),
      latex_escape(z$model_family),latex_escape(z$estimator),fmt_num(z$delta_WAIC,1),fmt_num(z$delta_DIC,1),fmt_num(z$dLCPO,1)),row_end))
  }
  writeLines(c(lines,latex_close()),tex_out,useBytes=TRUE)
}
export_uruguay_products(all_policy$lung,inputs=build_inputs_real_cause(dplyr::filter(causes,cause_id=="lung")))
export_multisite_stack_products(list(runs=all_policy,failures=tibble::tibble()))
saveRDS(list(policy=all_policy,lung_references=lung_references),file.path(run$run_dir,"cache","application_results.rds"))
finish_run_record(run,fingerprint)
message("ANALYSIS_APPLICATION_COMPLETED ",run$run_dir)
