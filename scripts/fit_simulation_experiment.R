# Replication implementation. Effective settings are supplied by configs/.

args <- commandArgs(trailingOnly=TRUE)
check_only <- "--check-only" %in% args
products_only <- "--products-only" %in% args
args <- args[!args %in% c("--check-only","--products-only")]
this_file <- sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))][1])
root <- normalizePath(file.path(dirname(this_file),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"scripts","_bootstrap.R"),encoding="UTF-8")
lib <- Sys.getenv("BAPC_R_LIB",unset="")
if(nzchar(lib)) .libPaths(unique(c(lib,.libPaths())))
if(!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite before running replication.")
if(!length(args)) stop("Supply an explicit simulation_experiment.json configuration or --check-only with that configuration.")
config_file <- if(length(args)) normalizePath(args[[1]],winslash="/",mustWork=TRUE) else file.path(root,"configs","simulation_experiment.json")
cfg <- jsonlite::fromJSON(config_file,simplifyVector=TRUE)
stopifnot(cfg$schema_version==1L,cfg$experiment=="annual_support_simulation",
  cfg$seed_count>=1L,cfg$seed_start>=1L,cfg$workers>=1L,
  cfg$seed_count==as.integer(cfg$seed_count),cfg$workers==as.integer(cfg$workers),
  identical(as.character(cfg$scenarios),c("freeze","up1pc","down1pc","quit")),
  cfg$history_start==1998L,cfg$history_end==2022L,cfg$projection_ceiling==2070L,
  cfg$products=="none",length(cfg$data)==0L)
seeds <- seq.int(as.integer(cfg$seed_start),length.out=as.integer(cfg$seed_count))
designs <- as.data.frame(cfg$designs,stringsAsFactors=FALSE)
stopifnot(nrow(designs)==3L,!anyDuplicated(designs$id),
  setequal(paste(designs$dgp,designs$information_set),
    c("spec_linear realistic","spec_linear oracle","misspec_tanh realistic")))
if(cfg$workers>1L && (cfg$parallel_port<1024L || cfg$parallel_port>65535L)) stop("Invalid explicit parallel port.")
if(any(names(cfg$dgp_arguments) %in% c("seed","dgp","scenario_name","prev_obs_period_min","prev_obs_period_max","prev_obs_age_min","prev_obs_age_max")))
  stop("DGP arguments must not override the design-specific information set or scenario.")
if(check_only) {
  cat("SIMULATION_CONFIG_VALID seeds=",length(seeds)," designs=",nrow(designs),
      " scenarios=",length(cfg$scenarios)," workers=",cfg$workers," products=",cfg$products,
      "; NO MODELS EXECUTED\n",sep="")
  quit(status=0)
}

scratch <- Sys.getenv("BAPC_TASK_TMP",unset="")
if(nzchar(scratch)) Sys.setenv(BAPC_TASK_TMP=file.path(scratch,"simulation"))
run <- configure_analysis_run(root,config_file)
Sys.setenv(BAPC_OUT_BASE=file.path(run$run_dir,"generated"),
  BAPC_N_SEEDS=as.character(max(seeds)),BAPC_FIG_FORMAT=cfg$figure_format)
source(file.path(project_root,"runs","replication_diagnostics.R"),encoding="UTF-8")

for(name in names(cfg$model_settings)) assign(name,cfg$model_settings[[name]],envir=.GlobalEnv)
PERIOD_M_MIN<-as.integer(cfg$history_start);PERIOD_M_MAX<-as.integer(cfg$history_end)
PREV_BASE_YEAR<-PERIOD_M_MAX;PROJ_TO<-as.integer(cfg$projection_ceiling)
CANONICAL_SEEDS<-seeds;CANONICAL_SCENS<-as.character(cfg$scenarios);CAUSE_ID<-"lung"
stopifnot(identical(GAMMAP_METHOD,"freeze"),identical(TREND_TYPE,"level"),
  INC_TREND_DEGREE==0L,INC_TREND_ON=="none",MORT_TREND_SCENARIO=="freeze",
  MORT_BAPC_TREND_SCENARIO=="continue",COHORT_FC_METHOD=="freeze",
  INC_COEF_FC_METHOD=="freeze",identical(PREV_EDGE_COMPLETION_MODE,"constant_boundary"))
fingerprint <- begin_run_record(run)
meta <- file.path(run$run_dir,"metadata")
log_file <- file.path(run$run_dir,"simulation_console.log")
log_connection <- file(log_file,open="at")
sink(log_connection,split=TRUE);sink(log_connection,type="message")
options(error=function() {
  jsonlite::write_json(list(status="failed",message=geterrmessage(),time_utc=format(Sys.time(),tz="UTC",usetz=TRUE)),
    file.path(meta,"execution_status.json"),auto_unbox=TRUE,pretty=TRUE)
  try(future::plan(future::sequential),silent=TRUE)
  q("no",status=1L)
})

expected_file <- function(design,seed,scenario,base_dir=OUT_BASE) {
  folder <- if(design$information_set=="oracle") "raw_data_oracle" else "raw_data"
  file.path(base_dir,folder,sprintf("res_%s_s%d_%s.rds",design$dgp,seed,scenario))
}
seed_times <- list();policy_rows<-list()
if(!products_only) {
  for(j in seq_len(nrow(designs))) {
    design <- designs[j,]
    raw <- if(design$information_set=="oracle") OUT_RAW_ORACLE else OUT_RAW
    message("SIMULATION_DESIGN_START ",design$id)
    task <- function(seed) {
      cached <- all(vapply(cfg$scenarios,function(sc)file.exists(expected_file(design,seed,sc)),logical(1))) && !isTRUE(cfg$force_rerun)
      start <- Sys.time()
      if(!cached) do.call(run_single_seed_replication,c(list(seed=seed,dgp=design$dgp,
        scens=as.character(cfg$scenarios),force_rerun=isTRUE(cfg$force_rerun),
        information_set=design$information_set,raw_dir=raw),cfg$dgp_arguments))
      data.frame(design=design$id,seed=seed,cache_used=cached,
        elapsed_seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
    }
    if(cfg$workers>1L) {

      future::plan(future::multisession,workers=as.integer(cfg$workers),port=as.integer(cfg$parallel_port))
      times <- future.apply::future_lapply(seeds,task,future.seed=TRUE)
      future::plan(future::sequential)
    } else times <- lapply(seeds,task)
    seed_times<-c(seed_times,times)
    readr::write_csv(dplyr::bind_rows(seed_times),file.path(meta,"seed_runtime.csv"))
    message("SIMULATION_DESIGN_END ",design$id)
  }
}
for(j in seq_len(nrow(designs))) {
  design<-designs[j,]
  for(seed in seeds) for(sc in cfg$scenarios) stopifnot(file.exists(expected_file(design,seed,sc)))
  representative<-readRDS(expected_file(design,seeds[1],"freeze"))
  for(sx in c("M","F")) {
    p<-representative[[paste0("res",sx)]]$diag$method_policy_table
    stopifnot(p$value[p$key=="gammaP_method"]=="freeze",p$value[p$key=="inc_include_trend"]=="FALSE")
    policy_rows[[paste(j,sx)]]<-dplyr::mutate(p,design=design$id,representative_seed=seeds[1],sex=sx,.before=1)
  }
}
readr::write_csv(dplyr::bind_rows(policy_rows),file.path(meta,"operative_model_policy.csv"))

finish_run_record(run,fingerprint)
message("SIMULATION_REPLICATION_COMPLETE ",run$run_dir)
sink(type="message");sink();close(log_connection)
