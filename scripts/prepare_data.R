# Replication implementation. Effective settings are supplied by configs/.

options(encoding="UTF-8",warn=1)
if(.Platform$OS.type=="windows") try(Sys.setlocale("LC_CTYPE","English_United States.utf8"),silent=TRUE)

prepare_analysis_inputs <- function(root,config_file="configs/application.json") {
  root <- normalizePath(root,winslash="/",mustWork=TRUE)
  local_lib <- Sys.getenv("BAPC_R_LIB",unset="")
  if(nzchar(local_lib)) .libPaths(unique(c(local_lib,.libPaths())))
  if(!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite before preparing replication data.")
  cfg <- jsonlite::fromJSON(file.path(root,config_file),simplifyVector=TRUE)
  stopifnot(cfg$schema_version==1L,cfg$history_start==1998L,cfg$history_end==2022L,
    cfg$data$incidence=="data/analysis_ready/uruguay_incidence_smooth_1998_2022.csv")
  source(file.path(root,"preprocessing/prepare_uruguay_data.R"),local=TRUE,encoding="UTF-8")
  summary <- prepare_replication_data(root,origin=2016L)
  source(file.path(root,"preprocessing/verify_data.R"),local=TRUE,encoding="UTF-8")
  checks <- verify_replication_data(root,verify_hashes=TRUE)
  jsonlite::write_json(list(configuration=config_file,application_run_id=cfg$run_id,
    historical_window=c(cfg$history_start,cfg$history_end),validation_origin=2016L,
    data_only=TRUE,statistical_estimation_executed=FALSE,checks_passed=nrow(checks)),
    file.path(root,"data/metadata/preprocessing_application_config.json"),auto_unbox=TRUE,pretty=TRUE)
  print(summary)
  cat("DATA_PREPARATION_COMPLETE; checks=",nrow(checks),"; INLA estimates=0\n",sep="")
  invisible(list(summary=summary,checks=checks))
}

if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  root <- if(length(args)) args[[1]] else dirname(dirname(normalizePath(file,winslash="/",mustWork=TRUE)))
  prepare_analysis_inputs(root)
}
