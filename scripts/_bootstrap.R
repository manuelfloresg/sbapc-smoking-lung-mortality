# Replication implementation. Effective settings are supplied by configs/.

options(encoding="UTF-8",warn=1)
if (.Platform$OS.type=="windows") try(Sys.setlocale("LC_CTYPE","English_United States.utf8"),silent=TRUE)

replication_root_from_cli <- function() {
  arg <- commandArgs(trailingOnly=FALSE)
  file <- sub("^--file=","",arg[grepl("^--file=",arg)][1])
  if (!length(file) || is.na(file)) stop("Run this entry point with Rscript --vanilla.")
  normalizePath(file.path(dirname(file),".."),winslash="/",mustWork=TRUE)
}

configure_analysis_run <- function(root,config_file) {
  root <- normalizePath(root,winslash="/",mustWork=TRUE)
  entry <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  entry_script <- if(length(entry)) normalizePath(sub("^--file=","",entry[[1]]),winslash="/",mustWork=TRUE) else character()
  local_lib <- Sys.getenv("BAPC_R_LIB",unset="")
  if(nzchar(local_lib)) .libPaths(unique(c(local_lib,.libPaths())))
  if(!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite before running replication.")
  cfg <- jsonlite::fromJSON(config_file,simplifyVector=TRUE)
  stopifnot(cfg$schema_version==1L,grepl("^[a-zA-Z0-9_-]+$",cfg$run_id))
  resolve <- function(relative) {
    if(grepl("^[A-Za-z]:|^/|(^|[/\\\\])[.][.]([/\\\\]|$)",relative)) stop("Expected a package-relative path: ",relative)
    normalizePath(file.path(root,relative),winslash="/",mustWork=FALSE)
  }
  paths <- lapply(cfg$data,resolve)
  input_files <- as.character(unlist(paths,use.names=FALSE))
  if(length(input_files) && any(!file.exists(input_files))) stop("Missing analysis-ready input(s): ",paste(input_files[!file.exists(input_files)],collapse=", "))
  run_dir <- resolve(file.path("run_outputs",cfg$run_id))
  dir.create(run_dir,recursive=TRUE,showWarnings=FALSE)
  tmp <- Sys.getenv("BAPC_TASK_TMP",unset="")
  if(!nzchar(tmp)) tmp <- file.path(tempdir(),"sbapc")
  tmp <- normalizePath(tmp,winslash="/",mustWork=FALSE)

  if(.Platform$OS.type=="windows" && nchar(tmp)>95) stop("Set BAPC_TASK_TMP to a short, writable directory outside synced folders.")
  dir.create(tmp,recursive=TRUE,showWarnings=FALSE)
  Sys.setenv(BAPC_INLA_TMPDIR=tmp,BAPC_RESULTS_DIR=file.path(run_dir,"results"),
    BAPC_URUGUAY_OUT_BASE=file.path(run_dir,"generated"),TMPDIR=tmp,TMP=tmp,TEMP=tmp,
    OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
  options(BAPC_PATH_MORT_CSV=paths$mortality,BAPC_PATH_POP_DTA=paths$population,
    BAPC_PATH_PREV_DTA=paths$prevalence,BAPC_PATH_INC_CSV=paths$incidence)
  assign("project_root",file.path(root,"code"),envir=.GlobalEnv)
  setwd(file.path(root,"code"))
  source("runs/_source_all.R",local=.GlobalEnv,encoding="UTF-8")
  unknown <- names(cfg$model_settings)[!vapply(names(cfg$model_settings),exists,logical(1),envir=.GlobalEnv,inherits=FALSE)]
  if(length(unknown)) stop("Unknown model control(s): ",paste(unknown,collapse=", "))
  for(name in names(cfg$model_settings)) assign(name,cfg$model_settings[[name]],envir=.GlobalEnv)
  assign("PERIOD_M_MIN",as.integer(cfg$history_start),envir=.GlobalEnv)
  assign("PERIOD_M_MAX",as.integer(cfg$history_end),envir=.GlobalEnv)
  assign("PREV_BASE_YEAR",as.integer(cfg$history_end),envir=.GlobalEnv)
  assign("PROJ_TO",as.integer(cfg$projection_ceiling),envir=.GlobalEnv)
  set.seed(cfg$seed)
  list(root=root,config=cfg,config_file=normalizePath(config_file,winslash="/"),
       run_dir=run_dir,paths=paths,tmp=tmp,entry_script=entry_script)
}

run_fingerprint <- function(run) {
  files <- c(run$config_file,unlist(run$paths),
    list.files(file.path(run$root,"code"),pattern="[.]R$",recursive=TRUE,full.names=TRUE),
    file.path(run$root,"scripts/_bootstrap.R"),run$entry_script)
  files <- sort(unique(normalizePath(files,winslash="/",mustWork=TRUE)))
  data.frame(file=substring(files,nchar(run$root)+2),md5=unname(tools::md5sum(files)))
}

begin_run_record <- function(run) {
  dir.create(file.path(run$run_dir,"metadata"),showWarnings=FALSE)
  fingerprint <- run_fingerprint(run)
  file <- file.path(run$run_dir,"metadata","input_code_fingerprint.csv")
  if(file.exists(file)) {
    previous <- read.csv(file,stringsAsFactors=FALSE)
    same_files <- setequal(previous$file,fingerprint$file) && nrow(previous)==nrow(fingerprint)
    previous <- previous[match(fingerprint$file,previous$file),,drop=FALSE]
    if(!same_files || anyNA(previous$md5) || any(previous$md5!=fingerprint$md5))
      stop("Inputs, code or configuration changed. Use a new run_id to preserve earlier results.")
  } else write.csv(fingerprint,file,row.names=FALSE)
  jsonlite::write_json(run$config,file.path(run$run_dir,"metadata","executed_config.json"),auto_unbox=TRUE,pretty=TRUE)
  writeLines(capture.output(sessionInfo()),file.path(run$run_dir,"metadata","session_info.txt"))
  jsonlite::write_json(list(status="running",started_utc=format(Sys.time(),tz="UTC",usetz=TRUE),
    R=R.version.string,INLA=as.character(packageVersion("INLA")),temporary_directory=run$tmp),
    file.path(run$run_dir,"metadata","execution_status.json"),auto_unbox=TRUE,pretty=TRUE)
  invisible(fingerprint)
}

finish_run_record <- function(run,fingerprint) {
  now <- run_fingerprint(run)
  previous <- fingerprint[match(now$file,fingerprint$file),,drop=FALSE]
  stopifnot(nrow(now)==nrow(previous),!anyNA(previous$md5),all(now$md5==previous$md5))
  jsonlite::write_json(list(status="complete",finished_utc=format(Sys.time(),tz="UTC",usetz=TRUE)),
    file.path(run$run_dir,"metadata","execution_status.json"),auto_unbox=TRUE,pretty=TRUE)
}

compact_fit_cache <- function(result) {
  for(sx in c("resM","resF")) {
    if(is.null(result[[sx]])) next
    for(field in c("fit_prev","fit_bapc","fit_anchor","fit_anchor_noP"))
      result[[sx]][[field]] <- clean_res_inla(result[[sx]][[field]])
    result[[sx]]$inc_fit$fit <- clean_res_inla(result[[sx]]$inc_fit$fit)
    result[[sx]]$inc_fit_bapc$fit <- clean_res_inla(result[[sx]]$inc_fit_bapc$fit)
  }
  result
}
