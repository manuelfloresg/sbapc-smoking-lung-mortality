# Replication implementation. Effective settings are supplied by configs/.

options(encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
this <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
lib <- Sys.getenv("BAPC_R_LIB",unset="")
if(nzchar(lib)) .libPaths(unique(c(lib,.libPaths())))
if(!requireNamespace("jsonlite",quietly=TRUE)) stop("Install the declared dependencies first.")
allowed <- "--verify-only"
if(any(!args %in% allowed)) stop("Only --verify-only is supported; new simulations are outside this workflow.")
verify_only <- "--verify-only" %in% args
rscript <- file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe" else "Rscript")
stopifnot(file.exists(rscript))
steps <- list()
call <- function(script,extra=character()) {
  if(verify_only) { message("WORKFLOW_NOT_EXECUTED ",script); return(invisible(NULL)) }
  message("WORKFLOW_STEP ",script)
  status <- system2(rscript,args=c("--vanilla",shQuote(file.path(root,script)),shQuote(extra)))
  if(status!=0L) stop("Step failed: ",script,"; preserve logs and inspect its run status before continuing.")
  steps[[length(steps)+1L]] <<- data.frame(script=script,status="complete",time_utc=format(Sys.time(),tz="UTC",usetz=TRUE))
}
model <- function(script,configuration) {
  config <- file.path(root,configuration)
  cfg <- jsonlite::fromJSON(config)
  run <- file.path(root,"run_outputs",cfg$run_id)
  status_file <- file.path(run,"metadata/execution_status.json")
  current <- FALSE
  if(file.exists(status_file)) {
    state <- jsonlite::fromJSON(status_file)$status
    if(identical(state,"running")) stop("Run already marked running: ",cfg$run_id,". Check the active process before resuming.")
    if(identical(state,"complete")) {
      fp <- read.csv(file.path(run,"metadata/input_code_fingerprint.csv"),stringsAsFactors=FALSE)
      files <- file.path(root,fp$file)
      current <- all(file.exists(files)) && identical(unname(tools::md5sum(files)),as.character(fp$md5))
      if(!current) stop("Completed run dependencies changed: ",cfg$run_id,". Use a new run_id.")
    }
  }
  if(current) {
    message("WORKFLOW_VERIFIED_COMPLETED_RUN ",cfg$run_id)
    steps[[length(steps)+1L]] <<- data.frame(script=script,status="verified_complete_reused",time_utc=format(Sys.time(),tz="UTC",usetz=TRUE))
  } else if(verify_only) stop("No verified complete run for: ",cfg$run_id) else call(script,config)
}
call("scripts/prepare_data.R")
model("scripts/reproduce_uruguay.R","configs/application.json")
call("scripts/generate_survey_overview.R",file.path(root,"configs/application.json"))
call("scripts/generate_cohort_diagnostics.R",file.path(root,"configs/application.json"))
model("scripts/reproduce_validation.R","configs/validation_2016.json")
for(year in c(1998,1952)) model("scripts/reproduce_mortality_window.R",paste0("configs/mortality_window_",year,".json"))
model("scripts/reproduce_external_input_sensitivity.R","configs/external_input_sensitivity.json")
model("scripts/reproduce_simulation_products.R","configs/simulation_products.json")
call("scripts/export_validation_tables.R")
call("scripts/generate_lexis.R")
call("scripts/generate_lung_rate_diagnostics.R",file.path(root,"configs/application.json"))
call("scripts/generate_reference_mortality_plot.R")
for(configuration in c("application.json","validation_2016.json","mortality_window_1998.json","mortality_window_1952.json","external_input_sensitivity.json","simulation_products.json"))
  call("scripts/publish_outputs.R",file.path(root,"configs",configuration))

# Apply the joint conditional mortality intervals after the original products.
conditional_config <- file.path(root,"configs/conditional_bands.json")
conditional_cfg <- jsonlite::fromJSON(conditional_config)
conditional_run <- file.path(root,"run_outputs",conditional_cfg$run_id)
if(verify_only) {
  state <- jsonlite::fromJSON(file.path(conditional_run,"execution_status.json"))
  publication <- jsonlite::fromJSON(file.path(conditional_run,"publication_status.json"))
  previous <- jsonlite::fromJSON(file.path(conditional_run,"dependency_fingerprint.json"))
  current <- list(config_md5=unname(tools::md5sum(conditional_config)),
    sampler_md5=unname(tools::md5sum(file.path(root,"code/conditional_mortality.R"))),
    entry_md5=unname(tools::md5sum(file.path(root,"scripts/reproduce_conditional_bands.R"))),
    source_cache_md5=unname(tools::md5sum(file.path(root,"run_outputs",conditional_cfg$source_run_id,"cache/application_results.rds"))))
  stopifnot(identical(previous,current),identical(state$status,"complete"),isTRUE(state$precision_pass),
            identical(publication$status,"complete"),isTRUE(publication$all_publication_rows_pass))
  message("WORKFLOW_VERIFIED_COMPLETED_RUN ",conditional_cfg$run_id)
  steps[[length(steps)+1L]] <- data.frame(script="scripts/reproduce_conditional_bands.R",status="verified_complete_reused",time_utc=format(Sys.time(),tz="UTC",usetz=TRUE))
} else {
  conditional_status <- file.path(conditional_run,"execution_status.json")
  if(file.exists(conditional_status) && identical(jsonlite::fromJSON(conditional_status)$status,"running"))
    stop("Conditional mortality run marked running; inspect the active process before resuming.")
  call("scripts/reproduce_conditional_bands.R",c("--config",conditional_config))
}
call("scripts/publish_conditional_bands.R",c("--run-dir",conditional_run))
dir.create(file.path(root,"output/provenance"),recursive=TRUE,showWarnings=FALSE)
write.csv(do.call(rbind,steps),file.path(root,"output/provenance",if(verify_only)"verified_completed_runs.csv"else"workflow_steps.csv"),row.names=FALSE)
message(if(verify_only)"COMPLETED_RUN_FINGERPRINTS_VERIFIED; no postprocessing or fitting executed."else"REVISED_PAPER_WORKFLOW_COMPLETE; no new simulation replicates or full uncertainty propagation; publication is separate.")
