# Replication implementation. Effective settings are supplied by configs/.

started<-Sys.time();args<-commandArgs(trailingOnly=TRUE)
this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),winslash="/",mustWork=TRUE)
root<-normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
config<-if(length(args))normalizePath(args[1],winslash="/",mustWork=TRUE)else file.path(root,"configs/external_input_sensitivity.json")
source(file.path(root,"scripts/_bootstrap.R"),encoding="UTF-8");run<-configure_analysis_run(root,config)
source(file.path(project_root,"runs/uruguay_products.R"),encoding="UTF-8")
for(name in names(run$config$model_settings))assign(name,run$config$model_settings[[name]],envir=.GlobalEnv)
PERIOD_M_MIN<-run$config$history_start;PERIOD_M_MAX<-run$config$history_end;PREV_BASE_YEAR<-PERIOD_M_MAX;PROJ_TO<-run$config$projection_ceiling
stopifnot(!BT_ENABLE,PREV_BACKBONE=="freeze",MORT_TREND_SCENARIO=="freeze")
fingerprint<-begin_run_record(run)
options(error=function(){jsonlite::write_json(list(status="failed",message=geterrmessage()),file.path(run$run_dir,"metadata/execution_status.json"),auto_unbox=TRUE,pretty=TRUE);q("no",status=1L)})
INLA::inla.setOption(num.threads="1:1")
native<-list();base_inla_tag<-inla_tag;current_variant<-"baseline"
inla_tag<-function(tag,...){t0<-Sys.time();out<-base_inla_tag(tag,...);native[[length(native)+1L]]<<-data.frame(variant=current_variant,stage=tag,seconds=as.numeric(difftime(Sys.time(),t0,units="secs")));write.csv(dplyr::bind_rows(native),file.path(run$run_dir,"metadata/native_fit_times.csv"),row.names=FALSE);out}
raw<-file.path(run$run_dir,"variant_projections");dir.create(raw,showWarnings=FALSE)
specs<-external_input_sensitivity_specs();rows<-list();runtime<-list()
for(i in seq_len(nrow(specs))){
 spec<-specs[i,];current_variant<-spec$variant[[1]];file<-file.path(raw,paste0(current_variant,".csv"));t0<-Sys.time()
 if(file.exists(file)){
  data<-readr::read_csv(file,show_col_types=FALSE);cached<-TRUE
 }else if(current_variant=="baseline"){
  base<-readRDS(run$paths$baseline_fit);inputs<-build_inputs_real_cause(run_cfg$causes_tbl[1,])
  quit<-.rebuild_scenario_freeze_benchmark(base,inputs,run_cfg$causes_tbl[1,],get_prev_config(scenario="quit"),overwrite_main=TRUE)$res_scen
  pack<-function(res,scenario){attr(res,"cause_id")<-"lung";attr(res,"scenario")<-scenario;list(res=res,proj_tbl=dplyr::mutate(pack_proj(res,"lung","Lung"),scenario=scenario,.before=1),horizon_tbl=pack_horizon(res,"lung","Lung"))}
  runs<-list(freeze=pack(base,"freeze"),quit=pack(quit,"quit"))
  data<-extract_external_input_sensitivity_projection(runs,spec);readr::write_csv(data,file);cached<-TRUE
  rm(base,quit,runs,inputs);gc()
 }else{
  set.seed(run$config$seed+i);message("EXISTING_SENSITIVITY_START ",current_variant)
  runs<-with_external_input_variant(spec,run_uruguay_lung_rebuilt_all_scenarios(run_cfg=run_cfg,scenarios=c("freeze","quit"),save_raw_rds=FALSE))
  data<-extract_external_input_sensitivity_projection(runs,spec);readr::write_csv(data,file);cached<-FALSE
  rm(runs);gc()
 }
 stopifnot(setequal(data$scenario,c("freeze","quit")),setequal(data$sex,c("M","F")),all(is.finite(data$mean)))
 rows[[current_variant]]<-data;runtime[[current_variant]]<-data.frame(variant=current_variant,cache_used=cached,seconds=as.numeric(difftime(Sys.time(),t0,units="secs")))
 write.csv(dplyr::bind_rows(runtime),file.path(run$run_dir,"metadata/variant_times.csv"),row.names=FALSE)
}
data<-dplyr::bind_rows(rows);limit<-min(tapply(data$period,data$variant,max));data<-data[data$period<=limit,]
stopifnot(limit==2048L,nrow(data)==7L*2L*2L*26L)
csv<-file.path(OUT_APPENDIXD,"fig_uruguay_external_input_sensitivity_data.csv");readr::write_csv(data,csv)
summary<-summarise_external_input_sensitivity(data);export_external_input_sensitivity_table(summary)
products<-c(csv,file.path(OUT_APPENDIXD,c("tab_uruguay_external_input_sensitivity.csv","tab_uruguay_external_input_sensitivity.tex")))
write.csv(data.frame(artifact=substring(products,nchar(root)+2),generator="scripts/reproduce_external_input_sensitivity.R",md5=unname(tools::md5sum(products))),file.path(run$run_dir,"metadata/external_sensitivity_artifacts.csv"),row.names=FALSE)
jsonlite::write_json(list(variants=as.character(specs$variant),new_MC_replicates=0L,upstream_posterior_propagation=FALSE,
 baseline="Reused completed revised application fit and reconstructed quit points",native_fits_this_execution=length(native),
 wall_seconds=as.numeric(difftime(Sys.time(),started,units="secs"))),file.path(run$run_dir,"metadata/scope.json"),auto_unbox=TRUE,pretty=TRUE)
finish_run_record(run,fingerprint);message("EXISTING_EXTERNAL_SENSITIVITY_COMPLETE")
