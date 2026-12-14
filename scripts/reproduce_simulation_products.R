# Replication implementation. Effective settings are supplied by configs/.

args<-commandArgs(trailingOnly=TRUE)
this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),winslash="/",mustWork=TRUE)
root<-normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"scripts/_bootstrap.R"),encoding="UTF-8")
config<-if(length(args))normalizePath(args[1],winslash="/",mustWork=TRUE)else file.path(root,"configs/simulation_products.json")
run<-configure_analysis_run(root,config)
Sys.setenv(BAPC_OUT_BASE=file.path(run$run_dir,"generated"),BAPC_N_SEEDS="200",BAPC_FIG_FORMAT="pdf")
source(file.path(project_root,"runs/replication_diagnostics.R"),encoding="UTF-8")
inla_tag<-function(...)stop("Simulation-products workflow forbids model fitting")
run_single_seed_replication<-function(...)stop("Simulation-products workflow forbids new replicates")
simulate_PIM_data<-function(...)stop("Simulation-products workflow uses packaged truth; no DGP regeneration")
fingerprint<-begin_run_record(run)
options(error=function(){jsonlite::write_json(list(status="failed",message=geterrmessage()),file.path(run$run_dir,"metadata/execution_status.json"),auto_unbox=TRUE,pretty=TRUE);q("no",status=1L)})
spec<-readRDS(run$paths$spec_metrics);miss<-readRDS(run$paths$misspec_metrics);oracle<-readRDS(run$paths$oracle_metrics)
for(data in list(spec,miss,oracle))stopifnot(setequal(data$metrics$seed,1:200),setequal(as.character(data$metrics$scenario),CANONICAL_SCENS))
savefig<-function(g,section,stem,width,height){
 folder<-file.path(run$run_dir,"generated",section);dir.create(folder,recursive=TRUE,showWarnings=FALSE)
 for(ext in c("pdf","png"))ggplot2::ggsave(file.path(folder,paste0(stem,".",ext)),g,width=width,height=height,dpi=170,bg="white",device=if(ext=="pdf")grDevices::cairo_pdf else "png")
}
total<-build_mortality_scenario_effects(data=spec,sex_scope="total")
bysex<-build_mortality_scenario_effects(data=spec,sex_scope="by_sex")
miss_total<-build_mortality_scenario_effects(data=miss,sex_scope="total")
oracle_total<-build_mortality_scenario_effects(data=oracle,sex_scope="total")
readr::write_csv(summarise_cumulative_scenario_recovery(total),file.path(OUT_SEC4,"tab_cumulative_scenario_recovery_source.csv"))
export_cumulative_scenario_recovery_table(summarise_cumulative_scenario_recovery(total))
savefig(plot_scenario_effect_recovery(total,include_models=unname(MODEL_LABELS[c("sbapc","bapc")])),"section4","fig_scenario_effect_recovery",8,6)
savefig(plot_scenario_effect_recovery(bysex,include_models=unname(MODEL_LABELS[c("sbapc","sbapc_no_prev","bapc")])),"appendixC","fig_scenario_effect_recovery_bysex",10,7)
chain<-readr::read_csv(run$paths$chain_summary,show_col_types=FALSE);export_chain_recovery_table(chain)
savefig(plot_support_window_comparison(total,oracle_total,include_band=TRUE),"appendixC","fig_support_window_comparison",8,6)
export_support_window_table(summarise_support_window_comparison(total,oracle_total))
both<-dplyr::bind_rows(total,miss_total)
savefig(plot_misspecification_scenario_recovery(both),"appendixC","fig_misspecification_scenario_recovery",10,7)
export_misspecification_summary_table(summarise_misspecification_summary(both))
plot_df<-spec$metrics|>dplyr::mutate(scenario_f=factor(scenario,levels=c("up1pc","freeze","down1pc","quit"),labels=SCEN_LABELS),sex_label=factor(sex_public_label(sex),levels=c("Male","Female")))
g<-ggplot2::ggplot(plot_df,ggplot2::aes(scenario_f,proj_bias,fill=scenario_f))+ggplot2::geom_boxplot(alpha=.7)+ggplot2::facet_wrap(~sex_label)+
 ggplot2::scale_fill_manual(values=stats::setNames(unname(SCEN_COLORS[names(SCEN_LABELS)]),unname(SCEN_LABELS)))+
 ggplot2::labs(x="Scenario",y="Bias of projected mortality levels (%)")+theme_paper_main(base_size=10)+ggplot2::theme(legend.position="none")
savefig(g,"appendixC","fig_bias_distributions",8,4.5)
inc<-spec$inc[spec$inc$period>2022,];inc$horizon<-inc$period-2022;inc$error<-100*abs(inc$rel_error)
err<-stats::aggregate(cbind(error,support_frac)~horizon,inc,mean)
cross<-c(which(err$support_frac<.5)[1],which(err$support_frac<.33)[1]);cross<-err$horizon[cross[!is.na(cross)]]
g<-ggplot2::ggplot(err,ggplot2::aes(horizon,error))+ggplot2::geom_line(colour="#1565C0",linewidth=.8)+
 ggplot2::geom_vline(xintercept=cross,linetype="dashed",colour="grey50")+ggplot2::expand_limits(y=0)+
 ggplot2::labs(x="Projection horizon (years)",y="Mean absolute relative incidence error (%)")+theme_paper_main(base_size=10)
savefig(g,"appendixC","fig_incidence_point_error_horizon",7,4.2)
readr::write_csv(err,file.path(OUT_APPENDIX,"fig_incidence_point_error_horizon_data.csv"))
map<-readr::read_csv(run$paths$transmission_example,show_col_types=FALSE)
levels<-c("Truth","Observed-window SBAPC","Full-support SBAPC");map$series<-factor(map$series,levels=levels)
map$metric<-factor(map$metric,levels=c("Current smoking","Effective exposure","Incident cases","Annual deaths"))
map$scenario<-factor(map$scenario,levels=SCEN_LABELS[c("up1pc","freeze","down1pc","quit")])
g<-ggplot2::ggplot(map,ggplot2::aes(period,value,colour=series))+
 ggplot2::geom_line(linewidth=.55)+ggplot2::geom_vline(xintercept=2022,linetype="dotted",colour="grey60")+
 ggplot2::facet_grid(metric~scenario,scales="free_y")+ggplot2::scale_colour_manual(values=stats::setNames(c("black","#D32F2F","#1565C0"),levels))+
 ggplot2::labs(x="Year",y=NULL,colour="Series")+theme_paper_main(base_size=9)+ggplot2::theme(legend.position="bottom")
savefig(g,"section4","fig_transmission_map_support_compare_seed4_M",11,8)
example<-readr::read_csv(run$paths$illustrative_seed9,show_col_types=FALSE)
example$Series<-factor(example$Series,levels=unname(MODEL_LABELS[c("truth","sbapc","sbapc_no_prev","bapc")]))
g<-ggplot2::ggplot(example,ggplot2::aes(period,Deaths,colour=Series,linetype=Series))+ggplot2::geom_line(linewidth=.7)+
 ggplot2::geom_vline(xintercept=2022,linetype="dotted",colour="grey50")+ggplot2::facet_wrap(~sex,scales="free_y")+
 ggplot2::scale_colour_manual(values=MODEL_COLORS)+ggplot2::scale_linetype_manual(values=MODEL_LINETYPES)+
 ggplot2::labs(x="Year",y="Annual deaths",colour="Series",linetype="Series")+theme_paper_main(base_size=10)+ggplot2::theme(legend.position="bottom")
savefig(g,"appendixC","fig_case_study_illustrative_s9",9,5)
readr::write_csv(spec$metrics,file.path(OUT_APPENDIX,"simulation_point_metrics.csv"))
jsonlite::write_json(list(seeds_each_design=200L,models_fitted=0L,new_simulation_replicates=0L,
 estimator="Supplied plug-in simulation estimates",uncertainty="Cross-seed dispersion, separate from conditional mortality posterior intervals",
 point_error_diagnostic="Mean incidence point error by horizon, not interval coverage"),file.path(run$run_dir,"metadata/simulation_scope.json"),auto_unbox=TRUE,pretty=TRUE)
products<-list.files(file.path(run$run_dir,"generated"),recursive=TRUE,full.names=TRUE)
write.csv(data.frame(artifact=substring(products,nchar(root)+2),generator="scripts/reproduce_simulation_products.R",md5=unname(tools::md5sum(products))),file.path(run$run_dir,"metadata/simulation_artifacts.csv"),row.names=FALSE)
finish_run_record(run,fingerprint);message("SIMULATION_PRODUCTS_COMPLETE_NO_FITS_NO_NEW_REPLICATES")
