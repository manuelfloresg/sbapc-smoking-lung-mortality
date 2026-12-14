# Replication implementation. Effective settings are supplied by configs/.

args<-commandArgs(trailingOnly=TRUE)
this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),winslash="/",mustWork=TRUE)
root<-normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
lib<-Sys.getenv("BAPC_R_LIB");if(nzchar(lib)).libPaths(c(lib,.libPaths()))
stopifnot(requireNamespace("dplyr",quietly=TRUE),requireNamespace("ggplot2",quietly=TRUE),requireNamespace("jsonlite",quietly=TRUE))
cfgfile<-if(length(args))normalizePath(args[1],winslash="/",mustWork=TRUE)else file.path(root,"configs/application.json")
cfg<-jsonlite::fromJSON(cfgfile);cache<-file.path(root,"run_outputs",cfg$run_id,"cache/application_results.rds")
before<-unname(tools::md5sum(cache));z<-readRDS(cache)
runs<-c(z$policy$lung,z$lung_references[setdiff(names(z$lung_references),names(z$policy$lung))]);rm(z);gc()
rows<-list();origins<-list()
for(sc in names(runs))for(sex in c("M","F")){
  r<-runs[[sc]]$res[[paste0("res",sex)]];d<-r$mort_anchor_data_cond;p<-r$mort_anchor_pred_detail
  stopifnot(nrow(d)==nrow(p),identical(as.numeric(d$period),as.numeric(p$period)),all(d$age==p$period-p$cohort_true))
  use<-d$period<=2048L&d$period>=1998L
  mu<-ifelse(d$period<=2022L,d$deaths,p$mu_hat)
  rows[[paste(sc,sex)]]<-data.frame(scenario=sc,sex,age=d$age[use],year=d$period[use],population=d$E[use],deaths=mu[use],rate=1e5*mu[use]/d$E[use])
}
df<-dplyr::bind_rows(rows);stopifnot(all(is.finite(df$rate)),all(df$population>0))
origin<-df[df$scenario=="freeze"&df$year==2022L,]
weights<-stats::aggregate(population~age,origin,sum);weights$weight<-weights$population/sum(weights$population)
stopifnot(abs(sum(weights$weight)-1)<1e-12,setequal(weights$age,35:89))
df<-dplyr::left_join(df,weights[c("age","weight")],by="age")
annual<-df|>dplyr::group_by(scenario,sex,year)|>dplyr::summarise(deaths=sum(deaths),population=sum(population),crude_rate=1e5*deaths/population,standardized_rate=sum(rate*weight),.groups="drop")
out<-file.path(root,"output/supporting/rate_diagnostics");dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(df,file.path(out,"lung_single_age_rates.csv"),row.names=FALSE)
write.csv(weights,file.path(out,"standard_2022_population_weights.csv"),row.names=FALSE)
write.csv(annual,file.path(out,"lung_crude_standardized_rates.csv"),row.names=FALSE)
write.csv(annual[annual$year %in% c(2022,2030,2040,2048),],file.path(out,"lung_selected_rate_values.csv"),row.names=FALSE)
show<-c("freeze","up1pc","down1pc","quit","cohort_continuation")
names_sc<-c(freeze="Frozen prevalence",up1pc="Up 1% p.a.",down1pc="Down 1% p.a.",quit="Quit",cohort_continuation="Cohort continuation")
colours<-c("Frozen prevalence"="#333333","Up 1% p.a."="#D73027","Down 1% p.a."="#00796B","Quit"="#512DA8","Cohort continuation"="#0072B2")
annual$sex_label<-factor(annual$sex,levels=c("M","F"),labels=c("Male","Female"))
future<-annual[annual$scenario %in% show&annual$year>=2022,];future$scenario_label<-factor(names_sc[future$scenario],levels=names_sc)
historical<-annual[annual$scenario=="freeze"&annual$year<=2022,]
p<-ggplot2::ggplot(future,ggplot2::aes(year,standardized_rate,colour=scenario_label,linetype=scenario_label))+
 ggplot2::geom_line(linewidth=.65)+ggplot2::geom_line(data=historical,ggplot2::aes(year,standardized_rate),inherit.aes=FALSE,colour="black",linewidth=.6)+
 ggplot2::geom_vline(xintercept=2022,linetype="dotted",colour="grey50")+ggplot2::facet_wrap(~sex_label,scales="free_y")+
 ggplot2::scale_colour_manual(values=colours)+ggplot2::scale_linetype_manual(values=c("solid","solid","solid","solid","longdash"))+
 ggplot2::labs(x="Year",y="Age-standardized deaths per 100,000 (ages 35-89)",colour=NULL,linetype=NULL)+ggplot2::theme_bw(base_size=10)+
 ggplot2::theme(legend.position="bottom",legend.text=ggplot2::element_text(size=8))+ggplot2::guides(colour=ggplot2::guide_legend(nrow=2),linetype=ggplot2::guide_legend(nrow=2))
df$sex_label<-factor(df$sex,levels=c("M","F"),labels=c("Male","Female"));df$scenario_label<-factor(names_sc[df$scenario],levels=names_sc)
one<-df[df$scenario %in% show&df$age %in% c(40,55,70,85),]
q<-ggplot2::ggplot(one[one$year>=2022,],ggplot2::aes(year,rate,colour=scenario_label,linetype=scenario_label))+
 ggplot2::geom_line(linewidth=.55)+ggplot2::geom_line(data=one[one$scenario=="freeze"&one$year<=2022,],ggplot2::aes(year,rate),inherit.aes=FALSE,colour="black",linewidth=.5)+
 ggplot2::geom_vline(xintercept=2022,linetype="dotted",colour="grey50")+ggplot2::facet_grid(age~sex_label,scales="free_y")+
 ggplot2::scale_colour_manual(values=colours)+ggplot2::scale_linetype_manual(values=c("solid","solid","solid","solid","longdash"))+
 ggplot2::labs(x="Year",y="Age-specific deaths per 100,000",colour=NULL,linetype=NULL)+ggplot2::theme_bw(base_size=10)+
 ggplot2::theme(legend.position="bottom",legend.text=ggplot2::element_text(size=8))+ggplot2::guides(colour=ggplot2::guide_legend(nrow=2),linetype=ggplot2::guide_legend(nrow=2))
fig<-file.path(root,"output/figures/appendixD");dir.create(fig,recursive=TRUE,showWarnings=FALSE)
for(ext in c("pdf","png")){
 ggplot2::ggsave(file.path(fig,paste0("fig_uruguay_lung_standardized_rates.",ext)),p,width=8,height=4.3,dpi=170)
 ggplot2::ggsave(file.path(fig,paste0("fig_uruguay_lung_age_specific_rates.",ext)),q,width=8,height=9,dpi=170)
}
stopifnot(unname(tools::md5sum(cache))==before)
jsonlite::write_json(list(generator="scripts/generate_lung_rate_diagnostics.R",source_cache=substring(cache,nchar(root)+2),source_md5=before,
 config=substring(cfgfile,nchar(root)+2),config_md5=unname(tools::md5sum(cfgfile)),generator_md5=unname(tools::md5sum(this)),
 standard="Pooled male and female Uruguay2022 population at ages35-89, fixed for every sex/year/scenario; not an all-age WHO ASR",
 historical="Supplied PCLM single-age death input",future="Saved plug-in point mortality projections",new_fits=0L,posterior_draws=0L),file.path(out,"provenance.json"),auto_unbox=TRUE,pretty=TRUE)
message("LUNG_RATE_DIAGNOSTICS_COMPLETE_NO_NEW_FITS")
