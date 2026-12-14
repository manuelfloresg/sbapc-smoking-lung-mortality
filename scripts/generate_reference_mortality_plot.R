# Replication implementation. Effective settings are supplied by configs/.

args<-commandArgs(trailingOnly=TRUE)
this<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]),winslash="/",mustWork=TRUE)
root<-normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
lib<-Sys.getenv("BAPC_R_LIB");if(nzchar(lib)).libPaths(c(lib,.libPaths()))
cfgfile<-file.path(root,"configs/application.json");cfg<-jsonlite::fromJSON(cfgfile)
file<-file.path(root,"run_outputs",cfg$run_id,"tables/lung_reference_projections.csv")
df<-read.csv(file,stringsAsFactors=FALSE);df<-df[df$metric=="mortality"&df$series=="M|I|P"&df$period>=2022&df$period<=2048,]
names_sc<-c(freeze="Frozen age profile",cohort_continuation="CC: constant tail",cohort_continuation_damped="CC: damped tail",cohort_curvature="Cohort curvature",apc_continuation="Full APC continuation")
df$reference<-factor(names_sc[df$scenario],levels=names_sc);df$sex_label<-factor(df$sex,levels=c("M","F"),labels=c("Male","Female"))
stopifnot(!anyNA(df$reference),nrow(df)==5L*2L*27L)
g<-ggplot2::ggplot(df,ggplot2::aes(period,mean,colour=reference,linetype=reference))+ggplot2::geom_line(linewidth=.65)+
 ggplot2::facet_wrap(~sex_label,scales="free_y")+ggplot2::scale_colour_manual(values=c("black","#0072B2","#E69F00","#009E73","#D55E00"))+
 ggplot2::scale_linetype_manual(values=c("solid","longdash","solid","dotdash","twodash"))+
 ggplot2::labs(x="Year",y="Annual lung-cancer deaths",colour=NULL,linetype=NULL)+ggplot2::theme_bw(base_size=10)+
 ggplot2::theme(legend.position="bottom",legend.text=ggplot2::element_text(size=8))+ggplot2::guides(colour=ggplot2::guide_legend(nrow=2),linetype=ggplot2::guide_legend(nrow=2))
out<-file.path(root,"output/figures/appendixD");dir.create(out,recursive=TRUE,showWarnings=FALSE)
for(ext in c("pdf","png"))ggplot2::ggsave(file.path(out,paste0("fig_uruguay_lung_reference_mortality.",ext)),g,width=8,height=4.3,dpi=170)
provenance<-file.path(root,"output/supporting/rate_diagnostics/reference_provenance.json")
jsonlite::write_json(list(generator="scripts/generate_reference_mortality_plot.R",generator_md5=unname(tools::md5sum(this)),source=substring(file,nchar(root)+2),source_md5=unname(tools::md5sum(file)),new_fits=0L),provenance,auto_unbox=TRUE,pretty=TRUE)
message("REFERENCE_MORTALITY_PLOT_COMPLETE_NO_NEW_FITS")
