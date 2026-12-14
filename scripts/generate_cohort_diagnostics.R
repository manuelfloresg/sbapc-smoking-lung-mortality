# Replication implementation. Effective settings are supplied by configs/.

args <- commandArgs(trailingOnly=TRUE)
this <- sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))][1])
root <- normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
source(file.path(root,"scripts/_bootstrap.R"),encoding="UTF-8")
config <- if(length(args)) normalizePath(args[[1]],winslash="/",mustWork=TRUE) else file.path(root,"configs/application.json")
run <- configure_analysis_run(root,config)
cache <- file.path(run$run_dir,"cache/lung_frozen.rds")
stopifnot(file.exists(cache))
base <- readRDS(cache)
origin <- as.integer(run$config$history_end)
last <- 2048L
out <- file.path(run$run_dir,"generated/appendixD")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tables <- file.path(run$run_dir,"tables");dir.create(tables,showWarnings=FALSE)
components <- list();tails <- list();surfaces <- list()
for(sx in c("M","F")) {
  r <- base[[paste0("res",sx)]]
  p_levels <- sort(unique(as.integer(r$fit_prev$.args$data$cohort)))
  defs <- list(P=list(summary=r$fit_prev$summary.random$cohort_id,levels=p_levels),
    I=list(summary=r$inc_fit$fit$summary.random$cohort_id,levels=r$inc_fit$lev_inc$cohort),
    M=list(summary=r$fit_anchor$summary.random$cohort_id_anchor,levels=r$lev_mort$cohort))
  for(layer in names(defs)) {
    x <- defs[[layer]]$summary;lev <- defs[[layer]]$levels
    stopifnot(nrow(x)==length(lev))
    z <- data.frame(sex=sx,layer=layer,cohort=lev,mean=x$mean,lower=x[["0.025quant"]],upper=x[["0.975quant"]])
    stopifnot(all(is.finite(z$mean)))
    components[[paste(sx,layer)]] <- z
    future <- seq.int(max(lev),last-if(layer=="P")20L else 35L)
    tail <- data.frame(sex=sx,layer=layer,cohort=future,mean=tail(z$mean,1),
      rule=if(layer=="P")"CC: constant new-cohort tail" else "Frozen residual tail")
    tails[[paste(sx,layer,"hold")]] <- tail
    if(layer=="P") {
      k <- min(run$config$cc_window,nrow(z));rho <- run$config$cc_damping
      slope <- coef(lm(mean~cohort,data=utils::tail(z,k)))[[2]]
      h <- future-max(lev);increment <- if(rho==1)h else (1-rho^h)/(1-rho)
      tail$mean <- utils::tail(z$mean,1)+slope*increment;tail$rule <- "CC: damped new-cohort tail"
      tails[[paste(sx,layer,"damped")]] <- tail
    }
  }
  grid <- expand.grid(sex=sx,age=c(35L,55L,75L),period=origin:last);grid$cohort <- grid$period-grid$age
  for(rule in c("freeze",run$config$lung_reference_scenarios)) {
    surface <- build_prev_current_surface_for_inc(target_grid=grid,fit_prev=r$fit_prev,sex_sel=sx,
      gammaP_method="freeze",trend_type="level",prev_cfg=get_prev_config(scenario=rule,base_year=origin,
        cc_window=run$config$cc_window,cc_damping=run$config$cc_damping))
    surfaces[[paste(sx,rule)]] <- data.frame(sex=sx,age=surface$age,period=surface$period,rule,prevalence=surface$p_cur)
  }
}
components <- dplyr::bind_rows(components);tails <- dplyr::bind_rows(tails);surfaces <- dplyr::bind_rows(surfaces)
components$layer <- factor(components$layer,levels=c("P","I","M"))
tails$layer <- factor(tails$layer,levels=c("P","I","M"))
components$sex_label <- factor(components$sex,levels=c("M","F"),labels=c("Male","Female"))
tails$sex_label <- factor(tails$sex,levels=c("M","F"),labels=c("Male","Female"))
surfaces$sex_label <- factor(surfaces$sex,levels=c("M","F"),labels=c("Male","Female"))
rule_names <- c(freeze="Frozen age profile",cohort_continuation="CC constant tail",
  cohort_continuation_damped="CC damped tail",cohort_curvature="Cohort curvature",apc_continuation="APC continuation")
rule_colours <- c("Frozen age profile"="#000000","CC constant tail"="#0072B2","CC damped tail"="#E69F00",
  "Cohort curvature"="#009E73","APC continuation"="#D55E00")
rule_lines <- c("Frozen age profile"="solid","CC constant tail"="longdash","CC damped tail"="solid",
  "Cohort curvature"="dotdash","APC continuation"="twodash")
surfaces$rule_label <- factor(unname(rule_names[surfaces$rule]),levels=unname(rule_names))
readr::write_csv(components,file.path(tables,"lung_cohort_fitted_components.csv"))
readr::write_csv(tails,file.path(tables,"lung_cohort_tail_diagnostics.csv"))
readr::write_csv(surfaces,file.path(tables,"lung_prevalence_reference_paths.csv"))
p <- ggplot2::ggplot(components,ggplot2::aes(cohort,mean))+
  ggplot2::geom_ribbon(ggplot2::aes(ymin=lower,ymax=upper),fill="grey75",alpha=.55)+
  ggplot2::geom_line(colour="black",linewidth=.45)+
  ggplot2::geom_line(data=tails,ggplot2::aes(colour=rule),linetype=2,linewidth=.65)+
  ggplot2::facet_grid(layer~sex_label,scales="free_y")+ggplot2::theme_bw(base_size=10)+
  ggplot2::labs(x="Birth cohort",y="Fitted residual component (logit P; log I/M)",colour="Deterministic tail",
    caption=paste("P tails apply only within CC reference rules. Frozen P imposes the origin age profile; it has no separable future cohort component.",
      "I and M show residual components conditional on upstream offsets. Shading: fitted marginal 95% intervals; no future-tail uncertainty band.",
      "P tails to 2028 cover ages20+; cancer ages35+ to2048 only involve cohorts to2013. Curvature is shown in the prevalence-path figure.",
      "Components and CC are conditional on the APC parameterisation and priors.",sep="\n"))+
  ggplot2::theme(legend.position="bottom",plot.caption=ggplot2::element_text(size=8,hjust=0))
q <- ggplot2::ggplot(surfaces,ggplot2::aes(period,100*prevalence,colour=rule_label,linetype=rule_label))+
  ggplot2::geom_line(linewidth=.65)+ggplot2::facet_grid(sex_label~age,scales="free_y")+
  ggplot2::scale_colour_manual(values=rule_colours)+ggplot2::scale_linetype_manual(values=rule_lines)+
  ggplot2::theme_bw(base_size=10)+ggplot2::labs(x="Year",y="Current smoking prevalence (%)",colour="Reference rule",linetype="Reference rule",
    caption=paste("Age-specific imposed references. Age 75 lies outside the observed prevalence age range 20–65.",
      "Deterministic projections share the fitted origin surface; future-tail and upstream uncertainty are not shown.",sep="\n"))+
  ggplot2::theme(legend.position="bottom",plot.caption=ggplot2::element_text(size=8,hjust=0))+
  ggplot2::guides(colour=ggplot2::guide_legend(nrow=2),linetype=ggplot2::guide_legend(nrow=2))
for(ext in c("png","pdf")) {
  ggplot2::ggsave(file.path(out,paste0("fig_uruguay_cohort_components.",ext)),p,width=11,height=9,dpi=180)
  ggplot2::ggsave(file.path(out,paste0("fig_uruguay_prevalence_reference_paths.",ext)),q,width=11,height=6.5,dpi=180)
}
artifacts <- c(file.path(out,outer(c("fig_uruguay_cohort_components","fig_uruguay_prevalence_reference_paths"),c("png","pdf"),paste,sep=".")),
  file.path(tables,c("lung_cohort_fitted_components.csv","lung_cohort_tail_diagnostics.csv","lung_prevalence_reference_paths.csv")))
write.csv(data.frame(artifact=substring(artifacts,nchar(root)+2),generator="scripts/generate_cohort_diagnostics.R",
  md5=unname(tools::md5sum(artifacts))),file.path(run$run_dir,"metadata/cohort_diagnostic_artifacts.csv"),row.names=FALSE)
jsonlite::write_json(list(generator="scripts/generate_cohort_diagnostics.R",generator_md5=unname(tools::md5sum(file.path(root,"scripts/generate_cohort_diagnostics.R"))),config=substring(config,nchar(root)+2),
  input_cache_md5=unname(tools::md5sum(cache)),new_fits=FALSE,uncertainty="conditional fitted marginal intervals only"),
  file.path(run$run_dir,"metadata/cohort_diagnostic_provenance.json"),auto_unbox=TRUE,pretty=TRUE)
message("COHORT_DIAGNOSTICS_GENERATED_NO_NEW_FITS")
