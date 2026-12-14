# Replication implementation. Effective settings are supplied by configs/.

options(encoding="UTF-8",warn=1)
if(.Platform$OS.type=="windows") try(Sys.setlocale("LC_CTYPE","English_United States.utf8"),silent=TRUE)

survey_overview_prev_cells <- function(raw_p,history_min,history_max,p_min=20L,p_max=65L) {
  required <- c("age","period","cohort","sex","inst","y_eff","neff")
  stopifnot(all(required %in% names(raw_p)))

  raw_p |>
    dplyr::transmute(period=as.integer(period),age=as.integer(age),cohort=as.integer(cohort),
      sex=as.character(sex),instrument=as.character(inst),
      y_eff=as.integer(round(as.numeric(y_eff))),neff=as.integer(round(as.numeric(neff)))) |>
    dplyr::filter(period>=history_min,period<=history_max,age>=p_min,age<=p_max,
      sex %in% c("M","F"),is.finite(y_eff),is.finite(neff),neff>=3L,y_eff>=0L,y_eff<=neff) |>
    dplyr::group_by(sex,instrument) |>
    dplyr::filter(dplyr::n()>2L) |>
    dplyr::ungroup()
}

generate_survey_overview <- function(root,config_file="configs/application.json") {
  root <- normalizePath(root,winslash="/",mustWork=TRUE)
  local_lib <- Sys.getenv("BAPC_R_LIB",unset="")
  if(nzchar(local_lib)) .libPaths(unique(c(local_lib,.libPaths())))
  for(p in c("readr","dplyr","haven","ggplot2","jsonlite","digest")) {
    if(!requireNamespace(p,quietly=TRUE)) stop("Missing survey-overview package: ",p)
  }
  suppressPackageStartupMessages(library(dplyr))
  resolve <- function(relative) {
    if(grepl("^[A-Za-z]:|^/|(^|[/\\\\])[.][.]([/\\\\]|$)",relative)) stop("Expected package-relative path: ",relative)
    normalizePath(file.path(root,relative),winslash="/",mustWork=TRUE)
  }
  config_path <- if(file.exists(config_file)) normalizePath(config_file,winslash="/",mustWork=TRUE) else resolve(config_file)
  cfg <- jsonlite::fromJSON(config_path,simplifyVector=TRUE)
  stopifnot(cfg$schema_version==1L,grepl("^[a-zA-Z0-9_-]+$",cfg$run_id))
  run_dir <- file.path(root,"run_outputs",cfg$run_id)
  status_file <- file.path(run_dir,"metadata/execution_status.json")
  if(!file.exists(status_file)) stop("Application execution-status record is missing.")
  status <- jsonlite::fromJSON(status_file,simplifyVector=TRUE)
  if(!identical(status$status,"complete")) stop("Application must be complete before replacing overview products; current status: ",status$status)
  paths <- lapply(cfg$data[c("prevalence","incidence","mortality","population")],resolve)
  mapping_path <- resolve("data/metadata/cause_mapping.csv")
  mapping <- readr::read_csv(mapping_path,show_col_types=FALSE)
  lung <- dplyr::filter(mapping,cause_id=="lung")
  stopifnot(nrow(lung)==1L)
  history_min <- as.integer(cfg$history_start)
  history_max <- as.integer(cfg$history_end)
  p_min <- 20L;p_max <- 65L;y_min <- 35L;y_max <- 89L

  raw_p <- readr::read_csv(paths$prevalence,show_col_types=FALSE)
  cells <- survey_overview_prev_cells(raw_p,history_min,history_max,p_min,p_max)
  stopifnot(nrow(cells)>0,!anyDuplicated(cells[c("period","age","sex","instrument")]),
    all(cells$instrument %in% c("act","12m","30d")))
  coverage <- cells |> group_by(period,sex,instrument) |>
    summarise(n_cells=n(),n_ages=n_distinct(age),age_min_observed=min(age),age_max_observed=max(age),
      y_eff_total=sum(y_eff),neff_total=sum(neff),value=100*sum(y_eff)/sum(neff),.groups="drop") |>
    mutate(nominal_age_min=p_min,nominal_age_max=p_max,
      complete_nominal_age_coverage=n_ages==(p_max-p_min+1L),
      cell_neff_min=3L,instrument_sex_minimum_cells=3L,
      data_kind="aggregated_binomial_cells",
      summary_method="100*sum(y_eff)/sum(neff) within year/sex/instrument; neff is not population weight")
  coverage2016 <- filter(coverage,period==2016L)
  note2016 <- if(nrow(coverage2016)) sprintf("In 2016, the available cells cover ages %d-%d only.",
    min(coverage2016$age_min_observed),max(coverage2016$age_max_observed)) else ""

  raw_pop <- haven::read_dta(paths$population)
  nm <- names(raw_pop)
  yc <- intersect(c("period","year","anio","ano","a\u00f1o"),nm)[1]
  ac <- intersect(c("edad","age"),nm)[1]
  sc <- intersect(c("sexo","sex","mujer"),nm)[1]
  pc <- intersect(c("poblacion","population","exposure","pob","N","n"),nm)[1]
  if(anyNA(c(yc,ac,sc,pc))) stop("Cannot identify population columns.")
  population <- raw_pop |> transmute(period=as.integer(.data[[yc]]),age=as.integer(.data[[ac]]),
    sex=if(sc=="mujer") ifelse(as.numeric(.data[[sc]])==1,"F","M") else ifelse(as.numeric(.data[[sc]])==2,"F","M"),
    exposure=as.numeric(.data[[pc]]))
  stopifnot(!anyDuplicated(population[c("period","age","sex")]))
  incidence <- readr::read_csv(paths$incidence,show_col_types=FALSE) |>
    filter(causa==lung$analysis_label[[1]]) |>
    transmute(period=as.integer(anio),age=as.integer(edad),sex=ifelse(mujer==1,"F","M"),count=as.numeric(casos))
  raw_m <- readr::read_csv(paths$mortality,show_col_types=FALSE)
  my <- intersect(c("a\u00f1o","anio","period","year"),names(raw_m))[1]
  mortality <- raw_m |> filter(causa2==lung$mortality_grouped_label[[1]]) |>
    transmute(period=as.integer(.data[[my]]),age=as.integer(edad),sex=ifelse(mujer==1,"F","M"),
      count=as.numeric(muertes_suavizadas))
  annual_rate <- function(x,measure) {
    x <- x |> filter(period>=history_min,period<=history_max,age>=y_min,age<=y_max) |>
      left_join(population,by=c("period","age","sex"))
    stopifnot(!anyDuplicated(x[c("period","age","sex")]),all(is.finite(x$exposure)),all(x$exposure>0))
    x |> group_by(period,sex) |> summarise(value=1e5*sum(count)/sum(exposure),.groups="drop") |>
      mutate(measure=measure)
  }
  rates <- bind_rows(annual_rate(incidence,"Incidence rate per 100,000"),
                    annual_rate(mortality,"Mortality rate per 100,000"))
  smoking <- mutate(coverage,measure="Smoking proportion in available binomial cells (%)")
  levels_measure <- c("Smoking proportion in available binomial cells (%)","Incidence rate per 100,000","Mortality rate per 100,000")
  panel_data <- bind_rows(smoking,rates) |>
    mutate(sex_label=factor(ifelse(sex=="M","Male","Female"),levels=c("Male","Female")),
      measure_label=factor(measure,levels=levels_measure),
      instrument=factor(instrument,levels=c("act","12m","30d")))
  smoking_plot <- filter(panel_data,measure==levels_measure[1])
  rates_plot <- filter(panel_data,measure!=levels_measure[1])
  plot <- ggplot2::ggplot() +
    ggplot2::geom_point(data=smoking_plot,ggplot2::aes(period,value,color=sex_label,shape=instrument),size=2.0) +
    ggplot2::geom_line(data=rates_plot,ggplot2::aes(period,value,color=sex_label,group=interaction(sex_label,measure_label)),linewidth=.7) +
    ggplot2::geom_point(data=rates_plot,ggplot2::aes(period,value,color=sex_label),size=1.2,show.legend=FALSE) +
    ggplot2::facet_wrap(~measure_label,ncol=1,scales="free_y") +
    ggplot2::scale_color_manual(values=c(Male="#1B4F72",Female="#B03A2E"),drop=FALSE) +
    ggplot2::scale_shape_manual(values=c(act=16,`12m`=17,`30d`=15),
      labels=c(act="Current item (act)",`12m`="12-month item (12m)",`30d`="30-day item (30d)"),drop=FALSE) +
    ggplot2::labs(x="Year",y=NULL,color="Sex",shape="Survey instrument",
      caption="Smoking points are descriptive binomial-cell summaries, not population-weighted prevalence. Age coverage varies by year.") +
    ggplot2::theme_bw(base_size=10) +
    ggplot2::theme(legend.position="bottom",legend.box="vertical",plot.caption=ggplot2::element_text(hjust=0,size=8),
      strip.background=ggplot2::element_rect(fill="#F2F2F2"),panel.grid.minor=ggplot2::element_blank())
  if(nrow(coverage2016)) {
    annotation <- data.frame(period=2016,value=max(smoking_plot$value)+4,
      text=sprintf("2016: ages %d-%d only",min(coverage2016$age_min_observed),max(coverage2016$age_max_observed)),
      measure_label=factor(levels_measure[1],levels=levels_measure))
    plot <- plot + ggplot2::geom_text(data=annotation,ggplot2::aes(period,value,label=text),
      inherit.aes=FALSE,size=3.0,color="#333333")
  }
  caption <- paste(
    "Historical analysis inputs for Uruguay.",
    "Smoking is shown as unconnected points for each sex and survey instrument, using cells retained by the prevalence model within the nominal ages 20-65 analysis range.",
    "The operative selection requires effective sample size of at least 3 per cell and more than 2 cells per instrument within each sex across the fitting window.",
    "Each point is 100 times total effective smokers divided by total effective sample size within that year-sex-instrument group.",
    "Effective sample sizes are not population weights; these are neither population-weighted prevalence estimates nor instrument-adjusted model predictions.",
    "Age coverage varies by year.",note2016,
    "Incidence and mortality are preprocessed historical inputs for ages 35-89, shown as crude annual rates per 100,000 population.")
  output <- file.path(run_dir,"generated/appendixD")
  if(!dir.exists(output)) stop("Application appendixD export directory is missing; run application export first.")
  prefix <- "fig_uruguay_data_overview"
  names_assets <- c(paste0(prefix,c(".pdf",".svg",".png")),paste0(prefix,"_data.csv"),
    paste0(prefix,"_coverage.csv"),paste0(prefix,"_caption.txt"))
  sha256 <- function(path) {
    con <- file(path,"rb");on.exit(close(con))
    digest::digest(readBin(con,"raw",n=file.info(path)$size),serialize=FALSE,algo="sha256")
  }
  previous <- data.frame(file=names_assets,sha256=NA_character_)
  for(i in seq_len(nrow(previous))) {
    path <- file.path(output,previous$file[i])
    if(file.exists(path)) previous$sha256[i] <- sha256(path)
  }

  stage <- tempfile("survey-overview-");dir.create(stage)
  for(ext in c("pdf","svg","png")) ggplot2::ggsave(file.path(stage,paste0(prefix,".",ext)),
    plot,width=8.8,height=8.6,dpi=180,bg="white")
  readr::write_csv(panel_data,file.path(stage,paste0(prefix,"_data.csv")))
  readr::write_csv(coverage,file.path(stage,paste0(prefix,"_coverage.csv")))
  writeLines(c(caption,"",
    "QC: no smoking lines join different years or instruments. The outcome panels retain rate lines.",
    "No models were estimated, no model output tables were changed, and no fitted cache was written."),
    file.path(stage,paste0(prefix,"_caption.txt")),useBytes=TRUE)
  script_path <- resolve("scripts/generate_survey_overview.R")
  source_files <- c(configuration=config_path,unlist(paths),cause_mapping=mapping_path)
  input_hashes <- data.frame(role=names(source_files),file=substring(source_files,nchar(root)+2),
    sha256=vapply(source_files,sha256,character(1)),row.names=NULL)
  generated_hashes <- data.frame(file=names_assets,sha256=vapply(file.path(stage,names_assets),sha256,character(1)))
  provenance <- list(status="complete",run_id=cfg$run_id,application_status_at_start=status$status,
    generated_utc=format(Sys.time(),tz="UTC",usetz=TRUE),script="scripts/generate_survey_overview.R",
    script_sha256=sha256(script_path),inputs=input_hashes,previous_products=previous,products=generated_hashes,
    scientific_scope="Descriptive historical inputs; no forecasting or statistical estimation",
    smoking_summary="100*sum(y_eff)/sum(neff), separately by year, sex and instrument; neff is not a population weight",
    prevalence_age_limits=c(p_min,p_max),outcome_age_limits=c(y_min,y_max),cell_neff_min=3,
    instrument_sex_minimum_cells=3,selection_source="code/R/03_pipeline_sex.R:73-84",
    coverage2016=coverage2016,smoking_years_connected=FALSE,INLA_estimations=0,
    caption=caption,packages=vapply(c("readr","dplyr","haven","ggplot2","jsonlite","digest"),
      function(p)as.character(utils::packageVersion(p)),character(1)))

  final_status <- jsonlite::fromJSON(status_file,simplifyVector=TRUE)
  if(!identical(final_status$status,"complete")) stop("Application status changed during preparation; nothing was replaced.")
  stopifnot(all(file.copy(file.path(stage,names_assets),file.path(output,names_assets),overwrite=TRUE)))
  jsonlite::write_json(provenance,file.path(output,paste0(prefix,"_provenance.json")),auto_unbox=TRUE,pretty=TRUE,na="null")
  message("SURVEY_OVERVIEW_REGENERATED ",output)
  invisible(list(output=output,plot=plot,coverage=coverage,provenance=provenance))
}

if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  root <- dirname(dirname(normalizePath(script,winslash="/",mustWork=TRUE)))
  config <- if(length(args)) args[[1]] else "configs/application.json"
  generate_survey_overview(root,config)
}
