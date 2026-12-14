# Replication implementation. Effective settings are supplied by configs/.

prepare_replication_data <- function(root=".", origin=2016L) {
  root <- normalizePath(root,winslash="/",mustWork=TRUE)
  for(p in c("dplyr","tidyr","readr","haven","akima")) {
    if(!requireNamespace(p,quietly=TRUE)) stop("Missing preprocessing package: ",p)
  }
  suppressPackageStartupMessages({library(dplyr);library(tidyr)})
  data_dir <- file.path(root,"data")
  audit <- file.path(data_dir,"audit")
  split_dir <- file.path(data_dir,"validation_2016")
  dir.create(audit,recursive=TRUE,showWarnings=FALSE)
  dir.create(split_dir,recursive=TRUE,showWarnings=FALSE)
  map <- readr::read_csv(file.path(data_dir,"metadata/cause_mapping.csv"),show_col_types=FALSE)
  registry <- readr::read_csv(file.path(data_dir,"source_aggregates/registry_incidence_2002_2021_counts.csv"),show_col_types=FALSE)
  pop_raw <- haven::read_dta(file.path(data_dir,"analysis_ready/uruguay_population_1950_2070.dta"))
  nm <- names(pop_raw)
  yc <- intersect(c("period","year","anio","ano","a\u00f1o"),nm)[1]
  ac <- intersect(c("edad","age"),nm)[1]
  sc <- intersect(c("sexo","sex","mujer"),nm)[1]
  pc <- intersect(c("poblacion","population","exposure","pob","N","n"),nm)[1]
  if(anyNA(c(yc,ac,sc,pc))) stop("Population columns cannot be identified.")
  population <- pop_raw |> transmute(anio=as.integer(.data[[yc]]),edad=as.integer(.data[[ac]]),
    mujer=as.integer(if(sc=="mujer") as.numeric(.data[[sc]])==1 else as.numeric(.data[[sc]])==2),
    exposure=as.numeric(.data[[pc]]))
  stopifnot(max(population$edad)==100,!anyDuplicated(population[c("mujer","edad","anio")]))
  pop85 <- population |> filter(edad %in% 85:100) |> group_by(mujer,anio) |>
    summarise(population85_100=sum(exposure),n_ages=n(),.groups="drop")
  stopifnot(all(pop85$n_ages==16),all(pop85$population85_100>0),
    nrow(distinct(registry,cause_id,mujer))==17,
    !any(registry$cause_id=="cervix"&registry$mujer!=1),
    !anyDuplicated(registry[c("cause_id","mujer","period","age_group")]))

  period_band <- function(year,blocks) {
    ans <- rep(NA_character_,length(year))
    for(i in seq_len(nrow(blocks))) ans[year>=blocks$year_start[i]&year<=blocks$year_end[i]] <- blocks$period[i]
    ans
  }
  age_band <- function(age) as.character(cut(age,breaks=c(seq(0,85,5),Inf),right=FALSE,
    include.lowest=TRUE,labels=c(paste(seq(0,80,5),seq(4,84,5),sep="-"),"85 y m\u00e1s")))

  reconstruct <- function(reg,min_year,max_year) {
    blocks <- reg |> distinct(period,year_start,year_end) |> arrange(year_start)
    stopifnot(all(blocks$year_end-blocks$year_start==4),nrow(blocks)>=2)
    input <- reg |> mutate(age_start=as.integer(sub("^([0-9]+).*","\\1",age_group)),
      year_width=year_end-year_start+1,
      age_width=if_else(age_start==85,100-age_start,5),
      age_mid=if_else(age_start==85,age_start+age_width/2,age_start+2.5),
      year_mid=year_start+2.5,density=cases/(year_width*age_width))
    groups <- input |> distinct(cause_id,cause_label,mujer)
    rows <- list(); methods <- list()
    for(i in seq_len(nrow(groups))) {
      z <- groups[i,]
      d <- input |> filter(cause_id==z$cause_id,mujer==z$mujer)
      method <- "nonlinear"
      interpolation_warnings <- character()
      interp <- withCallingHandlers(tryCatch(akima::interp(x=d$year_mid,y=d$age_mid,z=d$density,
        xo=min_year:max_year,yo=0:85,linear=FALSE,extrap=TRUE),error=function(e) {
          method <<- paste0("linear_fallback: ",conditionMessage(e))
          akima::interp(x=d$year_mid,y=d$age_mid,z=d$density,
            xo=min_year:max_year,yo=0:85,linear=TRUE,extrap=TRUE)
        }),warning=function(w) {
          interpolation_warnings <<- c(interpolation_warnings,conditionMessage(w))
          invokeRestart("muffleWarning")
        })
      rows[[i]] <- expand.grid(anio=interp$x,edad=interp$y) |>
        mutate(casos=as.vector(interp$z),cause_id=z$cause_id,causa=z$cause_label,mujer=z$mujer)
      methods[[i]] <- data.frame(cause_id=z$cause_id,mujer=z$mujer,method=method,
        n_warnings=length(interpolation_warnings),warnings=paste(unique(interpolation_warnings),collapse=" | "))
    }
    preliminary <- bind_rows(rows) |> filter(!is.na(casos)) |> mutate(casos=pmax(0,casos),
      age_group=age_band(edad),period=period_band(anio,blocks))
    aggregated <- preliminary |> filter(!is.na(period)) |>
      group_by(cause_id,mujer,period,age_group) |> summarise(reaggregated=sum(casos),.groups="drop")
    factors <- reg |> inner_join(aggregated,by=c("cause_id","mujer","period","age_group")) |>
      mutate(factor=if_else(reaggregated>0,cases/reaggregated,0)) |>
      select(cause_id,mujer,period,age_group,factor)
    raked <- preliminary |> left_join(factors,by=c("cause_id","mujer","period","age_group")) |>
      mutate(factor=coalesce(factor,1),casos=pmax(0,casos*factor)) |>
      select(cause_id,causa,mujer,edad,anio,casos)

    age84 <- raked |> filter(edad==84) |> select(cause_id,mujer,anio,cases84=casos)
    old <- raked |> left_join(age84,by=c("cause_id","mujer","anio")) |>
      mutate(casos=if_else(edad>=85,cases84,casos)) |> select(-cases84)
    list(profile=old,methods=bind_rows(methods),factors=factors)
  }

  allocate_open <- function(profile,reg,mode,last_year) {
    totals <- reg |> filter(age_group=="85 y m\u00e1s")
    age84 <- profile |> filter(edad==84) |> select(cause_id,mujer,anio,cases84=casos)
    annual_list <- list(); block_rates <- list()
    for(i in seq_len(nrow(totals))) {
      z <- totals[i,]
      a <- age84 |> filter(cause_id==z$cause_id,mujer==z$mujer,
        anio>=z$year_start,anio<=z$year_end) |> left_join(pop85,by=c("mujer","anio")) |> arrange(anio)
      if(nrow(a)!=5||sum(a$cases84)<=0) stop("Cannot construct specified cases84 weights for ",z$cause_id,"/",z$mujer,"/",z$period)
      a <- a |> mutate(mode=mode,period=z$period,registry_total85plus=z$cases,
        year_weight=cases84/sum(cases84),assigned85plus=z$cases*year_weight,
        rate85plus=assigned85plus/population85_100,source="closed_registry_block")
      annual_list[[i]] <- a
      block_rates[[i]] <- data.frame(mode=mode,cause_id=z$cause_id,mujer=z$mujer,period=z$period,
        registry_total85plus=z$cases,person_years85_100=sum(a$population85_100),
        pooled_rate85plus=z$cases/sum(a$population85_100),
        first_assigned_annual_rate=a$rate85plus[1],last_assigned_annual_rate=tail(a$rate85plus,1))
    }
    annual_known <- bind_rows(annual_list)
    outside <- list()
    groups <- age84 |> distinct(cause_id,mujer)
    for(i in seq_len(nrow(groups))) {
      z <- groups[i,]
      known <- annual_known |> filter(cause_id==z$cause_id,mujer==z$mujer) |> arrange(anio)
      missing <- age84 |> filter(cause_id==z$cause_id,mujer==z$mujer) |>
        anti_join(select(known,cause_id,mujer,anio),by=c("cause_id","mujer","anio")) |>
        left_join(pop85,by=c("mujer","anio"))
      if(nrow(missing)) {
        stopifnot(all(missing$anio<min(known$anio)|missing$anio>max(known$anio)))
        outside[[i]] <- missing |> mutate(mode=mode,period=NA_character_,registry_total85plus=NA_real_,year_weight=NA_real_,
          rate85plus=if_else(anio<min(known$anio),known$rate85plus[1],tail(known$rate85plus,1)),
          assigned85plus=rate85plus*population85_100,
          source=if_else(anio<min(known$anio),"held_first_annual_rate","held_last_annual_rate"))
      }
    }
    annual <- bind_rows(annual_known,bind_rows(outside)) |> arrange(cause_id,mujer,anio)
    allocation <- annual |> select(mode,cause_id,mujer,anio,period,registry_total85plus,rate85plus,source) |>
      left_join(filter(population,edad %in% 85:100),by=c("mujer","anio"),relationship="many-to-many") |>
      mutate(casos=rate85plus*exposure) |> left_join(select(map,cause_id,causa=analysis_label),by="cause_id")
    block_audit <- allocation |> filter(source=="closed_registry_block") |>
      group_by(mode,cause_id,mujer,period) |>
      summarise(registry_total85plus=first(registry_total85plus),raw85_100=sum(casos),
        raw85_89=sum(casos[edad<=89]),raw90_100=sum(casos[edad>=90]),
        rounded85_100=sum(round(casos)),rounded85_89=sum(round(casos[edad<=89])),.groups="drop") |>
      mutate(conservation_error=raw85_100-registry_total85plus,
        rounding_error85_100=rounded85_100-registry_total85plus,
        share85_89=raw85_89/registry_total85plus,
        positive90plus=raw90_100>0,subset_below_full85plus=raw85_89<registry_total85plus)
    stopifnot(max(abs(block_audit$conservation_error))<1e-8,
      all(block_audit$positive90plus),all(block_audit$subset_below_full85plus))
    preserved <- profile |> filter(edad<=84) |> select(causa,mujer,edad,anio,casos) |> arrange(causa,mujer,edad,anio)
    output <- bind_rows(preserved,allocation |> filter(edad<=89) |> select(causa,mujer,edad,anio,casos)) |>
      arrange(causa,mujer,edad,anio)
    stopifnot(identical(filter(output,edad<=84),preserved),
      !anyDuplicated(output[c("causa","mujer","edad","anio")]),nrow(output)==17*90*(last_year-1998+1),
      all(is.finite(output$casos)),all(output$casos>=0))
    list(data=output,allocation=allocation,annual=annual,block_rates=bind_rows(block_rates),audit=block_audit)
  }

  train_registry <- registry |> filter(year_end<=origin)
  holdout_registry <- registry |> filter(year_start>origin,year_end<=2021)
  stopifnot(!any(train_registry$period %in% holdout_registry$period),
    max(train_registry$year_end)==origin,min(holdout_registry$year_start)==origin+1)
  full_profile <- reconstruct(registry,1998L,2022L)
  train_profile <- reconstruct(train_registry,1998L,origin)
  full <- allocate_open(full_profile$profile,registry,"full",2022L)
  train <- allocate_open(train_profile$profile,train_registry,"training2016",origin)
  readr::write_csv(full$data,file.path(data_dir,"analysis_ready/uruguay_incidence_smooth_1998_2022.csv"))
  readr::write_csv(train$data,file.path(split_dir,"uruguay_incidence_training_1998_2016.csv"))
  readr::write_csv(train_registry,file.path(split_dir,"registry_incidence_training_blocks_through_2016.csv"))
  readr::write_csv(holdout_registry,file.path(split_dir,"registry_incidence_holdout_2017_2021_all_sites.csv"))
  readr::write_csv(filter(holdout_registry,cause_id=="lung"),file.path(split_dir,"registry_lung_holdout_2017_2021_all_ages.csv"))
  holdout_lower <- holdout_registry |> filter(cause_id=="lung") |>
    mutate(age_start=as.integer(sub("^([0-9]+).*","\\1",age_group))) |> filter(age_start>=35,age_start<=80)
  readr::write_csv(holdout_lower,file.path(split_dir,"registry_lung_holdout_2017_2021_35_84.csv"))
  readr::write_csv(filter(holdout_registry,cause_id=="lung",age_group=="85 y m\u00e1s"),
    file.path(split_dir,"registry_lung_holdout_2017_2021_85plus.csv"))
  for(mode in c("full","training2016")) {
    object <- if(mode=="full") full else train
    for(name in c("allocation","annual","block_rates","audit")) readr::write_csv(object[[name]],file.path(audit,paste0("open85_",mode,"_",name,".csv")))
  }
  readr::write_csv(full_profile$methods,file.path(audit,"interpolation_methods_full.csv"))
  readr::write_csv(train_profile$methods,file.path(audit,"interpolation_methods_training2016.csv"))
  readr::write_csv(full_profile$factors,file.path(audit,"raking_factors_full.csv"))
  readr::write_csv(train_profile$factors,file.path(audit,"raking_factors_training2016.csv"))
  train_reagg <- train_profile$profile |> filter(edad<=84) |>
    mutate(age_group=age_band(edad),period=period_band(anio,distinct(train_registry,period,year_start,year_end))) |>
    filter(!is.na(period)) |> group_by(cause_id,mujer,period,age_group) |> summarise(reconstructed=sum(casos),.groups="drop") |>
    left_join(select(train_registry,cause_id,mujer,period,age_group,cases),by=c("cause_id","mujer","period","age_group")) |>
    mutate(difference=reconstructed-cases)
  stopifnot(max(abs(train_reagg$difference))<1e-8)
  readr::write_csv(train_reagg,file.path(audit,"training2016_registry_reaggregation_0_84.csv"))
  full_reagg <- full_profile$profile |> filter(edad<=84) |>
    mutate(age_group=age_band(edad),period=period_band(anio,distinct(registry,period,year_start,year_end))) |>
    filter(!is.na(period)) |> group_by(cause_id,mujer,period,age_group) |> summarise(reconstructed=sum(casos),.groups="drop") |>
    left_join(select(registry,cause_id,mujer,period,age_group,cases),by=c("cause_id","mujer","period","age_group")) |>
    mutate(difference=reconstructed-cases)
  stopifnot(max(abs(full_reagg$difference))<1e-8)
  readr::write_csv(full_reagg,file.path(audit,"full_registry_reaggregation_0_84.csv"))
  prev <- readr::read_csv(file.path(data_dir,"analysis_ready/uruguay_smoking_prevalence_aggregated.csv"),show_col_types=FALSE)
  readr::write_csv(filter(prev,period<=origin),file.path(split_dir,"uruguay_smoking_prevalence_training_through_2016.csv"))
  mort <- readr::read_csv(file.path(data_dir,"analysis_ready/uruguay_mortality_smooth_cancer.csv"),show_col_types=FALSE)
  my <- intersect(c("a\u00f1o","anio","period","year"),names(mort))[1]
  stopifnot(!is.na(my))
  readr::write_csv(filter(mort,.data[[my]]>=1998,.data[[my]]<=origin),file.path(split_dir,"uruguay_mortality_training_1998_2016.csv"))
  lung_label <- map$analysis_label[map$cause_id=="lung"]
  readr::write_csv(filter(mort,causa2==lung_label,.data[[my]]>origin,.data[[my]]<=2021),file.path(split_dir,"lung_mortality_holdout_smoothed_2017_2021.csv"))
  grouped_path <- file.path(data_dir,"source_aggregates/mortality_grouped_1952_2022.csv")
  if(file.exists(grouped_path)) {
    grouped <- readr::read_csv(grouped_path,show_col_types=FALSE)
    gy <- intersect(c("a\u00f1o","anio","period","year"),names(grouped))[1]
    readr::write_csv(filter(grouped,causa2==lung_label,.data[[gy]]>origin,.data[[gy]]<=2021),
      file.path(split_dir,"lung_mortality_holdout_grouped_2017_2021.csv"))
    coverage <- grouped |> group_by(causa2,mujer) |>
      summarise(first_year=min(.data[[gy]]),last_year=max(.data[[gy]]),n_years=n_distinct(.data[[gy]]),
        first_year_with_positive_count=if(any(d>0)) min(.data[[gy]][d>0]) else NA_real_,
        last_year_with_positive_count=if(any(d>0)) max(.data[[gy]][d>0]) else NA_real_,
        n_years_with_positive_count=n_distinct(.data[[gy]][d>0]),.groups="drop")
    readr::write_csv(coverage,file.path(data_dir,"metadata/mortality_grouped_coverage.csv"))
    imputation_rows <- list()
    for(year in c(1973L,2011L)) {
      observed <- grouped |> filter(.data[[gy]]==year) |> transmute(causa2,mujer,edad_gr,imputed=d)
      before <- grouped |> filter(.data[[gy]]==year-1) |> transmute(causa2,mujer,edad_gr,before=d)
      after <- grouped |> filter(.data[[gy]]==year+1) |> transmute(causa2,mujer,edad_gr,after=d)
      imputation_rows[[as.character(year)]] <- observed |>
        left_join(before,by=c("causa2","mujer","edad_gr")) |>
        left_join(after,by=c("causa2","mujer","edad_gr")) |>
        mutate(year=year,expected=(before+after)/2,difference=imputed-expected)
    }
    readr::write_csv(bind_rows(imputation_rows),file.path(audit,"mortality_imputation_neighbor_checks.csv"))
  }
  readr::write_csv(data.frame(package=c("R","dplyr","tidyr","readr","haven","akima"),
    version=c(as.character(getRversion()),vapply(c("dplyr","tidyr","readr","haven","akima"),function(p)as.character(utils::packageVersion(p)),character(1)))),
    file.path(data_dir,"metadata/preprocessing_versions.csv"))
  result <- data.frame(mode=c("full","training2016"),cause_sex_pairs=17,age_min=0,age_max=89,
    rows=c(nrow(full$data),nrow(train$data)),registry_last_year=c(2021,origin),
    year_start=1998,year_end=c(2022,origin),INLA_estimation=FALSE,
    max_abs_open85_conservation_error=c(max(abs(full$audit$conservation_error)),max(abs(train$audit$conservation_error))))
  readr::write_csv(result,file.path(data_dir,"metadata/preprocessing_summary.csv"))
  invisible(result)
}

if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  root <- if(length(args)) args[[1]] else dirname(dirname(normalizePath(script,winslash="/")))
  print(prepare_replication_data(root))
}
