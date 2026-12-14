# Replication implementation. Effective settings are supplied by configs/.

verify_replication_data <- function(root=".",verify_hashes=TRUE) {
  root <- normalizePath(root,winslash="/",mustWork=TRUE)
  if(!requireNamespace("readr",quietly=TRUE)) stop("readr is required.")
  read <- function(path) readr::read_csv(file.path(root,path),show_col_types=FALSE)
  inc <- read("data/analysis_ready/uruguay_incidence_smooth_1998_2022.csv")
  train <- read("data/validation_2016/uruguay_incidence_training_1998_2016.csv")
  registry <- read("data/source_aggregates/registry_incidence_2002_2021_counts.csv")
  map <- read("data/metadata/cause_mapping.csv")
  full_audit <- read("data/audit/open85_full_audit.csv")
  train_audit <- read("data/audit/open85_training2016_audit.csv")
  checks <- data.frame(check=c("full_rows","training_rows","full_unique_keys","training_unique_keys",
    "nonnegative_finite_counts","full_age_range","training_cutoff","registry_rows","cause_sex_pairs",
    "cervix_female_only","full_85plus_conservation","training_85plus_conservation","positive_90plus"),
    passed=c(nrow(inc)==38250,nrow(train)==29070,
      !anyDuplicated(inc[c("causa","mujer","edad","anio")]),
      !anyDuplicated(train[c("causa","mujer","edad","anio")]),
      all(is.finite(inc$casos)&inc$casos>=0)&all(is.finite(train$casos)&train$casos>=0),
      identical(sort(unique(inc$edad)),as.numeric(0:89)),max(train$anio)==2016,
      nrow(registry)==1224,nrow(unique(registry[c("cause_id","mujer")]))==17,
      !any(inc$causa==map$analysis_label[map$cause_id=="cervix"]&inc$mujer!=1),
      max(abs(full_audit$conservation_error))<1e-8,
      max(abs(train_audit$conservation_error))<1e-8,
      all(full_audit$positive90plus)&all(train_audit$positive90plus)))
  if(verify_hashes) {
    if(!requireNamespace("digest",quietly=TRUE)) stop("digest is required for SHA256 verification; install it or set verify_hashes=FALSE.")
    hashes <- read("data/metadata/file_hashes.csv")
    actual <- vapply(hashes$file,function(p) {
      path <- file.path(root,p)
      con <- file(path,"rb")
      on.exit(close(con))
      bytes <- readBin(con,what="raw",n=file.info(path)$size)
      digest::digest(bytes,serialize=FALSE,algo="sha256")
    },character(1))
    checks <- rbind(checks,data.frame(check=paste0("SHA256:",hashes$file),passed=actual==hashes$sha256))
  }
  readr::write_csv(checks,file.path(root,"data/audit/input_checks.csv"))
  if(!all(checks$passed)) stop("Data verification failed: ",paste(checks$check[!checks$passed],collapse=", "))
  invisible(checks)
}

if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  root <- if(length(args)) args[[1]] else dirname(dirname(normalizePath(script,winslash="/")))
  result <- verify_replication_data(root)
  cat("DATA_CHECKS_PASSED:",nrow(result),"\n")
}
