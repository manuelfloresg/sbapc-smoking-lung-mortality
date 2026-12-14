# Replication implementation. Effective settings are supplied by configs/.

args <- commandArgs(trailingOnly=TRUE)
this <- sub("^--file=","",commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))][1])
root <- normalizePath(file.path(dirname(this),".."),winslash="/",mustWork=TRUE)
if(!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite.")
config_file <- normalizePath(if(length(args)) args[[1]] else file.path(root,"configs","application.json"),winslash="/",mustWork=TRUE)
cfg <- jsonlite::fromJSON(config_file)
run <- file.path(root,"run_outputs",cfg$run_id)
status <- jsonlite::fromJSON(file.path(run,"metadata","execution_status.json"))
stopifnot(status$status=="complete")
manifest <- list()
generator <- if(identical(cfg$run_id,"simulation_products")) "scripts/reproduce_simulation_products.R" else if(identical(cfg$run_id,"simulation_experiment")) "scripts/fit_simulation_experiment.R" else if(grepl("mortality_window",cfg$run_id)) "scripts/reproduce_mortality_window.R" else if(grepl("validation",cfg$run_id)) "scripts/reproduce_validation.R" else "scripts/reproduce_uruguay.R"
fingerprint <- read.csv(file.path(run,"metadata/input_code_fingerprint.csv"),stringsAsFactors=FALSE)
generator_hash <- paste0("md5:",fingerprint$md5[match(generator,fingerprint$file)])
overrides <- list()
for(csv in list.files(file.path(run,"metadata"),pattern="_artifacts[.]csv$",full.names=TRUE)) {
  z <- read.csv(csv,stringsAsFactors=FALSE)
  if(all(c("artifact","generator","md5") %in% names(z))) {
    z <- z[,c("artifact","generator","md5")]
    z$generator_hash <- paste0("md5:",unname(tools::md5sum(file.path(root,z$generator))))
    overrides[[length(overrides)+1L]] <- z
  }
}
survey <- file.path(run,"generated/appendixD/fig_uruguay_data_overview_provenance.json")
survey_record <- if(file.exists(survey)) jsonlite::fromJSON(survey) else NULL
overrides <- if(length(overrides)) do.call(rbind,overrides) else NULL
origin_for <- function(file) {
  origin <- list(generator=generator,hash=generator_hash)
  relative <- substring(normalizePath(file,winslash="/"),nchar(root)+2)
  if(!is.null(overrides) && relative %in% overrides$artifact) {
    z <- overrides[match(relative,overrides$artifact),]
    stopifnot(unname(tools::md5sum(file))==z$md5)
    origin <- list(generator=z$generator,hash=z$generator_hash)
  }
  if(!is.null(survey_record) && basename(file) %in% survey_record$products$file && dirname(file)==dirname(survey)) {
    if(!requireNamespace("digest",quietly=TRUE)) stop("Install digest for source verification.")
    expected <- survey_record$products$sha256[match(basename(file),survey_record$products$file)]
    stopifnot(digest::digest(file=file,algo="sha256")==expected)
    origin <- list(generator=survey_record$script,hash=paste0("sha256:",survey_record$script_sha256))
  }
  origin
}
sections <- basename(list.dirs(file.path(run,"generated"),recursive=FALSE,full.names=TRUE))
for(section in sections) {
  files <- list.files(file.path(run,"generated",section),full.names=TRUE)
  for(file in files) {
    extension <- tolower(tools::file_ext(file));name <- basename(file)
    type <- if(extension %in% c("pdf","svg","png")) "figures" else if(grepl("^tab_|^external_input",name) && extension %in% c("csv","tex")) "tables" else "supporting"
    dest <- file.path(root,"output",type,section,name)
    dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
    stopifnot(file.copy(file,dest,overwrite=TRUE))
    origin <- origin_for(file)
    manifest[[length(manifest)+1L]] <- data.frame(artifact=file.path("output",type,section,name),
      generator=origin$generator,generator_hash=origin$hash,config=substring(config_file,nchar(root)+2),run_id=cfg$run_id,
      md5=unname(tools::md5sum(dest)))
  }
}
for(file in list.files(file.path(run,"tables"),full.names=TRUE,pattern="[.]csv$")) {
  section <- if(grepl("mortality_window",cfg$run_id)) paste0("validation/mortality_window",cfg$history_start) else if(grepl("validation",cfg$run_id)) "validation" else "analysis"
  dest <- file.path(root,"output/tables",section,basename(file))
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(file,dest,overwrite=TRUE))
  origin <- origin_for(file)
  manifest[[length(manifest)+1L]] <- data.frame(artifact=file.path("output/tables",section,basename(file)),
    generator=origin$generator,generator_hash=origin$hash,config=substring(config_file,nchar(root)+2),run_id=cfg$run_id,md5=unname(tools::md5sum(dest)))
}
provenance <- file.path(root,"output","provenance",cfg$run_id)
dir.create(provenance,recursive=TRUE,showWarnings=FALSE)
file.copy(list.files(file.path(run,"metadata"),full.names=TRUE),provenance,overwrite=TRUE)
manifest <- do.call(rbind,manifest)
if(is.null(manifest) || !nrow(manifest)) stop("No generated products found for a completed run.")
manifest_file <- file.path(root,"output/artifact_manifest.csv")
if(file.exists(manifest_file)) {
  prior <- read.csv(manifest_file,stringsAsFactors=FALSE)
  manifest <- rbind(prior[!prior$artifact %in% manifest$artifact,,drop=FALSE],manifest)
}
write.csv(manifest,manifest_file,row.names=FALSE)
cat("CANONICAL_OUTPUTS_PUBLISHED_LOCALLY\n")
