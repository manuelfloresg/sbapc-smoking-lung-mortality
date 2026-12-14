# Verify distributed files and canonical outputs without fitting or sampling.
args <- commandArgs(trailingOnly = FALSE)
this <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[[1L]])
root <- normalizePath(file.path(dirname(this), ".."), winslash = "/", mustWork = TRUE)
lib <- Sys.getenv("BAPC_R_LIB", unset = "")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
stopifnot(requireNamespace("digest", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
package <- read.csv(file.path(root, "PACKAGE_MANIFEST_SHA256.csv"), stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(package$file), all(file.exists(file.path(root, package$file))))
hash <- function(path, algorithm) digest::digest(readBin(path, "raw", n = file.info(path)$size), algo = algorithm, serialize = FALSE)
actual <- vapply(file.path(root, package$file), hash, character(1), algorithm = "sha256")
stopifnot(identical(unname(actual), as.character(package$sha256)),
  all(file.info(file.path(root, package$file))$size == package$bytes))
artifacts <- read.csv(file.path(root, "output/artifact_manifest.csv"), stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(artifacts$artifact), all(file.exists(file.path(root, artifacts$artifact))),
  identical(unname(tools::md5sum(file.path(root, artifacts$artifact))), as.character(artifacts$md5)))
for (i in seq_len(nrow(artifacts))) {
  generator <- file.path(root, artifacts$generator[[i]])
  label <- artifacts$generator_hash[[i]]
  if (grepl("^none:", artifacts$generator[[i]])) next
  stopifnot(file.exists(generator), grepl("^(md5|sha256):", label))
  algorithm <- sub(":.*$", "", label)
  stopifnot(identical(hash(generator, algorithm), sub("^[^:]+:", "", label)))
}
assets <- read.csv(file.path(root, "output/manuscript_assets.csv"), stringsAsFactors = FALSE)
stopifnot(all(file.exists(file.path(root, assets$package_file))))
actual_assets <- vapply(file.path(root, assets$package_file), hash, character(1), algorithm = "sha256")
stopifnot(identical(unname(actual_assets), as.character(assets$sha256)))
scope <- jsonlite::fromJSON(file.path(root, "output/provenance/conditional_bands/publication_checks.json"))
stopifnot(isTRUE(scope$all_publication_rows_pass), isTRUE(scope$point_estimates_preserved))
cat("DISTRIBUTED_ARTIFACTS_VERIFIED; no model fitting, posterior sampling or simulation\n")
cat("Package files:", nrow(package), "; canonical artifacts:", nrow(artifacts),
    "; manuscript assets:", nrow(assets), "\n")
