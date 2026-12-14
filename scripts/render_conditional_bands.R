# Render conditional mortality intervals from completed joint annual summaries.
# This helper does not fit models, sample posteriors, or modify its inputs.

render_joint_bands <- function(package_root, summary_file, output_dir,
                              base_data_file = file.path(package_root, "output", "supporting", "section5",
                                                         "fig_uruguay_lung_mortality_by_sex_data.csv"),
                              point_relative_tolerance = 1e-8) {
  for (pkg in c("ggplot2", "dplyr", "tibble", "jsonlite"))
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg)
  if (.Platform$OS.type == "windows")
    try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE)
  package_root <- normalizePath(package_root, winslash = "/", mustWork = TRUE)
  summary_file <- normalizePath(summary_file, winslash = "/", mustWork = TRUE)
  base_data_file <- normalizePath(base_data_file, winslash = "/", mustWork = TRUE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
  if (identical(output_dir, dirname(base_data_file)))
    stop("Render to a new directory; input data must remain unchanged.")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  input_paths <- c(summary_file, base_data_file)
  hashes_before <- unname(tools::md5sum(input_paths))
  base <- read.csv(base_data_file, stringsAsFactors = FALSE)
  joint <- read.csv(summary_file, stringsAsFactors = FALSE)
  required <- c("cause", "sex", "period", "scenario", "point", "lower", "upper")
  stopifnot(all(required %in% names(joint)), all(c("source", "scenario", "sex", "period", "deaths", "lwr", "upr", "projection_zone") %in% names(base)))
  key <- function(d) paste(d$sex, as.integer(d$period), d$scenario, sep = "|")
  lung <- joint[joint$cause == "lung" & joint$sex %in% c("M", "F"), , drop = FALSE]
  stopifnot(nrow(lung) > 0L, !anyDuplicated(key(lung)))
  selected <- which(base$source == "Projected")
  index <- match(key(base[selected, , drop = FALSE]), key(lung))
  if (anyNA(index)) stop("Joint intervals do not cover every plotted lung projection: ",
                         paste(key(base[selected[is.na(index)], , drop = FALSE]), collapse = ", "))
  selected_joint <- lung[index, , drop = FALSE]
  point_error <- abs(base$deaths[selected] - selected_joint$point) / pmax(1, abs(base$deaths[selected]))
  stopifnot(all(is.finite(point_error)), max(point_error) <= point_relative_tolerance,
            all(is.finite(selected_joint$lower)), all(is.finite(selected_joint$upper)),
            all(selected_joint$lower >= 0), all(selected_joint$upper >= selected_joint$lower))
  revised <- base
  revised$lwr[selected] <- selected_joint$lower
  revised$upr[selected] <- selected_joint$upper
  stopifnot(identical(revised$deaths, base$deaths), identical(revised$period, base$period),
            identical(revised$projection_zone, base$projection_zone))

  # Evaluate only the existing plotting definitions; do not source any runner.
  definitions <- new.env(parent = globalenv())
  load_definitions <- function(path, wanted) {
    expressions <- parse(path, keep.source = FALSE, encoding = "UTF-8")
    found <- character()
    for (expr in expressions) {
      if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]])) {
        name <- as.character(expr[[2]])
        if (name %in% wanted) {
          eval(expr, envir = definitions)
          found <- c(found, name)
        }
      }
    }
    if (!setequal(found, wanted)) stop("Missing plotting definitions: ", paste(setdiff(wanted, found), collapse = ", "))
  }
  load_definitions(file.path(package_root, "code", "R", "09_figures_maintext.R"),
                   c("paper_base_family", "theme_paper_main"))
  load_definitions(file.path(package_root, "code", "runs", "uruguay_products.R"),
                   c("URUGUAY_SCENARIOS", "URUGUAY_SCEN_LABELS", "URUGUAY_COLORS", "URUGUAY_ZONE_LINETYPES",
                     "prepare_segmented_lines", "plot_uruguay_lung_mortality_by_sex"))
  revised$scenario_label <- factor(revised$scenario_label,
    levels = unname(definitions$URUGUAY_SCEN_LABELS[definitions$URUGUAY_SCENARIOS]))
  revised$sex_label <- factor(revised$sex_label, levels = c("Male", "Female"))
  revised$projection_zone <- factor(revised$projection_zone,
    levels = c("historical", "credible", "caution", "risky", "beyond_max"))
  definitions$build_uruguay_lung_mortality_by_sex_data <- function(run_list) tibble::as_tibble(revised)
  plot <- definitions$plot_uruguay_lung_mortality_by_sex(NULL)
  stem <- file.path(output_dir, "fig_uruguay_lung_mortality_by_sex")
  have_svg <- capabilities("cairo")
  if (file.exists(paste0(stem, ".svg")) && !have_svg)
    stop("Cairo support is required to replace an existing SVG interval display.")
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = 7.4, height = 4.6,
                  bg = "white", device = grDevices::cairo_pdf)
  grDevices::png(paste0(stem, ".png"), width = 7.4, height = 4.6, units = "in",
                 res = 180, bg = "white", type = "cairo")
  tryCatch(print(plot), finally = grDevices::dev.off())
  if (have_svg)
    ggplot2::ggsave(paste0(stem, ".svg"), plot, width = 7.4, height = 4.6,
                    bg = "white", device = grDevices::svg)
  write.csv(revised, paste0(stem, "_data.csv"), row.names = FALSE)
  stopifnot(identical(hashes_before, unname(tools::md5sum(input_paths))))
  products <- list.files(output_dir, pattern = "^fig_uruguay_lung_mortality_by_sex[._]", full.names = TRUE)
  style_files <- c("code/R/09_figures_maintext.R", "code/runs/uruguay_products.R")
  record <- list(status = "complete", scope = "joint conditional mortality intervals; unchanged plug-in points",
                 generator = "scripts/render_conditional_bands.R",
                 generator_md5 = unname(tools::md5sum(file.path(package_root, "scripts", "render_conditional_bands.R"))),
                 source_data_md5 = hashes_before[[2]], joint_summary_md5 = hashes_before[[1]],
                 plotted_projection_rows = length(selected), scenarios = sort(unique(base$scenario[selected])),
                 years = range(base$period[selected]), max_relative_point_difference = max(point_error),
                 styles = "Original plotting functions, colors, horizon factors and figure dimensions",
                 model_fits = 0L, posterior_samples_generated = 0L,
                 style_sources = data.frame(file = style_files,
                   md5 = unname(tools::md5sum(file.path(package_root, style_files)))),
                 products = data.frame(file = basename(products), md5 = unname(tools::md5sum(products))))
  jsonlite::write_json(record, file.path(output_dir, "joint_band_figure_provenance.json"),
                        auto_unbox = TRUE, pretty = TRUE)
  invisible(list(plot = plot, data = revised, provenance = record))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  value <- function(flag) {
    i <- match(flag, args)
    if (is.na(i) || i == length(args)) stop("Supply ", flag)
    args[[i + 1L]]
  }
  render_joint_bands(package_root = value("--package-root"), summary_file = value("--summary"),
                     output_dir = value("--output-dir"))
}
