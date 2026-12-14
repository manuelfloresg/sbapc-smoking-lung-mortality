# Replication implementation. Effective settings are supplied by configs/.

options(encoding = "UTF-8")
if (.Platform$OS.type == "windows") try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE)
args <- commandArgs(trailingOnly = TRUE)
value <- function(flag, default = NULL) {
  k <- match(flag, args)
  if (is.na(k)) return(default)
  if (k == length(args)) stop("Missing value for ", flag)
  args[[k + 1L]]
}
extra_lib <- value("--library", Sys.getenv("BAPC_R_LIB", unset = ""))
if (nzchar(extra_lib)) .libPaths(unique(c(extra_lib, .libPaths())))
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install the ggplot2 dependency before generating the diagram.")
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (!length(script_arg)) stop("Invoke this file with Rscript so its repository root can be resolved.")
script <- normalizePath(sub("^--file=", "", script_arg[[1]]), winslash = "/", mustWork = TRUE)
repo <- normalizePath(file.path(dirname(script), ".."), winslash = "/", mustWork = TRUE)
data_dir <- normalizePath(value("--data-dir", file.path(repo, "data/analysis_ready")), winslash = "/", mustWork = TRUE)
out_dir <- value("--output-dir", file.path(repo, "output/figures/appendixD"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, winslash = "/", mustWork = TRUE)
prev_path <- file.path(data_dir, "uruguay_smoking_prevalence_aggregated.csv")
mort_path <- file.path(data_dir, "uruguay_mortality_smooth_cancer.csv")
stopifnot(file.exists(prev_path), file.exists(mort_path))
prev <- read.csv(prev_path, fileEncoding = "UTF-8", check.names = FALSE)
prev <- prev[prev$age >= 20 & prev$age <= 65 & prev$period >= 1998 & prev$period <= 2022 &
             is.finite(prev$neff) & prev$neff >= 3 & prev$y_eff >= 0 & prev$y_eff <= prev$neff, ]
retained <- lapply(split(prev, prev$sex), function(d) {
  counts <- table(d$inst)
  d[d$inst %in% names(counts)[counts > 2], ]
})
prev <- do.call(rbind, retained)
survey_years <- sort(unique(prev$period))
stopifnot(length(survey_years) == 14L, min(survey_years) == 2001L, max(survey_years) == 2022L)
cells <- unique(prev[c("period", "age")])
mort <- read.csv(mort_path, fileEncoding = "UTF-8", check.names = FALSE)
mort <- mort[mort$causa2 == "pulmón" & mort$edad >= 35 & mort$edad <= 89, ]
available_mort <- range(mort[["año"]])
stopifnot(identical(as.integer(available_mort), c(1952L, 2022L)))
layers <- c("A. Smoking prevalence: retained survey cells",
            "B. Incidence: registry source and completed model domain",
            "C. Mortality: available history and main fitting window")
cells$layer <- factor(layers[[1]], levels = layers)
cells$coverage <- "Retained survey cells"
registry_blocks <- data.frame(start = c(2002, 2007, 2012, 2017), end = c(2006, 2011, 2016, 2021))
source_rects <- data.frame(
  layer = factor(c(rep(layers[[2]], 4), layers[[3]]), levels = layers),
  xmin = c(registry_blocks$start - 0.5, available_mort[[1]] - 0.5),
  xmax = c(registry_blocks$end + 0.5, available_mort[[2]] + 0.5),
  ymin = c(rep(-0.5, 4), 34.5), ymax = c(rep(95.5, 4), 89.5),
  coverage = c(rep("Grouped registry support", 4), "Available mortality support"))
domains <- data.frame(layer = factor(layers[2:3], levels = layers),
  xmin = 1997.5, xmax = 2022.5, ymin = 34.5, ymax = 89.5,
  definition = "Main model domain")
cohorts <- do.call(rbind, lapply(seq(1900, 2000, by = 20), function(cohort) {
  x1 <- max(1950, cohort); x2 <- min(2025, cohort + 95)
  if (x1 >= x2) return(NULL)
  data.frame(x = x1, xend = x2, y = x1 - cohort, yend = x2 - cohort)
}))
notes <- data.frame(layer = factor(layers, levels = layers), x = 1951, y = 93,
  label = c("14 survey years, 2001-2022; ages 20-65",
            "Four source blocks, 2002-2021; grouped ages 0-84 and open 85+",
            "Available 1952-2022; main fit 1998-2022, ages 35-89"))
open_age <- data.frame(layer = factor(layers[[2]], levels = layers),
  x = 2001.5, xend = 2021.5, y = 84.5, yend = 84.5)
g <- ggplot2::ggplot() +
  ggplot2::geom_segment(data = cohorts, ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
    colour = "grey78", linewidth = 0.25) +
  ggplot2::geom_rect(data = source_rects,
    ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = coverage),
    colour = "white", linewidth = 0.3, alpha = 0.64) +
  ggplot2::geom_tile(data = cells, ggplot2::aes(x = period, y = age, fill = coverage),
    width = 0.85, height = 0.85) +
  ggplot2::geom_segment(data = open_age,
    ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
    colour = "#98723F", linewidth = 0.45, linetype = "dotted") +
  ggplot2::geom_rect(data = domains,
    ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, linetype = definition),
    colour = "#222222", fill = NA, linewidth = 0.7) +
  ggplot2::geom_text(data = notes, ggplot2::aes(x = x, y = y, label = label),
    hjust = 0, vjust = 0.5, size = 3.15) +
  ggplot2::facet_wrap(~layer, ncol = 1) +
  ggplot2::scale_fill_manual(name = NULL, values = c(
    "Retained survey cells" = "#31688E", "Grouped registry support" = "#E8BE82",
    "Available mortality support" = "#95BDB5")) +
  ggplot2::scale_linetype_manual(name = NULL, values = c("Main model domain" = "solid")) +
  ggplot2::scale_x_continuous(breaks = seq(1950, 2025, by = 10), limits = c(1949.5, 2025.5), expand = c(0, 0)) +
  ggplot2::scale_y_continuous(breaks = c(0, 20, 35, 65, 85, 90), limits = c(-0.5, 96), expand = c(0, 0)) +
  ggplot2::labs(x = "Calendar year", y = "Age",
    caption = paste(
      "Survey tiles show retained age-year cells in at least one sex. Diagonals denote birth cohorts.",
      "Incidence shading represents grouped source support; the open 85+ group extends to the upper plotting edge.",
      "The outlined incidence domain includes reconstructed/completed cells and does not imply observations at ages 86-89.", sep = "\n")) +
  ggplot2::theme_bw(base_size = 10.5, base_family = "sans") +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.grid.major = ggplot2::element_line(colour = "grey93", linewidth = 0.25),
    strip.background = ggplot2::element_rect(fill = "#F1F4F6", colour = "grey75"),
    strip.text = ggplot2::element_text(face = "bold", hjust = 0),
    legend.position = "bottom", legend.box = "vertical", legend.text = ggplot2::element_text(size = 8.5),
    plot.caption = ggplot2::element_text(hjust = 0, size = 8.2, lineheight = 1.1),
    plot.margin = ggplot2::margin(7, 10, 7, 7)) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1), linetype = ggplot2::guide_legend(nrow = 1))
ggplot2::ggsave(file.path(out_dir, "fig_lexis.png"), g, width = 8.8, height = 8.5, dpi = 220, bg = "white")
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
ggplot2::ggsave(file.path(out_dir, "fig_lexis.pdf"), g, width = 8.8, height = 8.5, device = pdf_device, bg = "white")
metadata <- data.frame(layer = c("prevalence", "incidence_source", "incidence_model_domain", "mortality_available", "mortality_main_fit"),
  year_min = c(2001, 2002, 1998, 1952, 1998), year_max = c(2022, 2021, 2022, 2022, 2022),
  age_min = c(20, 0, 35, 35, 35), age_max = c("65", "85+ open", "89 completed domain", "89", "89"),
  status = c("14 irregular survey years; retained cells", "four grouped registry blocks", "reconstructed/completed, not all directly observed", "available annual input", "main SBAPC fitting window"))
write.csv(metadata, file.path(out_dir, "fig_lexis_support_metadata.csv"), row.names = FALSE)
write.csv(data.frame(year = survey_years), file.path(out_dir, "fig_lexis_survey_years.csv"), row.names = FALSE)
write.csv(data.frame(path = c(prev_path, mort_path, script), md5 = unname(tools::md5sum(c(prev_path, mort_path, script)))),
  file.path(out_dir, "fig_lexis_source_manifest.csv"), row.names = FALSE)
cat("LEXIS_SUPPORT_DIAGRAM_COMPLETED_NO_ESTIMATION\n")
