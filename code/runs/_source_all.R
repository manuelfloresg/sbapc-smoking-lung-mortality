# Replication implementation. Effective settings are supplied by configs/.

`%||%` <- function(x, y) if (is.null(x)) y else x

if (!exists("project_root") || !dir.exists(project_root)) {
  project_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

if (!exists("BAPC_PATHS")) {
  source(file.path(project_root, "runs", "_runtime_setup.R"))
}

source(file.path(project_root, "R", "00_defaults.R"))
source(file.path(project_root, "R", "01_core_helpers.R"))
source(file.path(project_root, "R", "01b_engine_consistency_helpers.R"))
source(file.path(project_root, "R", "01c_prediction_rebuild_helpers.R"))

source(file.path(project_root, "adapters", "build_inputs_real.R"))
source(file.path(project_root, "adapters", "build_inputs_sim.R"))

source(file.path(project_root, "R", "02_stage_models.R"))
source(file.path(project_root, "R", "03_pipeline_sex.R"))
source(file.path(project_root, "R", "04_pipeline_both.R"))
source(file.path(project_root, "R", "05_postprocess.R"))
source(file.path(project_root, "R", "06_qc.R"))

source(file.path(project_root, "R", "31_diagnostics_against_truth.R"))
source(file.path(project_root, "R", "07_prevalence_scenarios.R"))
install_reference_prevalence_scenarios()

message(">>> SBAPC Environment Loaded Successfully.")
