## Reproducible, cache-aware pipeline runner

root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)
source(file.path(project_root, "scripts", "pipeline_config.R"))

force <- identical(Sys.getenv("DEVFISH_FORCE"), "1")
run_stage <- function(label, script, outputs = character()) {
  if (!force && length(outputs) > 0L && all(file.exists(outputs))) {
    message("Skipping ", label, " (cached outputs found).")
    return(invisible(FALSE))
  }
  message("Running ", label)
  source(file.path(project_root, "scripts", script), local = .GlobalEnv)
  invisible(TRUE)
}

run_stage(
  "trait imputation",
  "2_trait_imputation_upd.R",
  file.path(pipeline$output_dir, "Mig&GoImp.RDS")
)

run_stage(
  "trait assembly",
  "3_tidy and combine modern and Devonian trait data_upd.R",
  c(
    file.path(pipeline$output_dir, "species_site.rds"),
    file.path(pipeline$output_dir, "traits.rds")
  )
)

run_stage(
  "random-forest modelling",
  "4_update_random_forest_broad_diet_upd.R",
  c(
    file.path(pipeline$output_dir, "comb_obs.rds"),
    file.path(pipeline$output_dir, "comb_predict.rds")
  )
)

run_stage(
  "resource-group inference",
  "5_fit models to resource groups_upd.R",
  file.path(pipeline$output_dir, "resource_group_model_results.rds")
)

run_stage(
  "Holm adjustment",
  "6_Holm-adjusted p_upd.R",
  file.path(pipeline$output_dir, "resource_group_model_results_holm.rds")
)

message("Pipeline complete.")
