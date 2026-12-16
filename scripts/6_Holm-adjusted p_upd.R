## Report Holm-adjusted resource-group inference

root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)
source(file.path(project_root, "scripts", "pipeline_config.R"))

results_path <- file.path(pipeline$output_dir, "resource_group_model_results.rds")
require_files(results_path)

results <- readRDS(results_path)
if (!all(c("dataset", "resource_group", "predictor", "p_value") %in% names(results))) {
  stop("The resource-group results object has an unexpected schema.", call. = FALSE)
}

if (nrow(results) > 0L) {
  results$p_holm <- ave(
    results$p_value,
    results$dataset,
    FUN = function(p) p.adjust(p, method = "holm")
  )
}

save_pipeline_object(
  results,
  file.path(pipeline$output_dir, "resource_group_model_results_holm.rds")
)
write.csv(
  results,
  file.path(pipeline$output_dir, "resource_group_model_results_holm.csv"),
  row.names = FALSE
)

print(results)
