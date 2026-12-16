## Focused smoke tests for pipeline invariants.

root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
root <- normalizePath(root_env, mustWork = TRUE)
source(file.path(root, "scripts", "pipeline_config.R"))

sample_data <- data.frame(
  Species = c("A", "B"),
  resource_group = c("plants/algae", "vertebrates")
)

stopifnot(identical(require_columns(sample_data, c("Species", "resource_group")), sample_data))

missing_columns_error <- tryCatch(
  require_columns(sample_data, "community"),
  error = identity
)
stopifnot(inherits(missing_columns_error, "error"))

stopifnot(file.exists(pipeline_path("scripts", "1_combine and tidy modern interactions.R")))
stopifnot(file.exists(pipeline_path("data", "modern_networks")))

message("Pipeline smoke tests passed.")
