# Central configuration for the DevFishInteract analysis pipeline.
root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)

pipeline <- list(
  root = project_root,
  seed = 123,
  threads = 1L,
  grid_workers = max(1L, min(4L, parallel::detectCores(logical = FALSE))),
  rf_repeats = 5L,
  permutation_repeats = 10000L,
  output_dir = file.path(project_root, "out"),
  figure_dir = file.path(project_root, "figs")
)

dir.create(pipeline$output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pipeline$figure_dir, recursive = TRUE, showWarnings = FALSE)

pipeline_path <- function(...) {
  file.path(pipeline$root, ...)
}

require_columns <- function(data, columns, object_name = deparse(substitute(data))) {
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns) > 0L) {
    stop(
      object_name, " is missing required columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(data)
}

require_files <- function(files) {
  missing_files <- files[!file.exists(files)]
  if (length(missing_files) > 0L) {
    stop(
      "Required input files are missing:\n",
      paste(missing_files, collapse = "\n"),
      call. = FALSE
    )
  }
  invisible(files)
}

save_pipeline_object <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(object, path)
  invisible(path)
}
