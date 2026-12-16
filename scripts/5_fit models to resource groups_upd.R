## Resource-group inference from grouped interaction counts

root_env <- Sys.getenv("DEVFISH_ROOT", unset = "")
if (!nzchar(root_env)) root_env <- getwd()
project_root <- normalizePath(root_env, mustWork = TRUE)
source(file.path(project_root, "scripts", "pipeline_config.R"))

obs_path <- file.path(pipeline$output_dir, "comb_obs.rds")
pred_path <- file.path(pipeline$output_dir, "comb_predict.rds")
require_files(c(obs_path, pred_path))

required_columns <- c("community", "time", "habitat", "climate", "interact")

summarise_resource <- function(x) {
  require_columns(x, required_columns)
  x |>
    dplyr::group_by(community, time, habitat, climate) |>
    dplyr::summarise(
      k = sum(as.numeric(as.character(interact)) == 1L),
      n = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      time = factor(time),
      habitat = factor(habitat),
      climate = factor(climate)
    )
}

design_report <- function(data, dataset, resource_group) {
  cells <- as.data.frame(with(data, table(time, habitat, climate)))
  names(cells)[4] <- "n"
  empty_cells <- sum(cells$n == 0L)
  model_matrix <- stats::model.matrix(~ time + habitat + climate, data = data)
  rank <- qr(model_matrix)$rank
  estimable <- rank == ncol(model_matrix)

  data.frame(
    dataset = dataset,
    resource_group = resource_group,
    communities = dplyr::n_distinct(data$community),
    observations = sum(data$n),
    empty_time_habitat_climate_cells = empty_cells,
    model_columns = ncol(model_matrix),
    model_rank = rank,
    full_fixed_effect_design_estimable = estimable,
    stringsAsFactors = FALSE
  )
}

fit_resource_model <- function(data, dataset, resource_group) {
  report <- design_report(data, dataset, resource_group)
  if (!report$full_fixed_effect_design_estimable) {
    warning(
      dataset, "/", resource_group,
      ": fixed-effect design is rank deficient; returning design diagnostics only."
    )
    return(list(
      report = report,
      results = data.frame()
    ))
  }

  fit <- stats::glm(
    cbind(k, n - k) ~ time + habitat + climate,
    family = stats::binomial(),
    data = data
  )
  tests <- stats::drop1(fit, test = "Chisq")
  tests <- tests[rownames(tests) != "<none>", , drop = FALSE]

  results <- data.frame(
    dataset = dataset,
    resource_group = resource_group,
    predictor = rownames(tests),
    df = tests$Df,
    statistic = tests$`LRT`,
    p_value = tests$`Pr(>Chi)`,
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  list(report = report, results = results)
}

run_models <- function(collection, dataset) {
  resource_names <- names(collection)
  fits <- lapply(resource_names, function(resource_group) {
    data <- summarise_resource(collection[[resource_group]])
    fit_resource_model(data, dataset, resource_group)
  })

  reports <- do.call(rbind, lapply(fits, `[[`, "report"))
  results <- do.call(rbind, lapply(fits, `[[`, "results"))
  list(reports = reports, results = results)
}

obs <- readRDS(obs_path)
pred <- readRDS(pred_path)

obs_results <- run_models(obs, "modern_observed")
pred_results <- run_models(pred, "modern_predicted")

results <- rbind(obs_results$results, pred_results$results)
if (nrow(results) > 0L) {
  results$p_holm <- ave(
    results$p_value,
    results$dataset,
    FUN = function(p) p.adjust(p, method = "holm")
  )
}

reports <- rbind(obs_results$reports, pred_results$reports)
save_pipeline_object(
  reports,
  file.path(pipeline$output_dir, "resource_group_design_diagnostics.rds")
)
save_pipeline_object(
  results,
  file.path(pipeline$output_dir, "resource_group_model_results.rds")
)
write.csv(
  reports,
  file.path(pipeline$output_dir, "resource_group_design_diagnostics.csv"),
  row.names = FALSE
)
write.csv(
  results,
  file.path(pipeline$output_dir, "resource_group_model_results.csv"),
  row.names = FALSE
)

print(reports)
print(results)
