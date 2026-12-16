# Copilot instructions

## Project overview

This repository contains an R workflow for predicting Devonian fish interactions and diet/resource groups from modern fish interaction networks and trait data. It is a sequential, file-based analysis rather than an R package: scripts read CSV, XLSX, and RDS inputs, transform them, and write intermediate and final RDS/CSV outputs.

The main data flow is:

1. `scripts/1_combine and tidy modern interactions.R` combines the seven files in `data/modern_networks/` into a tidy modern interaction data set.
2. `scripts/2_trait_imputation.R` imputes missing modern traits with `missForest` and writes `out/Mig&GoImp.RDS`.
3. `scripts/3_tidy and combine modern and Devonian trait data.R` combines modern traits, imputed Devonian traits, taxonomy, and interaction data; it writes `species_site.rds` and `traits.rds`.
4. `scripts/4_update_random_forest_broad_diet.R` trains and evaluates `ranger` random-forest models, predicts Devonian diets, and writes model outputs and combined observed/predicted data.
5. `scripts/5_fit models to resource groups.R` fits downstream resource-group models from the combined outputs.
6. `scripts/6_Holm-adjusted p-values.R` applies Holm correction to model results.

`scripts/functions.R`, `scripts/all_functions_ranger.R`, and `scripts/Freedman-Lane function.R` contain shared modelling, train/test splitting, weighting, threshold/TSS, prediction, and permutation helpers. Prefer reusing these helpers over adding duplicate implementations.

## Running the workflow

There is no `DESCRIPTION`, `renv.lock`, Makefile, test directory, or configured lint/build command. The scripts do not provide a package-style entry point and several still use hard-coded paths such as `~/Documents/GitHub/DevFishInteract/`, `/Users/llew0024/Dropbox/...`, `code tidy/`, `modern networks/`, and `output data/`. Before running a stage, update those paths and ensure its input and output directories exist; do not silently substitute missing inputs.

Run an individual stage from the repository root with:

```sh
Rscript --vanilla "scripts/1_combine and tidy modern interactions.R"
Rscript --vanilla "scripts/2_trait_imputation.R"
Rscript --vanilla "scripts/3_tidy and combine modern and Devonian trait data.R"
Rscript --vanilla "scripts/4_update_random_forest_broad_diet.R"
Rscript --vanilla "scripts/5_fit models to resource groups.R"
Rscript --vanilla "scripts/6_Holm-adjusted p-values.R"
```

These are analysis scripts, not isolated tests; later stages depend on files produced by earlier stages and on additional external inputs referenced in the scripts. For a single-script syntax check without executing it:

```sh
Rscript --vanilla -e 'parse(file = commandArgs(trailingOnly = TRUE)[1]); cat("parse OK\n")' "scripts/4_update_random_forest_broad_diet.R"
```

Required packages currently imported by the scripts include `data.table`, `dplyr`, `emmeans`, `ggplot2`, `missForest`, `ordinal`, `ranger`, `readxl`, `rfishbase`, and `tidyr`. Install/use the project’s R 4.x environment and confirm package availability before running a stage.

## Conventions and implementation details

- Preserve the pipeline’s stage order and intermediate-file contracts. A downstream script generally expects a specific RDS object shape, not merely a file with the same name.
- Treat interaction records as both observed links and generated pseudo-absences. The random-forest helpers deliberately control row/species/community splits, absence-to-presence ratios, suitable prey-size sampling, weights, thresholds, and TSS; changes to these choices alter model evaluation and are not cosmetic refactors.
- The random-forest stage uses taxonomic, trait, phylogenetic, size-range, and geographic/community information. Helper functions identify taxonomic columns by names containing `Name`, and several model formulas explicitly remove taxonomic name columns; preserve those column-name conventions when changing input preparation.
- `ranger` models commonly use repeated train/test resampling, variable importance, probability predictions, threshold optimisation, and weighted evaluation. Keep random seeds and sampling logic explicit when adding or modifying analyses so results remain reproducible.
- The scripts rely heavily on `setwd()` and relative paths. When making paths portable, change the relevant stage and its sourced scripts together; do not fix only one caller while leaving a sourced helper or downstream stage pointed at a legacy directory.
- Shared scripts are sourced into the analysis environment. Avoid introducing top-level side effects, implicit working-directory assumptions, or objects whose names collide with the large shared helper files.
- Outputs are written as RDS for structured intermediate data and CSV for tabular results/predictions. Preserve column names and factor/logical encodings expected by later modelling code.
- The repository contains large, computation-heavy exploratory scripts, especially `scripts/4_update_random_forest_broad_diet.R` and `scripts/all_functions_ranger.R`. Make focused edits and validate the smallest affected stage or helper before attempting the full workflow.
