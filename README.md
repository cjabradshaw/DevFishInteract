# Similarity in fish trophic associations across deep time despite taxonomic and trait turnover
<img align="right" src="www/elpistostegeTransp.png" width="300" style="margin-top: 20px"></a>

Analysis code for predicting Devonian fish interactions and broad diet/resource-group use from modern fish interaction networks, trait data, and Devonian fossil traits.

Numbered scripts are intended to be run in order because each stage writes objects consumed by later stages.

## requirements

Use R 4.x with the following packages:

```r
install.packages(c(
  "data.table", "dplyr", "emmeans", "ggplot2", "missForest",
  "ordinal", "ranger", "readxl", "tidyr"
))
```

Open the repository root as the RStudio project directory, or set it explicitly before running a script:

```r
project_root <- "~/Documents/GitHub/DevFishInteract"
setwd(project_root)
```

Scripts use `setwd()` and relative paths. Running them from another directory can make them read or write the wrong files.

## input data

- `data/modern_networks/` contains seven modern interaction-network CSV files.
- `data/traits/` contains modern trait RDS files and the Devonian trait/taxonomy workbook.
- `data/taxonomy/taxonomy.xlsx` contains taxonomy used during trait preparation.
- `data/diet/diet_data.csv` contains Devonian stomach-content comparison data used in script 4.
- `data/diet/` also contains the four workbook inputs expected by script 6 for Holm adjustment.

Do not rename columns in the input files casually. The model scripts depend on names such as `Species`, `consumer`, `resource`, `resource_group`, `food_groups`, `community`, `habitat`, and `climate`.

## pipeline

Run the stages from the repository root in this order.

For a cache-aware run using the updated modelling and inference stages:

```sh
Rscript --vanilla scripts/run_pipeline.R
```

By default, stages with existing outputs are skipped. To force a complete
rerun:

```sh
DEVFISH_FORCE=1 Rscript --vanilla scripts/run_pipeline.R
```

The original numbered scripts remain available for comparison. The runner
uses portable preprocessing variants
`1_combine and tidy modern interactions_upd.R`,
`2_trait_imputation_upd.R`, and
`3_tidy and combine modern and Devonian trait data_upd.R`, followed by
`4_update_random_forest_broad_diet_upd.R`,
`5_fit models to resource groups_upd.R`, and
`6_Holm-adjusted p_upd.R` for the revised workflow.

### 1. combine and tidy modern interactions

File: `scripts/1_combine and tidy modern interactions.R`

Reads the 7 modern interaction CSVs, standardises resource categories, adds community identifiers, and creates the combined interaction object `ints` in the script environment.

run in RStudio with **Source**, or from a terminal:

```sh
Rscript --vanilla "scripts/1_combine and tidy modern interactions.R"
```

This script is also sourced by scripts 3 and 4. It does not write a persistent output file by itself.

### 2. impute Devonian traits

file: `scripts/2_trait_imputation.R`

Reads the Devonian trait workbook and taxonomy workbook, cleans trait and taxonomy fields, and uses `missForest` to impute missing traits. The selected imputation settings are documented in the script near the `missForest()` call.

```sh
Rscript --vanilla "scripts/2_trait_imputation.R"
```

Output:

```text
out/Mig&GoImp.RDS
```

### 3. combine modern and Devonian traits

File: `scripts/3_tidy and combine modern and Devonian trait data.R`

Sources script 1, reads all modern trait RDS files, reads the imputed Devonian traits, standardises species names and trait fields, removes/repairs duplicate records and outliers, converts morphometrics to proportions of total length, and creates the combined trait table.

```sh
Rscript --vanilla "scripts/3_tidy and combine modern and Devonian trait data.R"
```

Outputs:

```text
out/species_site.rds
out/traits.rds
```

`species_site.rds` maps modern species to their sampling community. `traits.rds` is the combined modern/Devonian trait data used by script 4.

### 4. fit random-forest interaction models and generate plots

File: `scripts/4_update_random_forest_broad_diet.R`

This is the main computational stage:

1. sources scripts 1 and 3 into temporary environments
2. cleans species names and separates fish-fish interactions from broad resource groups
3. generates pseudo-noninteractions and trains `ranger` models
4. evaluates models with repeated train/test splits, confusion matrices, TSS, thresholds, and variable-importance calculations
5. applies models to Devonian and modern data
6. builds diet-breadth and resource-group summaries
7. fits ordinal models and community-level linear models
8. runs Freedman-Lane permutation tests
9. writes the combined objects needed by script 5.

```sh
Rscript --vanilla "scripts/4_update_random_forest_broad_diet.R"
```

This stage can be computationally expensive. In RStudio, use **Source** only after the inputs from stages 1–3 are available. For debugging, run selected sections with **Run Current Line/Selection** after the required objects have been created.

outputs include:

```text
out/dev_preds28Aug26.csv
out/Devonian_predicted_resource_groups16Dec.rds
out/mod_observed_resource_groups1Sept26.rds
out/mod_predicted_resource_groups1Sept26.rds
out/mod_observed_dev_tab1Sept26.rds
out/mod_predicted_dev_tab1Sept26.rds
out/comb_obs.rds
out/comb_predict.rds
```

PDF figures written to:

```text
figs/
```

Create this directory before running the script if it does not already exist:

```r
dir.create("figs", recursive = TRUE, showWarnings = FALSE)
```

Close each device with `dev.off()`; if a PDF is empty or incomplete, check `dev.list()` and close any open graphics devices before rerunning.

Script 4 also calls `read_excel()`. In an interactive RStudio session, load `readxl` before sourcing it:

```r
library(readxl)
source("scripts/4_update_random_forest_broad_diet.R")
```

The equivalent terminal command is:

```sh
Rscript --vanilla -e 'library(readxl); source("scripts/4_update_random_forest_broad_diet.R")'
```

### 5. fit resource-group models

File: `scripts/5_fit models to resource groups.R`

Reads `out/comb_obs.rds` and `out/comb_predict.rds`, summarises interactions by community/time/habitat/climate, fits community-proportion linear models, builds result tables, and runs Freedman-Lane permutation tests for observed and predicted modern resource groups.

```sh
Rscript --vanilla "scripts/5_fit models to resource groups.R"
```

The script currently prints results and keeps optional CSV exports commented out. Uncomment or replace those `write.csv()` lines when tabular output is required.

### 6. Holm-adjust type 1 probabilities

File: `scripts/6_Holm-adjusted p.R`

Reads the four Excel workbooks in `data/diet/`, applies Holm adjustment within resource groups where appropriate, and prints the adjusted results.

```sh
Rscript --vanilla "scripts/6_Holm-adjusted p.R"
```

The script currently does not write a new workbook or CSV. Save the resulting objects explicitly if adjusted tables need to be archived.

## RStudio plotting and PDF output

Script 4 generates plots while it runs, but the saved RDS summary tables can also be plotted later in an RStudio session without rerunning the random-forest models.

Paste this helper into the RStudio console or a temporary R script:

```r
save_barplot_pdf <- function(tab, file, legend, xlab, ylab,
                             width = 7, height = 5) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)

  tab <- as.matrix(tab)
  barplot(
    tab,
    beside = TRUE,
    col = c("skyblue", "orange"),
    xlab = xlab,
    ylab = ylab,
    ylim = c(0, max(tab, na.rm = TRUE) * 1.1)
  )
  abline(h = 0, lwd = 2)
  legend("topright", legend = legend,
         fill = c("skyblue", "orange"))
  invisible(file)
}
```

For example, recreate the two diet-breadth PDFs from the saved summaries:

```r
setwd("~/Documents/GitHub/DevFishInteract")

yvals_observed <- readRDS("out/mod_observed_dev_tab1Sept26.rds")
yvals_predicted <- readRDS("out/mod_predicted_dev_tab1Sept26.rds")

save_barplot_pdf(
  yvals_observed,
  "figs/modern (observed) vs Devonian.pdf",
  legend = c("modern (observed)", "Devonian (predicted)"),
  xlab = "# food groups consumed",
  ylab = "Prop. of fish sp."
)

save_barplot_pdf(
  yvals_predicted,
  "figs/modern (predicted) vs Devonian.pdf",
  legend = c("modern (predicted)", "Devonian (predicted)"),
  xlab = "# food groups consumed",
  ylab = "Prop. of fish sp."
)
```

To inspect a PDF immediately in RStudio:

```r
file.show("figs/modern (observed) vs Devonian.pdf")
```

For interactive inspection instead of PDF output, omit the `pdf()`/`dev.off()` wrapper and run the `barplot()` call directly in the Console. In the **Plots** pane, use **Export** to save the displayed plot as PDF, PNG, or SVG.

When modifying plot code inside script 4, run the analysis through the point where the required object is created, then select only the plotting block and click **Run**. For example, the first diet-breadth plot uses `yvals`, the second uses `yvals2`, and the resource-group plots use `yvals3` and `yvals4`. The latter two are created during the same script run and are not currently saved as standalone RDS files.

## validation and troubleshooting

Run the focused smoke tests from the repository root:

```sh
Rscript --vanilla tests/test_pipeline.R
```

The revised resource-group analysis writes:

```text
out/resource_group_design_diagnostics.csv
out/resource_group_model_results.csv
out/resource_group_model_results_holm.csv
```

The design diagnostics report empty time/habitat/climate cells and fixed-effect
matrix rank before model results are interpreted. Resource-group inference now
uses grouped binomial models (`cbind(k, n - k)`) rather than treating
proportions with unequal denominators as ordinary least-squares responses.

Check that a script parses without executing the analysis:

```sh
Rscript --vanilla -e 'parse(file = commandArgs(trailingOnly = TRUE)[1]); cat("parse OK\n")' \
  "scripts/4_update_random_forest_broad_diet.R"
```

Check required packages are available:

```r
required <- c(
  "data.table", "dplyr", "emmeans", "ggplot2", "missForest",
  "ordinal", "ranger", "readxl", "tidyr"
)
setdiff(required, rownames(installed.packages()))
```

Common failure points are missing input RDS/CSV files, running from the wrong working directory, missing `figs/`, and stale objects left in the RStudio Global Environment. For a clean run, restart R with **Session > Restart R**, set the repository root, and run the numbered stages in order.

The ordinal model in script 4 can estimate effectively zero between-community variance for predicted data. The script detects this boundary case and refits the predicted model without the random effect so `emmeans` can calculate its covariance matrix.

<br>
<p><a href="https://www.flinders.edu.au"><img align="bottom-left" src="www/Flinders_University_Logo_Horizontal_RGB_Master.png" alt="Flinders University logo" height="40" style="margin-top: 20px"></a> &nbsp; <a href="https://globalecologyflinders.com"><img align="bottom-left" src="www/GEL Logo Kaurna New Transp-2.png" alt="GEL logo" height="85" style="margin-top: 20px"></a> &nbsp; <a href="https://www.uqar.ca"><img align="bottom-left" src="www/UQARlogo.png" alt="UQAR logo" height="70" style="margin-top: 20px"></a><a href="https://www.msu.ac.th/eng/"><img align="bottom-left" src="www/MahasarakhamUlogo.png" alt="MU logo" height="95" style="margin-top: 20px"></a> &nbsp; &nbsp; &nbsp; <a href="https://commission.europa.eu/about/departments-and-executive-agencies/joint-research-centre_en"><img align="bottom-left" src="www/JRClogoTransp.png" alt="Joint Research Centre" height="70" style="margin-top: 20px"></a> &nbsp; &nbsp; &nbsp; <a href="https://www.curtin.edu.au"><img align="bottom-left" src="www/curtinlogoTransp.png" alt="Curtin University" height="70" style="margin-top: 20px"></a></p>
