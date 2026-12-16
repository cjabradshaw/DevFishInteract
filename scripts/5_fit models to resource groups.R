## Predicting Devonian fish interactions from modern networks
## John Llewelyn
## Corey Bradshaw

# cannot handle all 3 fixed and random effect at once, so rather than using 
# mixed-effects logistic regression (glmm), use community proportions

# read diet data
combined_list_mobD <- readRDS("out/comb_obs.rds")
combined_list_mprD <- readRDS("out/comb_predict.rds")

# prep function
prep <- function(x) { x |>
    dplyr::group_by(community, time, habitat, climate) |>
    dplyr::summarise(
      k = sum(interact == 1),
      n = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      time    = factor(time),    # ensure factors
      habitat = factor(habitat), # can set levels = c("estuary","freshwater","reef")
      climate = factor(climate)
    )}

# LM parts can be hashed-out because Freedman-Lane method more appropriate
# ## apply LM at community level ##
 full_commLM <- function(x) {
   x$prop <- x$k / x$n
   lm(prop ~ time + habitat + climate, data = x)
 }

# detritus mod observed
## it full model
 detritus_obs <- prep(combined_list_mobD[[1]])
 detritus_obs$prop <- detritus_obs$k / detritus_obs$n
 lm_det_obs <- lm(prop ~ time + habitat + climate, data = detritus_obs)
 
 ## model comparison
 mcl_det_obs <- drop1(lm_det_obs, test = "F")

# remove <none> row
 mcl_det_obs_n <- mcl_det_obs[rownames(mcl_det_obs) != "<none>", ]

# extract predictors
 sig_rows <- which(mcl_det_obs_n$`Pr(>F)` < 0.05)
 preds <- rownames(mcl_det_obs_n)[sig_rows]

 ## if no evidence of predictors, just keep intercept
 if (length(preds) == 0) {
   fml <- prop ~ 1
 } else {
   fml <- reformulate(preds, response = "prop")
 }
## fit optimal model
optl_det_obs <- lm(fml, data = detritus_obs)

# detritus mod predicted
## fit full model
detritus_prd <- prep(combined_list_mprD[[1]])
detritus_prd$prop <- detritus_prd$k / detritus_prd$n
lm_det_prd <- lm(prop ~ time + habitat + climate, data = detritus_prd)

## model comparison
mcl_det_prd <- drop1(lm_det_prd, test = "F")

# remove <none> row
mcl_det_prd_n <- mcl_det_prd[rownames(mcl_det_prd) != "<none>", ]

# extract predictors
sig_rows <- which(mcl_det_prd_n$`Pr(>F)` < 0.05)
preds <- rownames(mcl_det_prd_n)[sig_rows]

## if no evidence for predictors, keep intercept
if (length(preds) == 0) {
  fml <- prop ~ 1
} else {
  fml <- reformulate(preds, response = "prop")
}

## fit optimal model
optl_det_prd <- lm(fml, data = detritus_prd)

# build function and apply to build tables
# use function below to build tables and check they match above
LM_prop <- function(x){
  comm_summ <- x |>
    dplyr::group_by(community, time, habitat, climate) |>
    dplyr::summarise(
      k = sum(interact == 1),
      n = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      time    = factor(time),
      habitat = factor(habitat),
      climate = factor(climate)
    )

  # check variation in proportions
  comm_summ$prop <- comm_summ$k / comm_summ$n
  props <- comm_summ$prop

  if (length(unique(props)) == 1) {
    return(list(
      mod_comp = NA,
      opt_mod  = NA,
      note     = "no variation in k/n across communities – LM not fitted"
    ))
  }

  # full LM
  full <- lm(prop ~ time + habitat + climate, data = comm_summ)

  # model comparison
  mod_comp <- drop1(full, test = "F")
  mod_comp_n <- mod_comp[rownames(mod_comp) != "<none>", , drop = FALSE]

  # predictors
  sig_rows <- which(mod_comp_n$`Pr(>F)` < 0.05 & !is.na(mod_comp_n$`Pr(>F)`))
  preds <- rownames(mod_comp_n)[sig_rows]

  # build formula
  if (length(preds) == 0) {
    fml <- prop ~ 1
  } else {
    fml <- reformulate(preds, response = "prop")
  }

  # optimal model
  opt_lm <- lm(fml, data = comm_summ)

  list(
    mod_comp = mod_comp_n,
    opt_mod  = opt_lm,
    note     = "LM fitted"
  )
}

LMs_obs <- lapply(combined_list_mobD, LM_prop)
LMs_preds <- lapply(combined_list_mprD, LM_prop) # problems with invertebrates because almost all fish predicted to eat them
names(LMs_obs) <- names(combined_list_mobD)
names(LMs_preds) <- names(combined_list_mprD)

# function to combine outputs into tables
table_results <- function(res, resource_name) {
  mc <- res$mod_comp
  om <- res$opt_mod

  # if no model (e.g., no variation), skip
  if (all(is.na(mc))) return(NULL)

  # (optional) drop <none> row – harmless if LM_prop already did this
  mc <- mc[rownames(mc) != "<none>", , drop = FALSE]

  # predictors present
  preds <- rownames(mc)

  # basic stats for LM with drop1(..., test = "F")
  df   <- mc$Df
  stat <- mc$`F value`         # was LRT in GLM version?
  pval <- mc$`Pr(>F)`          # was Pr(>Chi) in GLM version?

  # coefficients & data from opt_mod
  coefs <- coef(om)
  mf    <- model.frame(om)

  ## helper: time direction
  time_dir <- NA_character_
  if ("time" %in% preds && "time" %in% names(mf)) {
    levs <- levels(mf$time)
    contr_name <- grep("^time", names(coefs), value = TRUE)
    if (length(contr_name) == 1 && length(levs) == 2) {
      val <- coefs[contr_name]
      time_dir <- if (val > 0) {
        paste0(levs[2], " > ", levs[1])
      } else {
        paste0(levs[1], " > ", levs[2])
      }
    }
  }

  ## helper: climate direction
  clim_dir <- NA_character_
  if ("climate" %in% preds && "climate" %in% names(mf)) {
    levs <- levels(mf$climate)
    contr_name <- grep("^climate", names(coefs), value = TRUE)
    if (length(contr_name) == 1 && length(levs) == 2) {
      val <- coefs[contr_name]
      clim_dir <- if (val > 0) {
        paste0(levs[2], " > ", levs[1])
      } else {
        paste0(levs[1], " > ", levs[2])
      }
    }
  }

  ## helper: habitat ranking (using fitted values on linear scale)
  hab_dir <- NA_character_
  if ("habitat" %in% preds && "habitat" %in% names(mf)) {
    levs <- levels(mf$habitat)
    # build newdata holding other factors at baseline
    newdat <- data.frame(
      habitat = factor(levs, levels = levs)
    )
    if ("time" %in% names(mf)) {
      newdat$time <- factor(levels(mf$time)[1], levels = levels(mf$time))
    }
    if ("climate" %in% names(mf)) {
      newdat$climate <- factor(levels(mf$climate)[1], levels = levels(mf$climate))
    }

    # keep only columns that exist in model
    newdat <- newdat[, intersect(names(newdat), names(mf)), drop = FALSE]

    eta <- predict(om, newdata = newdat, type = "response")
    ord <- order(eta, decreasing = TRUE)
    hab_dir <- paste(levs[ord], collapse = " > ")
  }

  # match directions to predictors
  direction <- rep(NA_character_, length(preds))
  names(direction) <- preds
  if ("time" %in% preds)    direction["time"]    <- time_dir
  if ("climate" %in% preds) direction["climate"] <- clim_dir
  if ("habitat" %in% preds) direction["habitat"] <- hab_dir

  # build result data.frame
  data.frame(
    resource_group      = resource_name,
    predictor           = preds,
    df                  = df,
    F_value             = stat,
    p_value             = pval,
    direction_of_effect = direction,
    stringsAsFactors    = FALSE
  )
}

## build tables
## modern observed:
obs_tab <- Map(table_results, res = LMs_obs, resource_name = names(LMs_obs))

## drop NULLs (e.g., no-variation cases)
obs_tab <- Filter(Negate(is.null), obs_tab)

## bind rows
obs_tab <- do.call(rbind, obs_tab)

# write.csv(obs_tab, "tables/LM results/effects with mod observed_LM.csv")
# all predicted
predict_tab <- Map(table_results, res = LMs_preds,
                   resource_name = names(LMs_preds))

# drop NULLs (e.g., no-variation cases)
predict_tab <- Filter(Negate(is.null), predict_tab)

# bind rows
predict_tab <- do.call(rbind, predict_tab)

# with Freedman-Lane permutation approach ##
source("scripts/Freedman-Lane function.R")

# modern observed first
# detritus_obs
set.seed(11)
detritus_obs_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data =  detritus_obs,
  n_perm = 10000
)
paste("F = ", detritus_obs_time$F_obs,"; p = ", detritus_obs_time$p_perm, sep = "") 

# coefficients for partial effects
mod_detritus_obs <- lm(prop ~ time + habitat + climate, data = detritus_obs)
summary(mod_detritus_obs)

set.seed(21)
detritus_obs_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = detritus_obs,
  n_perm = 10000
)
paste("F = ", detritus_obs_habitat$F_obs,"; p = ", detritus_obs_habitat$p_perm, sep = "") 

set.seed(12)
detritus_obs_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = detritus_obs,
  n_perm = 10000
)
paste("F = ", detritus_obs_climate$F_obs,"; p = ", detritus_obs_climate$p_perm, sep = "") 

# invertebrates_obs
# prep data
invertebrates_obs <- prep(combined_list_mobD[[2]])
invertebrates_obs$prop <- invertebrates_obs$k / invertebrates_obs$n

# permutation tests
set.seed(11)
invertebrates_obs_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = invertebrates_obs,
  n_perm = 10000
)
paste("F = ", invertebrates_obs_time$F_obs,"; p = ", invertebrates_obs_time$p_perm, sep = "") 

set.seed(21)
invertebrates_obs_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = invertebrates_obs,
  n_perm = 10000
)
paste("F = ", invertebrates_obs_habitat$F_obs,"; p = ", invertebrates_obs_habitat$p_perm, sep = "") 

set.seed(12)
invertebrates_obs_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = invertebrates_obs,
  n_perm = 10000
)
paste("F = ", invertebrates_obs_climate$F_obs,"; p = ", invertebrates_obs_climate$p_perm, sep = "") 

# coefficients for direction of partial effects
mod_invertebrates_obs <- lm(prop ~ time + habitat + climate, data = invertebrates_obs)
summary(mod_invertebrates_obs)

# plankton_obs
# prep data
plankton_obs <- prep(combined_list_mobD[[3]])
plankton_obs$prop <- plankton_obs$k / plankton_obs$n

# permutation tests
set.seed(11)
plankton_obs_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = plankton_obs,
  n_perm = 10000
)
paste("F = ", plankton_obs_time$F_obs,"; p = ", plankton_obs_time$p_perm, sep = "") 

set.seed(21)
plankton_obs_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = plankton_obs,
  n_perm = 10000
)
paste("F = ", plankton_obs_habitat$F_obs,"; p = ", plankton_obs_habitat$p_perm, sep = "") 

set.seed(12)
plankton_obs_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = plankton_obs,
  n_perm = 10000
)
paste("F = ", plankton_obs_climate$F_obs,"; p = ", plankton_obs_climate$p_perm, sep = "") 

# plants_obs
# prep data
plant_obs <- prep(combined_list_mobD[[4]])
plant_obs$prop <- plant_obs$k / plant_obs$n

# permutation tests
set.seed(11)
plant_obs_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = plant_obs,
  n_perm = 10000
)
paste("F = ", plant_obs_time$F_obs,"; p = ", plant_obs_time$p_perm, sep = "") 

# coefficients for direction of partial effects
mod_plants_obs <- lm(prop ~ time + habitat + climate, data = plant_obs)
summary(mod_plants_obs)

set.seed(21)
plant_obs_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = plant_obs,
  n_perm = 10000
)
paste("F = ", plant_obs_habitat$F_obs,"; p = ", plant_obs_habitat$p_perm, sep = "") 

set.seed(12)
plant_obs_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = plant_obs,
  n_perm = 10000
)
paste("F = ", plant_obs_climate$F_obs,"; p = ", plant_obs_climate$p_perm, sep = "") 

# vertebrates_obs
# prep data
vertebrates_obs <- prep(combined_list_mobD[[5]])
vertebrates_obs$prop <- vertebrates_obs$k / vertebrates_obs$n

# permutation tests
set.seed(11)
vertebrates_obs_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = vertebrates_obs,
  n_perm = 10000
)
paste("F = ", vertebrates_obs_time$F_obs,"; p = ", vertebrates_obs_time$p_perm, sep = "") 

# coefficients for direction of partial effects
mod_vertebrates_obs <- lm(prop ~ time + habitat + climate, data = vertebrates_obs)
summary(mod_vertebrates_obs)

set.seed(21)
vertebrates_obs_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = vertebrates_obs,
  n_perm = 10000
)
paste("F = ", vertebrates_obs_habitat$F_obs,"; p = ", vertebrates_obs_habitat$p_perm, sep = "") 

set.seed(12)
vertebrates_obs_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = vertebrates_obs,
  n_perm = 10000
)
paste("F = ", vertebrates_obs_climate$F_obs,"; p = ", vertebrates_obs_climate$p_perm, sep = "") 

# modern predicted
# detritus_prd # combined_list_mprD[[1]]
detritus_prd <- prep(combined_list_mprD[[1]])
detritus_prd$prop <- detritus_prd$k / detritus_prd$n

set.seed(11)
detritus_prd_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data =  detritus_prd,
  n_perm = 10000
)
paste("F = ", detritus_prd_time$F_obs,"; p = ", detritus_prd_time$p_perm, sep = "") 

set.seed(21)
detritus_prd_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = detritus_prd,
  n_perm = 10000
)
paste("F = ", detritus_prd_habitat$F_obs,"; p = ", detritus_prd_habitat$p_perm, sep = "") 

set.seed(12)
detritus_prd_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = detritus_prd,
  n_perm = 10000
)
paste("F = ", detritus_prd_climate$F_obs,"; p = ", detritus_prd_climate$p_perm, sep = "") 

# coefficients for direction of partial effects
mod_det_prd <- lm(prop ~ time + habitat + climate, data = detritus_prd)
summary(mod_det_prd)

# invertebrates_prd
# prep data
invertebrates_prd <- prep(combined_list_mprD[[2]])
invertebrates_prd$prop <- invertebrates_prd$k / invertebrates_prd$n

# permutation tests
set.seed(11)
invertebrates_prd_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = invertebrates_prd,
  n_perm = 10000
)
paste("F = ", invertebrates_prd_time$F_obs,"; p = ", invertebrates_prd_time$p_perm, sep = "") 

set.seed(21)
invertebrates_prd_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = invertebrates_prd,
  n_perm = 10000
)
paste("F = ", invertebrates_prd_habitat$F_obs,"; p = ", invertebrates_prd_habitat$p_perm, sep = "") 

set.seed(12)
invertebrates_prd_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = invertebrates_prd,
  n_perm = 10000
)
paste("F = ", invertebrates_prd_climate$F_obs,"; p = ", invertebrates_prd_climate$p_perm, sep = "") 
# only 2 tropical communities with species predicted not to eat invertebrates

# coefficients for direction of partial effects
mod_inv_prd <- lm(prop ~ time + habitat + climate, data = invertebrates_prd)
summary(mod_inv_prd)

# plankton_prd
# prep data
plankton_prd <- prep(combined_list_mprD[[3]])
plankton_prd$prop <- plankton_prd$k / plankton_prd$n

# permutation tests
set.seed(11)
plankton_prd_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = plankton_prd,
  n_perm = 10000
)
paste("F = ", plankton_prd_time$F_obs,"; p = ", plankton_prd_time$p_perm, sep = "") 

# coefficients for direction of partial effects
mod_plank_prd <- lm(prop ~ time + habitat + climate, data = plankton_prd)
summary(mod_plank_prd)

set.seed(21)
plankton_prd_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = plankton_prd,
  n_perm = 10000
)
paste("F = ", plankton_prd_habitat$F_obs,"; p = ", plankton_prd_habitat$p_perm, sep = "") 

set.seed(12)
plankton_prd_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = plankton_prd,
  n_perm = 10000
)
paste("F = ", plankton_prd_climate$F_obs,"; p = ", plankton_prd_climate$p_perm, sep = "") 

# plants_prd
# prep data
plant_prd <- prep(combined_list_mprD[[4]])
plant_prd$prop <- plant_prd$k / plant_prd$n

# permutation tests
set.seed(11)
plant_prd_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = plant_prd,
  n_perm = 10000
)
paste("F = ", plant_prd_time$F_obs,"; p = ", plant_prd_time$p_perm, sep = "") 

# coefficients for direction of partial effects
mod_plant_prd <- lm(prop ~ time + habitat + climate, data = plant_prd)
summary(mod_plant_prd)

set.seed(21)
plant_prd_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = plant_prd,
  n_perm = 10000
)
paste("F = ", plant_prd_habitat$F_obs,"; p = ", plant_prd_habitat$p_perm, sep = "") 

set.seed(12)
plant_prd_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = plant_prd,
  n_perm = 10000
)
paste("F = ", plant_prd_climate$F_obs,"; p = ", plant_prd_climate$p_perm, sep = "") 

# vertebrates_prd
# prep data
vertebrates_prd <- prep(combined_list_mprD[[5]])
vertebrates_prd$prop <- vertebrates_prd$k / vertebrates_prd$n

# permutation tests
set.seed(11)
vertebrates_prd_time <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ habitat + climate,
  data = vertebrates_prd,
  n_perm = 10000
)
paste("F = ", vertebrates_prd_time$F_obs,"; p = ", vertebrates_prd_time$p_perm, sep = "") 

# coefficients for direction of partial effects
mod_vertebrates_prd <- lm(prop ~ time + habitat + climate, data = vertebrates_prd)
summary(mod_vertebrates_prd)

set.seed(21)
vertebrates_prd_habitat <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + climate,
  data = vertebrates_prd,
  n_perm = 10000
)
paste("F = ", vertebrates_prd_habitat$F_obs,"; p = ", vertebrates_prd_habitat$p_perm, sep = "") 

set.seed(12)
vertebrates_prd_climate <- perm_lm_fl(
  full_formula    = prop ~ time + habitat + climate,
  reduced_formula = prop ~ time + habitat,
  data = vertebrates_prd,
  n_perm = 10000
)
paste("F = ", vertebrates_prd_climate$F_obs,"; p = ", vertebrates_prd_climate$p_perm, sep = "") 

