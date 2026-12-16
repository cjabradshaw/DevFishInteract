# Freedman–Lane permutation model comparison
perm_lm_fl <- function(full_formula, reduced_formula, data, n_perm = 10000) {
  # Fit full and reduced models on original data
  full_mod    <- lm(full_formula, data = data)
  reduced_mod <- lm(reduced_formula, data = data)
  # Observed F-statistic for the added term(s)
  obs_F <- anova(reduced_mod, full_mod)$F[2]
  # Residuals and fitted values from reduced model
  res_red <- residuals(reduced_mod)
  fit_red <- fitted(reduced_mod)
  # Storage for permutation F-statistics
  perm_F <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    # Freedman–Lane step: permute residuals from reduced model
    y_perm <- fit_red + sample(res_red)
    # Add permuted response into a copy of the data
    dat_perm <- data
    dat_perm$y_perm <- y_perm
    # Fit permuted reduced and full models with same structure
    perm_reduced <- lm(update(reduced_formula, y_perm ~ .), data = dat_perm)
    perm_full    <- lm(update(full_formula,    y_perm ~ .), data = dat_perm)
    # Extract F-statistic
    perm_F[i] <- anova(perm_reduced, perm_full)$F[2]
  }
  # Permutation p-value (F is ≥ 0, so one-sided on the upper tail)
  p_perm <- mean(perm_F >= obs_F, na.rm = TRUE)
  list(F_obs = obs_F, p_perm = p_perm, F_perm = perm_F)
}