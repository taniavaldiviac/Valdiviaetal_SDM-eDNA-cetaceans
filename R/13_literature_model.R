###############################################################################
# 13_literature_model.R
# Sensitivity analysis specified after the main analysis (not reported in the
# manuscript): one literature-based
# model applied to all three species, with predictors fixed in advance
# (bathymetry and SST, the covariates most consistently retained in habitat
# models for cetaceans in the California Current; Becker, Carretta, et al.,
# 2020). Because no variable selection is involved, cross-validation with
# fixed predictors is appropriate. Same CV and permutation settings as
# 03_validation.R.
#
# Output: results/not_in_paper/literature_model_cv.csv
###############################################################################

source("R/00_setup.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(seed + 300)
stations <- read.csv(path_stations)
terms_lit <- c("bathy", "sst")

cv_fixed <- function(dat, resp) {
  y <- dat[[resp]]; folds <- stratified_folds(y, k_folds)
  prob <- rep(NA_real_, nrow(dat)); form <- make_formula(resp, terms_lit, regularized = TRUE)
  for (f in seq_len(k_folds)) {
    m <- fit_gam(form, dat[folds != f, ], regularized = TRUE)
    if (!is.null(m)) prob[folds == f] <- as.numeric(predict(m, newdata = dat[folds == f, ], type = "response"))
  }
  ok <- !is.na(prob)
  c(auc = auc_mw(y[ok], prob[ok]), brier = mean((prob[ok] - y[ok])^2))
}
run <- function(dat, resp, reps) do.call(rbind, lapply(seq_len(reps), function(i) cv_fixed(dat, resp)))

out <- do.call(rbind, lapply(names(species_models), function(code) {
  obs <- run(stations, code, n_repeats)
  null <- unlist(parallel::mclapply(seq_len(n_perm), function(i) {
    d <- stations; d[[code]] <- sample(d[[code]]); median(run(d, code, perm_reps)[, "auc"], na.rm = TRUE)
  }, mc.cores = n_cores, mc.set.seed = TRUE))
  a <- median(obs[, "auc"], na.rm = TRUE); n <- sum(stations[[code]])
  data.frame(species = species_models[[code]]$label, model = "bathy + sst", n = n,
             auc_median = round(a, 3), auc_lower95 = round(quantile(obs[, "auc"], 0.025, na.rm = TRUE), 3),
             auc_upper95 = round(quantile(obs[, "auc"], 0.975, na.rm = TRUE), 3),
             brier_median = round(median(obs[, "brier"]), 3), brier_prevalence = round(n / 43 * (1 - n / 43), 3),
             p_value = round((1 + sum(null >= a)) / (1 + length(null)), 3), row.names = NULL)
}))
write.csv(out, file.path(path_not_in_paper, "literature_model_cv.csv"), row.names = FALSE)
print(out, row.names = FALSE)
