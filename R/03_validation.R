###############################################################################
# 03_validation.R
# Cross-validation of the best GAM of each species with its predictors fixed
# (Table S8). The main evaluation, with variable selection repeated
# inside each training set, is in 11_nested_cv.R (Table 2).
#
# 1. Repeated stratified k-fold cross-validation (100 x 5-fold). Out-of-fold
#    predictions are pooled within each repeat, so AUC is computed once over
#    all stations (stable even when a fold holds one or two presences).
#    Thresholds for threshold-dependent metrics are chosen INSIDE each
#    training fold (max TSS), so test data never inform the threshold.
# 2. Permutation test: presence labels are shuffled among stations and the
#    full cross-validation is repeated, giving a null distribution of AUC
#    and an empirical p-value (minimum attainable = 1 / (n_perm + 1)).
#
# Output: results/fixed_predictor_cv_metrics.csv
#         results/fixed_predictor_permutation_test.csv
# Runtime: ~10-15 min on 2 cores with the default settings.
###############################################################################

source("R/00_setup.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
stations <- read.csv(path_stations)

cv_one_repeat <- function(dat, resp, terms) {
  y <- dat[[resp]]
  folds <- stratified_folds(y, k_folds)
  prob <- rep(NA_real_, nrow(dat)); cls <- rep(NA_integer_, nrow(dat))
  form <- make_formula(resp, terms, regularized = TRUE)
  for (f in seq_len(k_folds)) {
    tr <- dat[folds != f, ]; te <- dat[folds == f, ]
    m <- fit_gam(form, tr, regularized = TRUE)
    if (is.null(m)) next
    thr <- max_tss_threshold(tr[[resp]], as.numeric(fitted(m)))
    p <- as.numeric(predict(m, newdata = te, type = "response"))
    prob[folds == f] <- p; cls[folds == f] <- as.integer(p >= thr)
  }
  ok <- !is.na(prob)
  c(auc = auc_mw(y[ok], prob[ok]), brier = mean((prob[ok] - y[ok])^2),
    class_metrics(y[ok], cls[ok]), failed_stations = sum(!ok))
}

run_cv <- function(dat, resp, terms, reps, cores = 1) {
  do.call(rbind, parallel::mclapply(seq_len(reps), function(i)
    cv_one_repeat(dat, resp, terms), mc.cores = cores, mc.set.seed = TRUE))
}

cv_tab <- list(); perm_tab <- list(); null_auc <- list()
for (code in names(species_models)) {
  spec <- species_models[[code]]
  cat(sprintf("\n=== %s (%d detections) ===\n", spec$label, sum(stations[[code]])))

  obs <- run_cv(stations, code, spec$terms, n_repeats, n_cores)
  cv_tab[[code]] <- data.frame(
    species = spec$label, metric = colnames(obs),
    median  = apply(obs, 2, median, na.rm = TRUE),
    lower95 = apply(obs, 2, quantile, 0.025, na.rm = TRUE),
    upper95 = apply(obs, 2, quantile, 0.975, na.rm = TRUE), row.names = NULL)
  obs_auc <- median(obs[, "auc"], na.rm = TRUE)

  null_auc[[code]] <- unlist(parallel::mclapply(seq_len(n_perm), function(i) {
    d <- stations; d[[code]] <- sample(d[[code]])
    median(run_cv(d, code, spec$terms, perm_reps, 1)[, "auc"], na.rm = TRUE)
  }, mc.cores = n_cores, mc.set.seed = TRUE))
  nn <- null_auc[[code]][!is.na(null_auc[[code]])]
  p  <- (1 + sum(nn >= obs_auc)) / (1 + length(nn))

  perm_tab[[code]] <- data.frame(
    species = spec$label, observed_auc = round(obs_auc, 3),
    null_median = round(median(nn), 3), null_upper95 = round(quantile(nn, 0.95), 3),
    p_value = round(p, 3), p_is_minimum = p <= 1 / (1 + length(nn)) + 1e-12,
    n_permutations = length(nn), row.names = NULL)
  cat(sprintf("AUC %.3f | null median %.3f | p = %.3f\n", obs_auc, median(nn), p))
}

cv_out <- do.call(rbind, cv_tab)
cv_out[, c("median", "lower95", "upper95")] <- round(cv_out[, c("median", "lower95", "upper95")], 3)
write.csv(cv_out, file.path(path_results, "fixed_predictor_cv_metrics.csv"), row.names = FALSE)
write.csv(do.call(rbind, perm_tab), file.path(path_results, "fixed_predictor_permutation_test.csv"), row.names = FALSE)
