###############################################################################
# 11_nested_cv.R
# Nested cross-validation: variable selection repeated inside every training
# set, so that the cross-validated performance and the permutation test are
# not inflated by having selected the predictors on all 43 stations.
#
# In each fold the 30 candidate GAMs of Table S3 (two or three of the six
# predictors; bathymetry and distance to shore never together) are fitted to
# the training stations with the original specification, the candidate with
# the lowest AIC is refitted with the regularized specification, the
# max-TSS threshold is chosen on the training stations and the model is
# applied to the held-out fold (as in 03_validation.R).
#
# Usage:  Rscript R/11_nested_cv.R obs          observed data, all species
#         Rscript R/11_nested_cv.R perm <code>  permutation null for one species
#         Rscript R/11_nested_cv.R summary      combine and write the tables
#
# Output: results/nested_cv_metrics.csv
#         results/nested_cv_selection_frequency.csv
#         results/nested_permutation_test.csv
#         results/figS_permutation_null_auc.png (Figure S2)
#         results/nested/ (intermediate .rds files)
# Runtime (one core): ~25 min per species (obs) and ~50 min per species (perm,
# 99 permutations x 2 CV repeats). Each permutation null is the median AUC of
# its CV repeats; fewer repeats widen the null slightly (conservative p).
###############################################################################

source("R/00_setup.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
stations <- read.csv(path_stations)
dir.create(file.path(path_results, "nested"), showWarnings = FALSE)

n_rep_nested  <- 100   # cross-validation repeats, observed data
n_perm_nested <- 99    # permutations (minimum attainable p = 0.01)
perm_reps_nested <- as.integer(Sys.getenv("PERM_REPS", 2))  # CV repeats per permutation
if (quick_run) { n_rep_nested <- 5; n_perm_nested <- 9; perm_reps_nested <- 1 }

v <- c("lat", "lon", "bathy", "slope", "dist_shore", "sst")
cand <- Filter(function(x) !all(c("bathy", "dist_shore") %in% x),
               c(combn(v, 2, simplify = FALSE), combn(v, 3, simplify = FALSE)))
cand_lab <- sapply(cand, paste, collapse = " + ")

select_terms <- function(dat, resp) {
  aic <- sapply(cand, function(x) {
    m <- fit_gam(make_formula(resp, x, FALSE), dat, FALSE)
    if (is.null(m)) Inf else AIC(m)
  })
  which.min(aic)
}

nested_one_repeat <- function(dat, resp) {
  y <- dat[[resp]]
  folds <- stratified_folds(y, k_folds)
  prob <- rep(NA_real_, nrow(dat)); cls <- rep(NA_integer_, nrow(dat))
  sel <- integer(k_folds)
  for (f in seq_len(k_folds)) {
    tr <- dat[folds != f, ]; te <- dat[folds == f, ]
    sel[f] <- select_terms(tr, resp)
    m <- fit_gam(make_formula(resp, cand[[sel[f]]], TRUE), tr, TRUE)
    if (is.null(m)) next
    thr <- max_tss_threshold(tr[[resp]], as.numeric(fitted(m)))
    p <- as.numeric(predict(m, newdata = te, type = "response"))
    prob[folds == f] <- p; cls[folds == f] <- as.integer(p >= thr)
  }
  ok <- !is.na(prob)
  list(metrics = c(auc = auc_mw(y[ok], prob[ok]), brier = mean((prob[ok] - y[ok])^2),
                   class_metrics(y[ok], cls[ok]), failed_stations = sum(!ok)),
       selected = sel)
}

run_nested <- function(dat, resp, reps, cores = 1)
  parallel::mclapply(seq_len(reps), function(i) nested_one_repeat(dat, resp),
                     mc.cores = cores, mc.set.seed = TRUE)

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "obs"

if (mode == "obs") {
  for (code in if (length(args) > 1) args[-1] else names(species_models)) {
    cat(sprintf("observed nested CV: %s\n", code))
    res <- run_nested(stations, code, n_rep_nested, n_cores)
    saveRDS(res, file.path(path_results, "nested", sprintf("obs_%s.rds", code)))
  }
}

if (mode == "perm") {
  code <- args[2]
  set.seed(seed + match(code, names(species_models)))
  null_auc <- unlist(parallel::mclapply(seq_len(n_perm_nested), function(i) {
    d <- stations; d[[code]] <- sample(d[[code]])
    r <- run_nested(d, code, perm_reps_nested, 1)
    median(sapply(r, function(x) x$metrics["auc"]), na.rm = TRUE)
  }, mc.cores = n_cores, mc.set.seed = TRUE))
  saveRDS(null_auc, file.path(path_results, "nested", sprintf("perm_%s.rds", code)))
}

if (mode == "summary") {
  prev <- read.csv(file.path(path_results, "fixed_predictor_cv_metrics.csv"))
  met <- list(); selq <- list(); perm <- list()
  for (code in names(species_models)) {
    lab <- species_models[[code]]$label
    res <- readRDS(file.path(path_results, "nested", sprintf("obs_%s.rds", code)))
    M <- do.call(rbind, lapply(res, `[[`, "metrics"))
    met[[code]] <- data.frame(
      species = lab, metric = colnames(M),
      median  = round(apply(M, 2, median, na.rm = TRUE), 3),
      lower95 = round(apply(M, 2, quantile, 0.025, na.rm = TRUE), 3),
      upper95 = round(apply(M, 2, quantile, 0.975, na.rm = TRUE), 3),
      row.names = NULL)
    met[[code]]$median_fixed_terms <- prev$median[prev$species == lab][match(met[[code]]$metric,
                                                   prev$metric[prev$species == lab])]
    s <- table(factor(cand_lab[unlist(lapply(res, `[[`, "selected"))], levels = cand_lab))
    s <- sort(s[s > 0], decreasing = TRUE)
    selq[[code]] <- data.frame(species = lab, model = names(s), folds = as.integer(s),
                               percent = round(100 * as.integer(s) / sum(s), 1),
                               full_data_best = names(s) == paste(sort(species_models[[code]]$terms), collapse = " + ") |
                                 names(s) == paste(species_models[[code]]$terms, collapse = " + ") |
                                 names(s) == paste(rev(species_models[[code]]$terms), collapse = " + "),
                               row.names = NULL)
    pf <- file.path(path_results, "nested", sprintf("perm_%s.rds", code))
    if (file.exists(pf)) {
      nn <- readRDS(pf); nn <- nn[!is.na(nn)]
      obs_auc <- median(M[, "auc"], na.rm = TRUE)
      p <- (1 + sum(nn >= obs_auc)) / (1 + length(nn))
      perm[[code]] <- data.frame(species = lab, observed_auc = round(obs_auc, 3),
                                 null_median = round(median(nn), 3),
                                 null_upper95 = round(quantile(nn, 0.95), 3),
                                 p_value = round(p, 3),
                                 p_is_minimum = p <= 1 / (1 + length(nn)) + 1e-12,
                                 n_permutations = length(nn), row.names = NULL)
    }
  }
  write.csv(do.call(rbind, met), file.path(path_results, "nested_cv_metrics.csv"), row.names = FALSE)
  write.csv(do.call(rbind, selq), file.path(path_results, "nested_cv_selection_frequency.csv"), row.names = FALSE)
  if (length(perm)) write.csv(do.call(rbind, perm), file.path(path_results, "nested_permutation_test.csv"), row.names = FALSE)

  # Figure S2: nested permutation null distributions versus observed AUC
  if (length(perm) == length(species_models)) {
    ragg::agg_png(file.path(path_results, "figS_permutation_null_auc.png"),
                  width = 2400, height = 850, res = 230)
    par(family = font_family)
    op <- par(mfrow = c(1, length(species_models)), mar = c(4.5, 4.2, 3, 1))
    for (code in names(species_models)) {
      pt <- perm[[code]]
      nn <- readRDS(file.path(path_results, "nested", sprintf("perm_%s.rds", code)))
      hist(nn, breaks = seq(0, 1, 0.025), col = "grey85", border = "white",
           xlim = c(0.2, 1), main = species_models[[code]]$label, cex.main = 1,
           xlab = "Cross-validated AUC (nested)", ylab = "Permutations")
      abline(v = pt$observed_auc, lwd = 3, col = "#B2182B")
      abline(v = 0.5, lty = 3, col = "grey40")
      mtext(sprintf("observed = %.2f;  p = %.2f%s", pt$observed_auc, pt$p_value,
                    if (pt$p_is_minimum) " (minimum attainable)" else ""),
            side = 3, line = 0.2, cex = 0.75)
    }
    par(op); dev.off()
  }
  print(do.call(rbind, met)[, c("species", "metric", "median", "lower95", "upper95", "median_fixed_terms")], row.names = FALSE)
  print(do.call(rbind, lapply(selq, head, 4)), row.names = FALSE)
  if (length(perm)) print(do.call(rbind, perm), row.names = FALSE)
}
