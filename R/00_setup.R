###############################################################################
# 00_setup.R
# Shared settings and helper functions for the cetacean eDNA SDM workflow.
# Sourced by every other script; run the workflow with run_all.R.
###############################################################################

suppressPackageStartupMessages({
  library(mgcv)
})

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
path_stations   <- "data/derived/station_data.csv"          # written by 01
path_replicates <- "data/derived/pcr_replicates_focal.csv"  # written by 01
path_predictors <- "data/predictors"
path_results    <- "results"
dir.create(path_results, showWarnings = FALSE, recursive = TRUE)
# Outputs of analyses that are not reported in the manuscript
path_not_in_paper <- file.path(path_results, "not_in_paper")
dir.create(path_not_in_paper, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Analysis settings
# ---------------------------------------------------------------------------
seed       <- 2026
# Every script starts from R's default generator, so results do not depend on
# which scripts ran before in the same session (03 and 07 switch to
# L'Ecuyer-CMRG for parallel cross-validation).
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
k_folds    <- 5     # folds per cross-validation repeat
n_repeats  <- 100   # cross-validation repeats on the observed data
n_perm     <- 199   # permutations for the null distribution
perm_reps  <- 10    # cross-validation repeats per permutation
k_basis    <- 4     # basis dimension of the regularized smooths
n_cores    <- if (.Platform$OS.type == "windows") 1 else
                max(1, parallel::detectCores() - 1)
if (nzchar(Sys.getenv("NCORES"))) n_cores <- as.integer(Sys.getenv("NCORES"))
# Quick mode (QUICK=1, set by `Rscript run_all.R --quick`): few repeats and
# permutations, to test that the workflow runs. Results are not the reported ones.
quick_run <- identical(Sys.getenv("QUICK"), "1")
if (quick_run) { n_repeats <- 10; n_perm <- 19; perm_reps <- 3 }

# Focal species and best models selected in the manuscript (Table S3c).
# `code` is the presence/absence column created in 01_build_station_table.R
species_models <- list(
  pwsd = list(label = "Pacific white-sided dolphin",
              latin = "Lagenorhynchus obliquidens",
              terms = c("dist_shore", "lon")),
  mn   = list(label = "Humpback whale",
              latin = "Megaptera novaeangliae",
              terms = c("bathy", "sst")),
  gg   = list(label = "Risso's dolphin",
              latin = "Grampus griseus",
              terms = c("lon", "slope"))
)

# Typeface for all figures: Arial (Helvetica-compatible; on Linux, fontconfig
# substitutes the metric-identical Liberation Sans). Matches Figure 1.
font_family <- "Arial"

# ---------------------------------------------------------------------------
# Model formulas
#   original    = specification used in the manuscript: shrinkage thin-plate
#                 smooths (bs = "ts") with default basis dimension
#   regularized = reduced basis dimension + double penalty (select = TRUE),
#                 used for cross-validation and the permutation test
# ---------------------------------------------------------------------------
make_formula <- function(resp, terms, regularized = TRUE, k = k_basis) {
  sm <- if (regularized) sprintf("s(%s, k = %d, bs = 'tp')", terms, k)
        else             sprintf("s(%s, bs = 'ts')", terms)
  as.formula(paste(resp, "~", paste(sm, collapse = " + ")))
}

fit_gam <- function(form, data, regularized = TRUE) {
  tryCatch(
    suppressWarnings(gam(form, data = data, family = binomial(link = "logit"),
                         method = "REML", select = regularized)),
    error = function(e) NULL)
}

# ---------------------------------------------------------------------------
# Performance metrics (base R, no extra packages)
# ---------------------------------------------------------------------------
# AUC via the Mann-Whitney statistic (handles ties)
auc_mw <- function(obs, pred) {
  pos <- pred[obs == 1]; neg <- pred[obs == 0]
  if (!length(pos) || !length(neg)) return(NA_real_)
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) /
    (length(pos) * length(neg))
}

# Threshold maximizing the true skill statistic (sensitivity + specificity - 1)
max_tss_threshold <- function(obs, pred) {
  cand <- sort(unique(c(0, pred, 1)))
  tss <- vapply(cand, function(t) {
    p <- as.integer(pred >= t)
    sum(p == 1 & obs == 1) / max(1, sum(obs == 1)) +
      sum(p == 0 & obs == 0) / max(1, sum(obs == 0)) - 1
  }, numeric(1))
  cand[which.max(tss)]
}

class_metrics <- function(obs, cls) {
  tp <- sum(cls == 1 & obs == 1); tn <- sum(cls == 0 & obs == 0)
  fp <- sum(cls == 1 & obs == 0); fn <- sum(cls == 0 & obs == 1)
  n  <- tp + tn + fp + fn
  sens <- if (tp + fn > 0) tp / (tp + fn) else NA
  spec <- if (tn + fp > 0) tn / (tn + fp) else NA
  acc  <- (tp + tn) / n
  pe   <- ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / n^2
  c(accuracy = acc, sensitivity = sens, specificity = spec,
    tss = sens + spec - 1, kappa = if (pe < 1) (acc - pe) / (1 - pe) else NA)
}

# Stratified fold assignment: presences and absences dealt out separately
stratified_folds <- function(y, k) {
  folds <- integer(length(y))
  for (cl in unique(y)) {
    idx <- which(y == cl); idx <- idx[sample.int(length(idx))]
    folds[idx] <- rep_len(seq_len(k), length(idx))
  }
  folds
}
