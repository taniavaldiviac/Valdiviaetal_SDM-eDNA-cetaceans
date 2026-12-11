###############################################################################
# occupancy_functions.R
# Shared data preparation, penalized likelihood and fitting routine for the
# multi-scale occupancy model (sourced by 05_occupancy.R and
# 06_occupancy_sensitivity_detection.R). See 05_occupancy.R for the model.
###############################################################################

reps     <- read.csv(path_replicates)
stations <- read.csv(path_stations)
reps$y <- rowSums(reps[, paste0("r", 1:5)] > 0, na.rm = TRUE)   # positive replicates
# At 12 stations the surface extract was amplified at two dilutions (sample IDs
# ending in d1 and d5; identical Qubit values). These are PCR replicates of the
# same water sample, not separate water samples, so rows are pooled by
# station x depth: y = positive PCR replicates, n_reps = total PCR replicates.
reps <- aggregate(cbind(y, n_reps) ~ station + depth_m + species, data = reps, FUN = sum)
reps$depth50 <- as.integer(reps$depth_m == 50)

# ---------------------------------------------------------------------------
# Likelihood
# ---------------------------------------------------------------------------
negloglik <- function(par, X, samp, depth_effect, prior_sd) {
  nb  <- ncol(X)
  psi <- plogis(drop(X %*% par[1:nb]))
  a   <- par[nb + 1]; a1 <- if (depth_effect) par[nb + 2] else 0
  p   <- plogis(par[length(par)])
  theta <- plogis(a + a1 * samp$depth50)
  # contribution of each sample given the station is occupied
  f_occ <- theta * p^samp$y * (1 - p)^(samp$n_reps - samp$y) + (1 - theta) * (samp$y == 0)
  log_f <- tapply(log(f_occ), samp$sid, sum)
  none  <- tapply(samp$y == 0, samp$sid, all)
  lik <- psi * exp(log_f) + (1 - psi) * none
  -sum(log(pmax(lik, 1e-300))) + sum(par^2) / (2 * prior_sd^2)
}

# prior_sd: SD of the normal penalty on the logit-scale coefficients
fit_occu <- function(code, depth_effect = FALSE, prior_sd = 2.5) {
  terms <- species_models[[code]]$terms
  scl <- lapply(terms, function(v) c(mean(stations[[v]]), sd(stations[[v]])))
  names(scl) <- terms
  X <- cbind(1, sapply(terms, function(v) (stations[[v]] - scl[[v]][1]) / scl[[v]][2]))
  samp <- reps[reps$species == code, ]
  samp$sid <- factor(samp$station, levels = stations$station)
  npar <- ncol(X) + 1 + depth_effect + 1
  best <- NULL
  set.seed(seed + depth_effect)           # same starting values in every context
  for (i in 1:20) {                       # multiple starts to avoid local optima
    st <- c(rnorm(ncol(X), 0, 1), rnorm(1 + depth_effect, 0, 1), rnorm(1, 0, 1))
    o <- tryCatch(optim(st, negloglik, X = X, samp = samp, depth_effect = depth_effect,
                        prior_sd = prior_sd,
                        method = "BFGS", hessian = TRUE, control = list(maxit = 2000)),
                  error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  se <- tryCatch(sqrt(diag(solve(best$hessian))), error = function(e) rep(NA, npar))
  list(code = code, opt = best, se = se, X = X, samp = samp, scl = scl,
       depth_effect = depth_effect, aic = 2 * (best$value - sum(best$par^2) / (2 * prior_sd^2)) + 2 * npar)
}

