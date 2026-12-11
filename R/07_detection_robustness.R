###############################################################################
# 07_detection_robustness.R
# Tables requested in review (Supporting Information):
#   Table S5  structure of positive detections by depth and PCR replicate
#   Table S6  sensitivity of detections and model performance to the
#             presence-scoring criterion (>= 1, >= 2, >= 10 reads per PCR
#             replicate; >= 2 positive PCR replicates in a water sample)
#   Table S3a all candidate GAMs (2-3 predictors) ordered by AIC
#   Table S3b multimodel variable importance (sum of Akaike weights of models
#             in which the term is active, edf > 0.5), all 2-3 term models
#
# Water sample = station x depth; at 12 stations the surface extract was
# amplified at two dilutions (d1, d5) and those PCR replicates are pooled.
###############################################################################

source("R/00_setup.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
stations <- read.csv(path_stations)
raw <- read.csv(path_replicates)
rc  <- paste0("r", 1:5)

score <- function(min_reads = 1, min_reps = 1) {
  raw$pos <- rowSums(raw[, rc] >= min_reads, na.rm = TRUE)
  smp <- aggregate(pos ~ station + depth_m + species, data = raw, FUN = sum)
  smp$det <- smp$pos >= min_reps
  st <- aggregate(det ~ station + species, data = smp, FUN = any)
  st
}

# ---- Table S5 -----------------------------------------------------------------
raw$pos <- rowSums(raw[, rc] >= 1, na.rm = TRUE)
smp <- aggregate(cbind(pos, n_reps) ~ station + depth_m + species, data = raw, FUN = sum)
s5 <- do.call(rbind, lapply(names(species_models), function(code) {
  d <- smp[smp$species == code & smp$pos > 0, ]
  depths <- tapply(d$depth_m, d$station, function(x) paste(sort(unique(x)), collapse = "+"))
  data.frame(species = species_models[[code]]$label,
             stations_detected = length(depths),
             surface_only = sum(depths == "0"), m50_only = sum(depths == "50"),
             both_depths = sum(depths == "0+50"),
             positive_samples = nrow(d),
             mean_prop_reps_positive = round(mean(d$pos / d$n_reps), 2),
             samples_1_rep = sum(d$pos == 1), samples_2plus_reps = sum(d$pos >= 2))
}))
write.csv(s5, file.path(path_results, "tableS5_detection_structure.csv"), row.names = FALSE)
print(s5, row.names = FALSE)

# ---- Table S6 -----------------------------------------------------------------
crit <- list("≥ 1 read (main text)" = c(1, 1), "≥ 2 reads" = c(2, 1),
             "≥ 10 reads" = c(10, 1), "≥ 2 positive PCR replicates" = c(1, 2))
cv_auc <- function(d, resp, terms, reps = 50) {
  if (sum(d[[resp]]) < 5) return(NA)
  a <- replicate(reps, {
    f <- stratified_folds(d[[resp]], k_folds); p <- rep(NA, nrow(d))
    for (k in seq_len(k_folds)) {
      m <- fit_gam(make_formula(resp, terms, TRUE), d[f != k, ], TRUE)
      if (!is.null(m)) p[f == k] <- predict(m, d[f == k, ], type = "response")
    }
    auc_mw(d[[resp]][!is.na(p)], p[!is.na(p)])
  })
  median(a, na.rm = TRUE)
}
s6 <- do.call(rbind, lapply(names(crit), function(nm) {
  st <- score(crit[[nm]][1], crit[[nm]][2])
  out <- data.frame(criterion = nm)
  any_focal <- 0
  for (code in names(species_models)) {
    det <- st$det[st$species == code][match(stations$station, st$station[st$species == code])]
    d <- stations; d[[code]] <- as.integer(det)
    out[[paste0(code, "_n")]] <- sum(det)
    out[[paste0(code, "_cvAUC")]] <- round(cv_auc(d, code, species_models[[code]]$terms), 2)
  }
  wide <- tapply(st$det, st$station, any); out$any_focal_stations <- sum(wide)
  out
}))
write.csv(s6, file.path(path_results, "tableS6_threshold_sensitivity.csv"), row.names = FALSE)
print(s6, row.names = FALSE)

# ---- Table S3b: variable importance -------------------------------------------
v <- c("lat", "lon", "bathy", "slope", "dist_shore", "sst")
cand <- Filter(function(x) !all(c("bathy", "dist_shore") %in% x),
               c(combn(v, 2, simplify = FALSE), combn(v, 3, simplify = FALSE)))
modsel <- list()
imp <- do.call(rbind, lapply(names(species_models), function(code) {
  fits <- lapply(cand, function(x) fit_gam(make_formula(code, x, FALSE), stations, FALSE))
  aic <- sapply(fits, AIC); w <- exp(-(aic - min(aic)) / 2); w <- w / sum(w)
  # Table S3a: every candidate model, ordered by AIC
  inc <- t(sapply(cand, function(x) as.integer(v %in% x))); colnames(inc) <- v
  modsel[[code]] <<- data.frame(species = species_models[[code]]$label,
    intercept = round(sapply(fits, function(m) unname(coef(m)[1])), 2), inc,
    df = round(sapply(fits, function(m) attr(logLik(m), "df")), 2),
    logLik = round(sapply(fits, function(m) as.numeric(logLik(m))), 2),
    AIC = round(aic, 2), dAIC = round(aic - min(aic), 2), weight = round(w, 3),
    check.names = FALSE)[order(aic), ]
  active <- sapply(v, function(p) sapply(seq_along(cand), function(i)
    p %in% cand[[i]] && sum(fits[[i]]$edf[grep(paste0("s\\(", p, "\\)"), names(fits[[i]]$edf))]) > 0.5))
  data.frame(species = species_models[[code]]$label, t(round(colSums(active * w), 2)),
             models_dAIC_lt2 = sum(aic - min(aic) < 2), weight_best = round(max(w), 2),
             check.names = FALSE)
}))
write.csv(imp, file.path(path_results, "tableS3b_variable_importance.csv"), row.names = FALSE)
write.csv(do.call(rbind, modsel), file.path(path_results, "tableS3a_model_selection.csv"), row.names = FALSE)
print(imp, row.names = FALSE)

# correlations among predictors (Spearman) for the Methods
write.csv(round(cor(stations[, v], method = "spearman"), 2),
          file.path(path_results, "predictor_correlations.csv"))

# concurvity of the terms of each best-supported GAM (mgcv::concurvity, each
# smooth against the rest of the model), reported in Results for the correlated
# longitude and distance-to-shore terms of Pacific white-sided dolphin
fits_cc <- readRDS(file.path(path_results, "fitted_models.rds"))
conc <- do.call(rbind, lapply(names(species_models), function(code) {
  cc <- mgcv::concurvity(fits_cc[[code]]$original, full = TRUE)
  tm <- colnames(cc)[-1]
  data.frame(species = species_models[[code]]$label, term = sub("^s\\((.*)\\)$", "\\1", tm),
             observed = round(cc["observed", tm], 2), worst = round(cc["worst", tm], 2), row.names = NULL)
}))
write.csv(conc, file.path(path_results, "concurvity_best_models.csv"), row.names = FALSE)
print(conc, row.names = FALSE)

# ---------------------------------------------------------------------------
# Spatial autocorrelation of GAM residuals (Moran's I, inverse-distance
# weights, permutation p value) and nearest-neighbour distance between stations
# ---------------------------------------------------------------------------
stn  <- read.csv(path_stations)
fits <- readRDS(file.path(path_results, "fitted_models.rds"))
xy_km <- cbind(stn$lon * cos(mean(stn$lat) * pi / 180), stn$lat) * 111.32
Dm <- as.matrix(dist(xy_km)); Wm <- 1 / Dm; diag(Wm) <- 0
moran <- function(z) { z <- z - mean(z); (length(z) / sum(Wm)) * sum(Wm * outer(z, z)) / sum(z^2) }
set.seed(seed)
sac <- do.call(rbind, lapply(names(species_models), function(code) {
  r <- residuals(fits[[code]]$original, type = "deviance")
  I <- moran(r); null <- replicate(4999, moran(sample(r)))
  data.frame(species = species_models[[code]]$label, morans_I = round(I, 3),
             p_value = round((sum(null >= I) + 1) / (4999 + 1), 3))
}))
nn <- apply(Dm + diag(Inf, nrow(Dm)), 1, min)
sac$nn_distance_km_median <- round(median(nn), 1)
sac$nn_distance_km_min <- round(min(nn), 1); sac$nn_distance_km_max <- round(max(nn), 1)
write.csv(sac, file.path(path_results, "spatial_autocorrelation_residuals.csv"), row.names = FALSE)
print(sac, row.names = FALSE)

# ---------------------------------------------------------------------------
# Carry-over in the ship's seawater intake: do surface detections occur at
# consecutive stations along the cruise track more often than expected by
# chance? Sampling order from the cruise log (data/raw/station_sampling_order.csv,
# order of the first sample number assigned at each station). Test statistic:
# number of consecutive pairs of surface-sampled stations that are both positive;
# null distribution from 9999 random permutations of the detections.
# ---------------------------------------------------------------------------
ord_st <- read.csv("data/raw/station_sampling_order.csv")
rp <- read.csv(path_replicates)
rp$y <- rowSums(rp[, paste0("r", 1:5)] > 0, na.rm = TRUE)
surf <- ord_st$station[ord_st$station %in% rp$station[rp$depth_m == 0]]   # stations with a surface sample, in cruise order
set.seed(seed)
carry <- do.call(rbind, lapply(names(species_models), function(code) {
  pos <- unique(rp$station[rp$species == code & rp$depth_m == 0 & rp$y > 0])
  x <- as.integer(surf %in% pos)
  pairs <- function(z) sum(z[-1] == 1 & z[-length(z)] == 1)
  obs <- pairs(x); null <- replicate(9999, pairs(sample(x)))
  data.frame(species = species_models[[code]]$label, surface_stations = length(x),
             surface_positives = sum(x), consecutive_positive_pairs = obs,
             expected_pairs = round(mean(null), 2), p_value = round((sum(null >= obs) + 1) / (9999 + 1), 3))
}))
write.csv(carry, file.path(path_results, "intake_carryover_test.csv"), row.names = FALSE)
print(carry, row.names = FALSE)
