###############################################################################
# 05_occupancy.R  (exploratory sensitivity analysis)
# Multi-scale occupancy model that separates eDNA presence from detection,
# using the hierarchical structure of the samples:
#
#   station j : z_j  ~ Bernoulli(psi_j)          occupancy (eDNA present at the station)
#   sample k  : a_jk ~ Bernoulli(z_j * theta_k)  availability of eDNA in the water sample
#   PCR rep l : y_jkl ~ Bernoulli(a_jk * p)      detection in each PCR replicate
#
#   logit(psi_j)  = b0 + b1 * x1_j + b2 * x2_j   (the two covariates of the GAM,
#                                                  standardized, linear: their GAM
#                                                  smooths had edf close to 1)
#   logit(theta)  = a0 [+ a1 * depth50]           sample availability, optional depth effect
#   logit(p)      = c0                            detection per PCR replicate
#
# Fitted by penalized maximum likelihood (Nichols et al., 2008; Dorazio & Erickson, 2018).
# With so few detections, unpenalized estimates diverge (complete separation of
# detections along the covariates), so every coefficient carries a weakly
# informative normal penalty, N(0, 2.5^2) on the logit scale, equivalent to the
# posterior mode under weakly informative priors (Gelman et al., 2008).
# With 6-10 detections per species, estimates are imprecise and should be
# read as a sensitivity analysis of the naive (GAM) results, not as final values.
#
# Input : data/derived/pcr_replicates_focal.csv (reads per PCR replicate, focal
#         species) and data/derived/station_data.csv, both written by 01
# Output: results/occupancy_parameters.csv, results/occupancy_summary.csv,
#         results/not_in_paper/figS_occupancy_maps.png (not shown in the manuscript)
###############################################################################

source("R/00_setup.R")
set.seed(seed)

source("R/occupancy_functions.R")   # likelihood, fitting and derived quantities

# ---------------------------------------------------------------------------
# Fit, compare availability models, summarize
# ---------------------------------------------------------------------------
par_rows <- list(); sum_rows <- list(); fits <- list()
for (code in names(species_models)) {
  m0 <- fit_occu(code, depth_effect = FALSE)
  m1 <- fit_occu(code, depth_effect = TRUE)
  m  <- if (m1$aic < m0$aic - 2) m1 else m0          # depth effect only if clearly supported
  fits[[code]] <- m
  nb <- ncol(m$X); est <- m$opt$par; se <- m$se
  pnames <- c("psi_intercept", paste0("psi_", species_models[[code]]$terms),
              "theta_intercept", if (m$depth_effect) "theta_depth50", "p_intercept")
  par_rows[[code]] <- data.frame(species = species_models[[code]]$label, parameter = pnames,
                                 estimate_logit = round(est, 3), se = round(se, 3),
                                 lower95 = round(est - 1.96 * se, 3),
                                 upper95 = round(est + 1.96 * se, 3), row.names = NULL)

  psi   <- plogis(drop(m$X %*% est[1:nb]))
  samp  <- m$samp
  theta <- plogis(est[nb + 1] + (if (m$depth_effect) est[nb + 2] else 0) * samp$depth50)
  p     <- plogis(est[length(est)])
  ci_p  <- plogis(est[length(est)] + c(-1.96, 1.96) * se[length(se)])
  ci_th <- plogis(est[nb + 1] + c(-1.96, 1.96) * se[nb + 1])
  # probability of detecting eDNA at an occupied station, given its samples and replicates
  miss  <- tapply(1 - theta * (1 - (1 - p)^samp$n_reps), samp$sid, prod)
  pstar <- 1 - miss
  # finite-sample estimate of the number of stations where eDNA was present
  det   <- stations[[code]] == 1
  cond  <- ifelse(det, 1, psi * miss / (psi * miss + 1 - psi))

  sum_rows[[code]] <- data.frame(
    species = species_models[[code]]$label,
    stations_detected = sum(det),
    p_per_PCR_replicate = sprintf("%.2f (%.2f-%.2f)", p, ci_p[1], ci_p[2]),
    theta_per_sample = sprintf("%.2f (%.2f-%.2f)", plogis(est[nb + 1]), ci_th[1], ci_th[2]),
    depth_effect_on_theta = if (m$depth_effect) "retained" else "not supported",
    mean_station_detectability = round(mean(pstar), 2),
    naive_occupancy = round(mean(det), 2),
    corrected_occupancy = round(mean(cond), 2),
    est_stations_with_eDNA = round(sum(cond), 1),
    AIC_theta_const = round(m0$aic, 2), AIC_theta_depth = round(m1$aic, 2))
}
par_tab <- do.call(rbind, par_rows); sum_tab <- do.call(rbind, sum_rows)
write.csv(par_tab, file.path(path_results, "occupancy_parameters.csv"), row.names = FALSE)
write.csv(sum_tab, file.path(path_results, "occupancy_summary.csv"), row.names = FALSE)
print(sum_tab, row.names = FALSE)

# ---------------------------------------------------------------------------
# Occupancy maps and comparison with the naive GAM surface
# ---------------------------------------------------------------------------
maps_env <- new.env()
sys.source("R/04_prediction_maps.R", envir = maps_env)   # rebuilds grid, basemap, base_map()
grid <- maps_env$grid
naive <- read.csv(file.path(path_results, "prediction_grid.csv"))

occ_long <- list(); cmp <- character()
for (code in names(species_models)) {
  m <- fits[[code]]; nb <- ncol(m$X)
  Xg <- cbind(1, sapply(names(m$scl), function(v) (grid[[v]] - m$scl[[v]][1]) / m$scl[[v]][2]))
  psi_g <- plogis(drop(Xg %*% m$opt$par[1:nb]))
  nv <- naive[naive$code == code, ]
  rho <- cor(psi_g, nv$prob, method = "spearman")
  cmp[code] <- sprintf("n = %d detections\nSpearman \u03c1 with GAM = %.2f",
                       sum(maps_env$stations[[code]]), rho)
  occ_long[[code]] <- transform(nv, prob = psi_g)
}
maps_env$subtitle_for <- function(code) cmp[[code]]
codes <- names(species_models)
occ_maps <- lapply(seq_along(codes), function(i)
  maps_env$base_map(occ_long[[codes[i]]], "prob", maps_env$seq_orange, c(0, 1),
                    "Probability that a station\nholds eDNA (\u03c8)", codes[i]) +
    ggplot2::labs(title = sprintf("(%s) %s", letters[i], species_models[[codes[i]]]$label)))
figO <- patchwork::wrap_plots(occ_maps, nrow = 1) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(path_not_in_paper, "figS_occupancy_maps.png"), figO,
                width = 190, height = 104, units = "mm", dpi = 400, bg = "white")
cat("\nSpearman correlation, occupancy vs naive GAM surface:\n"); print(cmp)
