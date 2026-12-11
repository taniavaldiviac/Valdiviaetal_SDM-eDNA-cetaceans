###############################################################################
# 06_occupancy_sensitivity_detection.R
# (1) Sensitivity of the occupancy results to the strength of the penalty
#     (prior SD = 1.5, 2.5 and 5 on the logit scale).
# (2) Figure S3: the eDNA detection hierarchy for each focal species, from the
#     model selected by AIC (depth effect on sample availability retained only
#     when it lowers AIC by more than 2, as in Table S7), with 95% intervals
#     from 20000 draws of the approximate sampling distribution of the estimates.
#
# Output: results/occupancy_sensitivity.csv
#         results/detection_hierarchy.csv
#         results/figS_detection_hierarchy.png (+ .pdf)
#         results/figS_design_curves.png, design_curves.csv
#
# Appendix S1 of the Supporting Information. The water-sample level (theta) is
# weakly identified: only 2 of the 24 station-level detections occurred in both
# water samples, so these results are reported as a complementary analysis.
###############################################################################

source("R/00_setup.R")
suppressPackageStartupMessages({ library(ggplot2); library(MASS); library(ragg) })
set.seed(seed)

# ---------------------------------------------------------------------------
# (1) Sensitivity to the penalty
# ---------------------------------------------------------------------------
source("R/occupancy_functions.R")
sens <- list()
for (psd in c(1.5, 2.5, 5)) {
  for (code in names(species_models)) {
    m0 <- fit_occu(code, FALSE, prior_sd = psd); m1 <- fit_occu(code, TRUE, prior_sd = psd)
    m  <- if (m1$aic < m0$aic - 2) m1 else m0
    nb <- ncol(m$X); est <- m$opt$par
    psi   <- plogis(drop(m$X %*% est[1:nb]))
    theta <- plogis(est[nb + 1] + (if (m$depth_effect) est[nb + 2] else 0) * m$samp$depth50)
    p     <- plogis(est[length(est)])
    miss  <- tapply(1 - theta * (1 - (1 - p)^m$samp$n_reps), m$samp$sid, prod)
    det   <- stations[[code]] == 1
    cond  <- ifelse(det, 1, psi * miss / (psi * miss + 1 - psi))
    gam_fit <- readRDS(file.path(path_results, "fitted_models.rds"))[[code]]$original
    sens[[length(sens) + 1]] <- data.frame(
      prior_sd = psd, species = species_models[[code]]$label,
      p_PCR = round(p, 2), station_detectability = round(mean(1 - miss), 2),
      naive_occupancy = round(mean(det), 2), corrected_occupancy = round(mean(cond), 2),
      depth_effect = if (m$depth_effect) "retained" else "not supported",
      dAIC_depth = round(m0$aic - m1$aic, 1),
      spearman_psi_vs_GAM_at_stations = round(cor(psi, fitted(gam_fit), method = "spearman"), 2),
      psi_slope_1 = round(est[2], 2), psi_slope_2 = round(est[3], 2))
  }
}
sens <- do.call(rbind, sens)
write.csv(sens, file.path(path_results, "occupancy_sensitivity.csv"), row.names = FALSE)
print(sens, row.names = FALSE)

# ---------------------------------------------------------------------------
# (2) Detection hierarchy (prior SD = 2.5, model selected by AIC as in 05)
# ---------------------------------------------------------------------------
draw_ci <- function(x) c(est = x[1], lo = quantile(x[-1], 0.025), hi = quantile(x[-1], 0.975))

hier <- list(); draws_all <- list()
for (code in names(species_models)) {
  m0 <- fit_occu(code, FALSE); m1 <- fit_occu(code, TRUE)
  m  <- if (m1$aic < m0$aic - 2) m1 else m0
  nb <- ncol(m$X); est <- m$opt$par
  V  <- tryCatch(solve(m$opt$hessian), error = function(e) NULL)
  set.seed(seed + match(code, names(species_models)))   # reproducible draws per species
  draws <- rbind(est, if (!is.null(V)) MASS::mvrnorm(20000, est, V))
  draws_all[[code]] <- list(draws = draws, nb = nb, depth = m$depth_effect)
  p   <- plogis(draws[, ncol(draws)])
  th0 <- plogis(draws[, nb + 1])
  th50 <- if (m$depth_effect) plogis(draws[, nb + 1] + draws[, nb + 2]) else th0
  pr3 <- 1 - (1 - p)^3                                   # sample with 3 PCR replicates
  pst <- 1 - (1 - th0 * pr3) * (1 - th50 * pr3)          # station: 0 m + 50 m, 3 PCR each
  comp <- list("PCR replicate (p)" = p,
               "Water sample, 0 m (θ)" = th0, "Water sample, 50 m (θ)" = th50,
               "Station: 2 samples x 3 PCR (p*)" = pst)
  for (lev in names(comp)) {
    ci <- draw_ci(comp[[lev]])
    hier[[length(hier) + 1]] <- data.frame(
      species = species_models[[code]]$label, level = lev,
      estimate = unname(ci[1]), lower95 = unname(ci[2]), upper95 = unname(ci[3]),
      depth_effect = if (m$depth_effect) "retained" else "not supported",
      depth_effect_dAIC = round(m0$aic - m1$aic, 1))
  }
}
hier <- do.call(rbind, hier)
write.csv(transform(hier, estimate = round(estimate, 3), lower95 = round(lower95, 3),
                    upper95 = round(upper95, 3)),
          file.path(path_results, "detection_hierarchy.csv"), row.names = FALSE)

# Figure S3 (compact, single-column, 88 x 50 mm): dot-and-interval plot of the
# detection hierarchy; colour + shape encode species, which are labelled
# directly on the top row; plotmath labels give the symbols
sp_cols   <- c("#2a78d6", "#eb6834", "#1baf7a")
sp_shapes <- c(16, 17, 15)
labs_sp <- sapply(species_models, `[[`, "label")
hier$species <- factor(hier$species, levels = rev(labs_sp))   # first species plots on top
lev_order <- c("PCR replicate (p)", "Water sample, 0 m (θ)",
               "Water sample, 50 m (θ)", "Station: 2 samples x 3 PCR (p*)")
hier$level <- factor(hier$level, levels = rev(lev_order))
lev_lab <- c("PCR replicate (p)"               = quote("PCR replicate ("*italic(p)*")"),
             "Water sample, 0 m (θ)"           = quote("Sample, 0 m ("*italic(theta)*")"),
             "Water sample, 50 m (θ)"          = quote("Sample, 50 m ("*italic(theta)*")"),
             "Station: 2 samples x 3 PCR (p*)" = quote("Station ("*italic(p)*"*)"))
pd <- position_dodge(width = 0.66)

fig3 <- ggplot(hier, aes(x = estimate, y = level, colour = species, shape = species)) +
  geom_hline(yintercept = 1.5, colour = "grey75", linewidth = 0.25, linetype = "22") +
  geom_errorbarh(aes(xmin = lower95, xmax = upper95), height = 0, linewidth = 0.45,
                 position = pd) +
  geom_point(size = 1.5, position = pd) +
  # direct species labels on the top row replace a legend
  geom_text(data = subset(hier, level == "PCR replicate (p)"),
            aes(x = upper95 + 0.02, label = species), position = pd, hjust = 0,
            size = 2.15, family = font_family, show.legend = FALSE) +
  scale_colour_manual(values = setNames(sp_cols, labs_sp), breaks = labs_sp, name = NULL) +
  scale_shape_manual(values = setNames(sp_shapes, labs_sp), breaks = labs_sp, name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = c("0", "0.25", "0.50", "0.75", "1"), expand = c(0.02, 0)) +
  scale_y_discrete(labels = lev_lab) +
  labs(x = "Probability", y = NULL) +

  theme_classic(base_size = 7, base_family = font_family) +
  theme(legend.position = "none",
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
        axis.text.y = element_text(colour = "grey15", size = 6.8),
        axis.text.x = element_text(size = 6.3),
        axis.title.x = element_text(size = 7, margin = margin(t = 2)),
        axis.line = element_line(colour = "grey50", linewidth = 0.3),
        axis.ticks = element_line(colour = "grey50", linewidth = 0.3),
        plot.margin = margin(3, 6, 2, 2))
ggsave(file.path(path_results, "figS_detection_hierarchy.png"), fig3, device = ragg::agg_png,
       width = 88, height = 50, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(path_results, "figS_detection_hierarchy.pdf"), fig3,
       width = 88, height = 50, units = "mm", bg = "white",
       device = if (capabilities("cairo")) cairo_pdf else "pdf")
print(hier[, c("species", "level", "estimate", "lower95", "upper95", "depth_effect_dAIC")], digits = 2)

# ---------------------------------------------------------------------------
# (3) Figure S4: station detectability under alternative sampling designs
#     (paired 0 m + 50 m water samples per station x PCR replicates per sample)
# ---------------------------------------------------------------------------
curves <- list()
for (code in names(species_models)) {
  dr <- draws_all[[code]]$draws; nb <- draws_all[[code]]$nb
  p <- plogis(dr[, ncol(dr)]); th0 <- plogis(dr[, nb + 1])
  th50 <- if (draws_all[[code]]$depth) plogis(dr[, nb + 1] + dr[, nb + 2]) else th0
  for (K in c(1, 3, 6)) for (n in 1:4) {
    r  <- 1 - (1 - p)^K
    ps <- 1 - ((1 - th0 * r) * (1 - th50 * r))^n
    curves[[length(curves) + 1]] <- data.frame(species = species_models[[code]]$label, pcr_replicates = K,
      sample_pairs = n, estimate = ps[1], lower95 = unname(quantile(ps[-1], 0.025)),
      upper95 = unname(quantile(ps[-1], 0.975)))
  }
}
cv <- do.call(rbind, curves)
write.csv(transform(cv, estimate = round(estimate, 3), lower95 = round(lower95, 3), upper95 = round(upper95, 3)),
          file.path(path_results, "design_curves.csv"), row.names = FALSE)
cv$species <- factor(cv$species, levels = labs_sp); cv$Kf <- factor(cv$pcr_replicates, levels = c(1, 3, 6))
here <- subset(cv, pcr_replicates == 3 & sample_pairs == 1)
figS7 <- ggplot(cv, aes(sample_pairs, estimate)) +
  geom_ribbon(data = subset(cv, pcr_replicates == 3), aes(ymin = lower95, ymax = upper95, fill = species), alpha = 0.16) +
  geom_hline(yintercept = 0.95, colour = "grey60", linewidth = 0.3, linetype = "22") +
  annotate("text", x = 0.93, y = 0.972, label = "0.95", hjust = 0, size = 2.1, colour = "grey45", family = font_family) +
  geom_line(aes(colour = species, linetype = Kf, linewidth = Kf)) +
  geom_point(data = here, aes(colour = species), size = 2.2) +
  geom_text(data = here, label = "This survey", hjust = -0.18, vjust = 1.9, size = 2.3, colour = "grey20", family = font_family) +
  facet_wrap(~species, nrow = 1) +
  scale_colour_manual(values = setNames(sp_cols, labs_sp), guide = "none") +
  scale_fill_manual(values = setNames(sp_cols, labs_sp), guide = "none") +
  scale_linetype_manual(values = c("1" = "13", "3" = "solid", "6" = "42"), name = "PCR replicates\nper sample",
                        guide = guide_legend(override.aes = list(colour = "grey25"), keywidth = unit(9, "mm"))) +
  scale_linewidth_manual(values = c("1" = 0.5, "3" = 0.8, "6" = 0.5), name = "PCR replicates\nper sample") +
  scale_x_continuous(breaks = 1:4, limits = c(0.9, 4.15), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.50", "0.75", "1"),
                     expand = c(0.01, 0)) +
  labs(x = "Paired water samples per station (0 m + 50 m)", y = expression("Station detectability ("*italic(p)*"*)")) +
  theme_classic(base_size = 8, base_family = font_family) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8.5, hjust = 0),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25),
        axis.line = element_line(colour = "grey50", linewidth = 0.3), axis.ticks = element_line(colour = "grey50", linewidth = 0.3),
        panel.spacing = unit(5, "mm"), legend.position = c(0.985, 0.04), legend.justification = c(1, 0),
        legend.title = element_text(size = 7), legend.text = element_text(size = 7),
        legend.key.height = unit(3.2, "mm"), legend.background = element_blank())
ggsave(file.path(path_results, "figS_design_curves.png"), figS7, device = ragg::agg_png,
       width = 174, height = 66, units = "mm", dpi = 600, bg = "white")
