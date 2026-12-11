###############################################################################
# 14_figure2_pwsd.R
# Figure 2: the Pacific white-sided dolphin model, the only one that
# predicted held-out stations better than chance under nested
# cross-validation. (a) Predicted eDNA presence probability; (b, c) partial
# effects of the two predictors of the best model; (d) nested permutation
# null distribution and observed cross-validated AUC.
# Also writes the maps of the two exploratory models (not shown in the
# manuscript).
#
# Requires: outputs of 02, 04 and 11 (fitted_models.rds, prediction grid,
#           nested/obs_pwsd.rds, nested/perm_pwsd.rds)
# Output:   results/fig2_pwsd.png (+ .pdf)
#           results/not_in_paper/figS_exploratory_maps.png
###############################################################################

maps_env <- new.env()
sys.source("R/04_prediction_maps.R", envir = maps_env)   # base_map(), inset, grid
attach(maps_env, warn.conflicts = FALSE)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

col_pwsd <- "#2a78d6"
fits <- readRDS(file.path(path_results, "fitted_models.rds"))
m    <- fits$pwsd$original
st   <- read.csv(path_stations)

# (a) map ---------------------------------------------------------------------
pa <- base_map(pred_long[pred_long$code == "pwsd", ], "prob", seq_orange, c(0, 1),
               "eDNA presence probability", "pwsd", ocean_label = FALSE) +
  scale_fill_gradientn(colours = seq_orange, limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       name = "eDNA presence probability",
                       guide = guide_colourbar(barwidth = unit(38, "mm"), barheight = unit(2.4, "mm"),
                                               title.position = "top", title.hjust = 0.5,
                                               ticks.colour = "white", frame.colour = NA, order = 1)) +
  scale_shape_manual(values = c("Detected" = 21, "Not detected" = 21), name = "eDNA station",
                     breaks = c("Detected", "Not detected"),
                     guide = guide_legend(title.position = "top", title.hjust = 0.5, nrow = 1, order = 2,
                                          override.aes = list(fill = c("#1F1F1F", "white"), size = 2))) +
  labs(title = "(a) Predicted eDNA presence probability", subtitle = NULL) +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(4, "mm"))
pa <- pa + inset_element(inset, left = 0.015, bottom = 0.015, right = 0.30, top = 0.42, align_to = "panel")

# (b, c) partial effects --------------------------------------------------------
partial <- function(var, xlab, lab, xfun = identity) {
  nd <- as.data.frame(lapply(st[, c("dist_shore", "lon")], function(x) rep(median(x), 200)))
  nd[[var]] <- seq(min(st[[var]]), max(st[[var]]), length.out = 200)
  pr <- predict(m, newdata = nd, type = "terms", se.fit = TRUE)
  j  <- grep(paste0("s\\(", var, "\\)"), colnames(pr$fit))
  d  <- data.frame(x = xfun(nd[[var]]), fit = pr$fit[, j], se = pr$se.fit[, j])
  rg <- data.frame(x = xfun(st[[var]]), det = st$pwsd == 1)
  ggplot(d, aes(x, fit)) +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
    geom_ribbon(aes(ymin = fit - 1.96 * se, ymax = fit + 1.96 * se), fill = col_pwsd, alpha = 0.18) +
    geom_line(colour = col_pwsd, linewidth = 0.7) +
    geom_rug(data = rg[!rg$det, ], aes(x = x), inherit.aes = FALSE, sides = "b",
             colour = "grey55", length = unit(1.6, "mm"), linewidth = 0.3) +
    geom_rug(data = rg[rg$det, ], aes(x = x), inherit.aes = FALSE, sides = "t",
             colour = "#1F1F1F", length = unit(2.2, "mm"), linewidth = 0.45) +
    labs(x = xlab, y = "Partial effect (logit)", title = lab) +
    theme_classic(base_size = 8, base_family = font_family) +
    theme(plot.title = element_text(face = "bold", size = 9.5), axis.text = element_text(size = 7))
}
pb <- partial("dist_shore", "Distance to shore (km)", "(b) Distance to shore")
pc <- partial("lon", "Longitude (\u00b0W)", "(c) Longitude", xfun = function(x) -x) +
  scale_x_reverse()

# (d) nested permutation test --------------------------------------------------
nn  <- readRDS(file.path(path_results, "nested", "perm_pwsd.rds"))
obs <- median(sapply(readRDS(file.path(path_results, "nested", "obs_pwsd.rds")),
                     function(x) x$metrics["auc"]))
pd <- ggplot(data.frame(auc = nn), aes(auc)) +
  geom_histogram(breaks = seq(0.2, 1, 0.025), fill = "grey80", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.5, linetype = "dotted", colour = "grey40") +
  geom_vline(xintercept = obs, colour = col_pwsd, linewidth = 0.9) +
  annotate("text", x = obs - 0.015, y = Inf, vjust = 1.6, hjust = 1, size = 2.5, family = font_family,
           label = sprintf("observed\nAUC = %.2f", obs), lineheight = 0.9, colour = col_pwsd) +
  scale_x_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Cross-validated AUC (nested)", y = "Permutations",
       title = "(d) Nested cross-validation",
       subtitle = sprintf("99 permutations; p = %.2f", (1 + sum(nn >= obs)) / (1 + length(nn)))) +
  theme_classic(base_size = 8, base_family = font_family) +
  theme(plot.title = element_text(face = "bold", size = 9.5),
        plot.subtitle = element_text(size = 7.5, colour = "grey25"), axis.text = element_text(size = 7))

fig2 <- (pa | (pb / pc / pd)) + plot_layout(widths = c(1.35, 1))
ggsave(file.path(path_results, "fig2_pwsd.png"), fig2, width = 190, height = 150,
       units = "mm", dpi = 400, bg = "white")
ggsave(file.path(path_results, "fig2_pwsd.pdf"), fig2, width = 190, height = 150, units = "mm",
       bg = "white", device = if (capabilities("cairo")) cairo_pdf else "pdf")

# Supporting Information: maps of the two exploratory models ------------------
ex <- lapply(1:2, function(i) {
  code <- c("mn", "gg")[i]
  base_map(pred_long[pred_long$code == code, ], "prob", seq_orange, c(0, 1),
           "eDNA presence probability", code, ocean_label = TRUE) +
    labs(title = sprintf("(%s) %s", letters[i], species_models[[code]]$label))
})
figSx <- wrap_plots(ex, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(1, "mm"))
ggsave(file.path(path_not_in_paper, "figS_exploratory_maps.png"), figSx, width = 150, height = 112,
       units = "mm", dpi = 400, bg = "white")
cat("Figure 2 written\n")
