###############################################################################
# 02_fit_gams.R
# Fits the best GAM for each focal species (manuscript specification) and a
# regularized version, compares them, and saves the fitted models and
# partial-effect plots.
#
# Output: results/model_comparison_original_vs_regularized.csv
#         results/fitted_models.rds
#         results/figS_partial_effects.png
###############################################################################

source("R/00_setup.R")
stations <- read.csv(path_stations)

models <- list(); comp <- list()
for (code in names(species_models)) {
  spec <- species_models[[code]]
  for (reg in c(FALSE, TRUE)) {
    m <- fit_gam(make_formula(code, spec$terms, regularized = reg), stations, reg)
    st <- summary(m)
    comp[[length(comp) + 1]] <- data.frame(
      species = spec$label,
      specification = if (reg) sprintf("regularized (k = %d, select = TRUE)", k_basis)
                      else "original (bs = 'ts', default k)",
      term = rownames(st$s.table),
      edf = round(st$s.table[, "edf"], 2),
      chi_sq = round(st$s.table[, "Chi.sq"], 2),
      p_value = signif(st$s.table[, "p-value"], 6),
      r2_adj = round(st$r.sq, 3),
      dev_explained = round(100 * st$dev.expl, 1),
      AIC = round(AIC(m), 2),
      row.names = NULL)
    models[[code]][[if (reg) "regularized" else "original"]] <- m
  }
}
comp <- do.call(rbind, comp)
write.csv(comp, file.path(path_results, "model_comparison_original_vs_regularized.csv"),
          row.names = FALSE)
saveRDS(models, file.path(path_results, "fitted_models.rds"))
print(comp, row.names = FALSE)

# Partial effects of the original (manuscript) models, on the link scale
term_lab <- c(lat = "Latitude (\u00b0)", lon = "Longitude (\u00b0)", bathy = "Bathymetry (m)",
              slope = "Slope (\u00b0)", dist_shore = "Distance to shore (km)",
              sst = "Seawater temperature (\u00b0C)")
ragg::agg_png(file.path(path_results, "figS_partial_effects.png"),
              width = 2400, height = 1500, res = 230)
par(family = font_family)
op <- par(mfcol = c(2, 3), mar = c(4.2, 4.2, 2.5, 1))  # one column per species
for (code in names(species_models)) {
  m <- models[[code]]$original
  for (j in seq_along(species_models[[code]]$terms)) {
    plot(m, select = j, shade = TRUE, shade.col = "grey85", rug = TRUE,
         main = species_models[[code]]$label, cex.main = 0.95,
         ylab = "Partial effect (logit)",
         xlab = term_lab[[species_models[[code]]$terms[j]]])
  }
}
par(op); dev.off()
