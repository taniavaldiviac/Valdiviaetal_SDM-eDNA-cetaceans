###############################################################################
# 08_check_results.R
# Compares the outputs in results/ with the values reported in the manuscript
# and stops if any differs (at the precision reported). Cross-validation and
# permutation values are checked only after a full run (not with --quick).
#
# Output: results/check_manuscript_values.csv
###############################################################################

source("R/00_setup.R")
quick <- isTRUE(quick_run)
rd <- function(f) read.csv(file.path(path_results, f), check.names = FALSE, stringsAsFactors = FALSE)
sp <- sapply(species_models, `[[`, "label")
out <- list()
# round half away from zero, as in the manuscript (R's round() goes to even)
rnd <- function(x, d) sign(x) * floor(abs(x) * 10^d + 0.5 + 1e-9) / 10^d
chk <- function(item, observed, reported, digits = 2) {
  ok <- isTRUE(all(rnd(as.numeric(observed), digits) == as.numeric(reported)))
  out[[length(out) + 1]] <<- data.frame(item = item, observed = paste(rnd(as.numeric(observed), digits), collapse = "; "),
                                        reported = paste(reported, collapse = "; "), passed = ok)
}

# Detections (Table 1, Results)
st <- read.csv(path_stations)
chk("Stations with detection: PWSD, humpback, Risso's", colSums(st[, names(species_models)]), c(10, 8, 6), 0)
chk("Stations with any focal species / none", c(sum(rowSums(st[, names(species_models)]) > 0), sum(rowSums(st[, names(species_models)]) == 0)), c(18, 25), 0)
t1 <- rd("table1_detections_all_taxa.csv")
chk("Taxa detected", nrow(t1), 9, 0)
chk("Table 1 stations per taxon (PWSD, humpback, Risso's, NRWD, Dall's, killer whale, fin, Baird's, harbor porpoise)",
    t1$stations_positive[match(c("Lagenorhynchus obliquidens", "Megaptera novaeangliae", "Grampus griseus",
                                 "Lissodelphis borealis", "Phocoenoides dalli", "Orcinus orca",
                                 "Balaenoptera physalus", "Berardius bairdii", "Phocoena phocoena"), t1$species)],
    c(10, 8, 6, 4, 3, 2, 1, 1, 1), 0)

# Species not modeled: cross-shelf position and co-occurrence with Pacific
# white-sided dolphin (Discussion, The shelf break structures cetacean eDNA presence)
ra <- read.csv("data/derived/pcr_replicates_all_taxa.csv")
ra$y <- rowSums(ra[, paste0("r", 1:5)] > 0, na.rm = TRUE)
sp_st <- function(s) unique(ra$station[ra$species == s & ra$y > 0])
offshore <- function(s) st$bathy[match(sp_st(s), st$station)] < -200
pwsd_st <- st$station[st$pwsd == 1]
chk("Northern right whale dolphin: stations offshore of 200 m, stations shared with PWSD",
    c(sum(offshore("Lissodelphis borealis")), sum(sp_st("Lissodelphis borealis") %in% pwsd_st)), c(4, 3), 0)
chk("Risso's dolphin stations shared with PWSD", sum(sp_st("Grampus griseus") %in% pwsd_st), 5, 0)
chk("Stations over the shelf (< 200 m): Dall's porpoise, killer whale, harbor porpoise",
    sapply(c("Phocoenoides dalli", "Orcinus orca", "Phocoena phocoena"), function(s) sum(!offshore(s))), c(3, 2, 1), 0)
chk("Stations offshore of 200 m: fin whale, Baird's beaked whale",
    sapply(c("Balaenoptera physalus", "Berardius bairdii"), function(s) sum(offshore(s))), c(1, 1), 0)

# Table S5 and S6
s5 <- rd("tableS5_detection_structure.csv")
chk("Table S5 surface only / 50 m only / both (PWSD)", unlist(s5[1, c("surface_only", "m50_only", "both_depths")]), c(9, 1, 0), 0)
chk("Table S5 surface only / 50 m only / both (humpback)", unlist(s5[2, c("surface_only", "m50_only", "both_depths")]), c(2, 5, 1), 0)
chk("Table S5 mean proportion of PCR replicates positive", s5$mean_prop_reps_positive, c(0.38, 0.57, 0.43))
chk("Table S5 positive samples with one positive replicate", s5$samples_1_rep, c(6, 2, 5), 0)
s6 <- rd("tableS6_threshold_sensitivity.csv")
chk("Table S6 detections with >= 2 positive PCR replicates", unlist(s6[4, c("pwsd_n", "mn_n", "gg_n")]), c(4, 7, 1), 0)

# Table S3 (S3c: best models)
mc <- rd("model_comparison_original_vs_regularized.csv")
mo <- mc[grepl("^original", mc$specification), ]
chk("Table S3c p values (PWSD dist_shore, lon; humpback bathy, SST; Risso's lon, slope)",
    mo$p_value, c(0.009, 0.046, 0.003, 0.026, 0.038, 0.053), 3)
chk("Deviance explained (%)", mo$dev_explained[c(1, 3, 5)], c(50.6, 29.2, 22.9), 1)
ms <- rd("tableS3a_model_selection.csv")
chk("Table S3a: 30 candidate models per species", as.vector(table(ms$species)[sp]), c(30, 30, 30), 0)
chk("Table S3a: AIC of best model (PWSD, humpback, Risso's)", sapply(sp, function(x) min(ms$AIC[ms$species == x])), c(29.10, 35.45, 32.73))
imp <- rd("tableS3b_variable_importance.csv")
chk("Relative importance: PWSD dist_shore, lon, SST", unlist(imp[1, c("dist_shore", "lon", "sst")]), c(0.70, 0.63, 0.32))
chk("Relative importance: humpback bathy, SST", unlist(imp[2, c("bathy", "sst")]), c(0.80, 0.80))
chk("Relative importance: Risso's slope, dist_shore, lon", unlist(imp[3, c("slope", "dist_shore", "lon")]), c(0.57, 0.46, 0.44))

# Table 2 (nested cross-validation) and Table S8 (fixed predictors); full run only
if (!quick) {
  nx <- rd("nested_cv_metrics.csv")
  g <- function(d, m) d$median[d$metric == m][match(sp, d$species[d$metric == m])]
  chk("Table 2 nested CV AUC", g(nx, "auc"), c(0.85, 0.63, 0.57))
  chk("Table 2 nested TSS", g(nx, "tss"), c(0.55, 0.19, 0.09))
  chk("Table 2 nested sensitivity", g(nx, "sensitivity"), c(0.70, 0.50, 0.33))
  chk("Table 2 nested specificity", g(nx, "specificity"), c(0.85, 0.74, 0.76))
  chk("Nested Brier (humpback, Risso's)", g(nx, "brier")[2:3], c(0.17, 0.15))
  np <- rd("nested_permutation_test.csv")
  chk("Nested permutation p values", np$p_value[match(sp, np$species)], c(0.01, 0.08, 0.30))
  chk("Nested permutation null: median AUC, min and max across species (Figure S2 caption)", range(np$null_median), c(0.42, 0.47))
  chk("Nested permutation null: 95th percentile of AUC, min and max", range(np$null_upper95), c(0.65, 0.73))
  sel <- rd("nested_cv_selection_frequency.csv")
  chk("Humpback: % of nested training sets selecting bathy + SST", sel$percent[sel$species == sp[2] & sel$model == "bathy + sst"], 41, 0)
  chk("% of nested training sets selecting the best model: PWSD (lon + dist_shore), Risso's (lon + slope) (Table S8; Discussion)",
      c(sel$percent[sel$species == sp[1] & sel$model == "lon + dist_shore"], sel$percent[sel$species == sp[3] & sel$model == "lon + slope"]), c(28, 27), 0)
  t3 <- rd("fixed_predictor_cv_metrics.csv")
  chk("Table S8 AUC with fixed predictors", g(t3, "auc"), c(0.90, 0.78, 0.63))
  pt <- rd("fixed_predictor_permutation_test.csv")
  chk("Table S8 permutation p values, fixed predictors", pt$p_value[match(sp, pt$species)], c(0.005, 0.015, 0.14), 3)
}

# Literature-based model (not reported) and detection thinning (Figure 3, Table S9); full run only
if (!quick) {
  lit <- rd("not_in_paper/literature_model_cv.csv")
  chk("Literature model AUC (not reported)", lit$auc_median[match(sp, lit$species)], c(0.81, 0.78, 0.51))
  chk("Literature model p (not reported)", lit$p_value[match(sp, lit$species)], c(0.005, 0.010, 0.265), 3)
  ds <- rd("detection_subsampling.csv")
  chk("Thinning: median nested AUC with 8, 6, 4 detections", ds$auc_median[match(c(8, 6, 4), ds$detections)], c(0.77, 0.74, 0.65))
  chk("Thinning: data sets above null 95th percentile (of 10)", 10 * ds$prop_above_null95[match(c(8, 6, 4), ds$detections)], c(8, 7, 5), 0)
  chk("Thinning: null 95th percentile with 8, 6, 4", ds$null_upper95[match(c(8, 6, 4), ds$detections)], c(0.68, 0.69, 0.65))
  chk("Humpback and Risso's below every thinned set with as many detections",
      c(0.627 < ds$auc_min[ds$detections == 8], 0.572 < ds$auc_min[ds$detections == 6]), c(1, 1), 0)
}

# Occupancy model (Results, Appendix S1, Figure S3, Table S7)
os <- rd("occupancy_summary.csv")
chk("Corrected occupancy", os$corrected_occupancy[match(sp, os$species)], c(0.34, 0.29, 0.26))
chk("Expected stations holding eDNA", os$est_stations_with_eDNA[match(sp, os$species)], c(14.6, 12.3, 11.4), 1)
dh <- rd("detection_hierarchy.csv")
pst <- dh[grepl("^Station", dh$level), ]
chk("Figure S3 station detectability p*", pst$estimate[match(sp, pst$species)], c(0.53, 0.62, 0.51))
chk("Figure S3 p* 95% limits (lower; upper per species)", c(rbind(pst$lower95, pst$upper95)[, match(sp, pst$species)]),
    c(0.25, 0.74, 0.29, 0.87, 0.13, 0.84))
pcr <- dh[grepl("^PCR", dh$level) & dh$species == sp[1], ]
chk("Figure S3 PCR-replicate p, PWSD", pcr$estimate, 0.28)
th <- dh[grepl("^Water", dh$level) & dh$species == sp[1], ]
chk("Figure S3 theta surface / 50 m, PWSD", th$estimate, c(0.76, 0.16))
chk("Figure S3 theta 95% limits, PWSD (surface; 50 m)", c(th$lower95[1], th$upper95[1], th$lower95[2], th$upper95[2]), c(0.32, 0.96, 0.03, 0.54))
chk("Depth effect on theta, PWSD (delta AIC)", pst$depth_effect_dAIC[pst$species == sp[1]], 6.7, 1)
sens <- rd("occupancy_sensitivity.csv")
sp1 <- sens[sens$species == sp[1], ]
chk("Penalty sensitivity, PWSD depth effect delta AIC (SD 1.5, 2.5, 5)", sp1$dAIC_depth[order(sp1$prior_sd)], c(5.5, 6.7, 7.4), 1)
chk("Penalty sensitivity, corrected occupancy range (SD 1.5-5)", sapply(sp, function(s) diff(range(sens$corrected_occupancy[sens$species == s]))) <= 0.04, c(1, 1, 1), 0)
chk("Spearman rho occupancy vs GAM >= 0.99 (all penalties)", all(sens$spearman_psi_vs_GAM_at_stations >= 0.99), 1, 0)

# Spatial autocorrelation of GAM residuals and station spacing (Results, Predictive performance; Discussion, Limitations)
sac <- read.csv(file.path(path_results, "spatial_autocorrelation_residuals.csv"))
chk("Moran's I of GAM residuals, min and max", range(sac$morans_I), c(-0.13, -0.03))
chk("Moran's I permutation p, minimum across species", min(sac$p_value), 0.56)
chk("Nearest-neighbour station distance km: min, median, max", c(sac$nn_distance_km_min[1], sac$nn_distance_km_median[1], sac$nn_distance_km_max[1]), c(7, 12, 36), 0)
cc <- read.csv(file.path(path_results, "concurvity_best_models.csv"))
chk("Concurvity (observed) of distance to shore and longitude, Pacific white-sided dolphin",
    cc$observed[cc$species == "Pacific white-sided dolphin"][match(c("dist_shore", "lon"), cc$term[cc$species == "Pacific white-sided dolphin"])], c(0.55, 0.47))

# Heterogeneity of PCR replicates by sequencing run and dilution (Appendix S1; Discussion)
ph <- read.csv(file.path(path_results, "pcr_replicate_heterogeneity.csv"))
chk("Positive replicates per run 306, 307, 308 (of 27 positive extract x species)", ph$positive[ph$comparison == "run"], c(17, 8, 16), 0)
chk("Positive extract x species combinations", ph$of[ph$comparison == "run"][1], 27, 0)
chk("Cochran's Q permutation p, runs", ph$p_value[ph$comparison == "run"][1], 0.05)
chk("Two-dilution samples: detections in d1 only, d5 only, both; samples", c(ph$positive[ph$comparison == "dilution"], ph$samples_with_two_dilutions[ph$comparison == "dilution"][1]), c(0, 6, 1, 12), 0)
chk("Sign test p, dilutions", ph$p_value[ph$comparison == "dilution"][1], 0.03)

# Carry-over test for the seawater intake (Discussion, Limitations)
co <- read.csv(file.path(path_results, "intake_carryover_test.csv"))
chk("Intake carry-over permutation p >= 0.14 for all species", all(co$p_value >= 0.14), 1, 0)

out <- do.call(rbind, out)
write.csv(out, file.path(path_results, "check_manuscript_values.csv"), row.names = FALSE)
print(out[, c("item", "observed", "passed")], row.names = FALSE)
if (!all(out$passed)) stop(sum(!out$passed), " value(s) differ from the manuscript; see results/check_manuscript_values.csv")
cat("\nAll", nrow(out), "checks passed", if (quick) "(quick run: cross-validation checks skipped)", "\n")
