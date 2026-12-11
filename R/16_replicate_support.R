###############################################################################
# 16_replicate_support.R
# Robustness checks added for resubmission:
#   Table S10  PCR-replicate support of the station-level detections of the
#              three focal species: reads per PCR replicate, lowest positive
#              replicate as % of the species' maximum in the same MiSeq run
#              (index-misassignment check), and detections when every water
#              sample is scored with three replicates of a single extract
#              (the diluted one, d5, where both dilutions were sequenced).
#   Table S6   additional row: replicates below 1% of the species' maximum in
#              the same run set to zero (fixed-predictor CV AUC, 50 repeats,
#              as for the other rows of Table S6).
#   Results    humpback whale: nested CV AUC of each repetition against the
#              number of outer folds that selected bathymetry + SST.
#
# Runs: run 306 = PCR replicate 1, 307 = replicate 2, 308 = replicates 3-5.
# Output: results/tableS11_replicate_support.csv
#         results/tableS6_run_maximum_filter.csv
#         results/nested_selection_frequency_humpback.csv
###############################################################################

source("R/00_setup.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
stations <- read.csv(path_stations)
rc     <- paste0("r", 1:5)
run_of <- c(r1 = "306", r2 = "307", r3 = "308", r4 = "308", r5 = "308")
latin  <- c("Lagenorhynchus obliquidens" = "pwsd", "Megaptera novaeangliae" = "mn",
            "Grampus griseus" = "gg")

raw <- read.csv("data/derived/pcr_replicates_all_taxa.csv")
raw <- raw[raw$species %in% names(latin), ]
raw$code <- unname(latin[raw$species])

# maximum reads of each species in each run
run_max <- function(code, run) {
  d <- raw[raw$code == code, names(run_of)[run_of == run], drop = FALSE]
  max(unlist(d), na.rm = TRUE)
}
mx <- outer(names(species_models), c("306", "307", "308"), Vectorize(run_max))
dimnames(mx) <- list(names(species_models), c("306", "307", "308"))
print(mx)
pct_of_max <- function(code, col, x) 100 * x / mx[code, run_of[[col]]]

# ---- Table S10 ----------------------------------------------------------------
pos <- raw[rowSums(raw[, rc] > 0, na.rm = TRUE) > 0, ]
pos$extract <- sub(".*-(d[15])$", "\\1", pos$extract_id)
fmt <- function(v) formatC(v, big.mark = ",", format = "d")
pos$reads <- apply(pos[, rc], 1, function(v) { v <- as.numeric(v); paste(fmt(v[!is.na(v)]), collapse = " / ") })
pos$lowest_pct <- sapply(seq_len(nrow(pos)), function(i) {
  v <- sapply(rc, function(col) { x <- pos[i, col]; if (is.na(x) || x == 0) NA else pct_of_max(pos$code[i], col, x) })
  min(v, na.rm = TRUE)
})
# three replicates of a single extract (d5 where both dilutions exist)
key  <- paste(raw$station, raw$depth_m)
has5 <- tapply(grepl("-d5$", raw$extract_id), key, any)
keep <- ifelse(has5[key], grepl("-d5$", raw$extract_id), TRUE)
r3   <- raw[keep, ]
r3$pos <- rowSums(r3[, c("r1", "r2", "r3")] > 0, na.rm = TRUE)
st3  <- tapply(r3$pos, paste(r3$station, r3$code), function(x) sum(x) > 0)
s11 <- data.frame(species = sapply(pos$code, function(c) species_models[[c]]$label),
                  station = pos$station, depth_m = pos$depth_m, extract = pos$extract,
                  reads_per_replicate = pos$reads,
                  lowest_positive_pct_of_run_max = round(pos$lowest_pct, 2),
                  detected_3_replicates_single_extract = st3[paste(pos$station, pos$code)],
                  row.names = NULL)
s11 <- s11[order(match(pos$code, names(species_models)), s11$station, s11$depth_m, s11$extract), ]
write.csv(s11, file.path(path_results, "tableS11_replicate_support.csv"), row.names = FALSE)
print(s11, row.names = FALSE)

# ---- Table S6, run-maximum filter ----------------------------------------------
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
filt <- raw
for (col in rc) {
  x <- filt[[col]]; ok <- !is.na(x) & x > 0
  thr <- mx[cbind(filt$code, run_of[[col]])]
  x[ok & x < 0.01 * thr] <- 0; filt[[col]] <- x
}
filt$pos <- rowSums(filt[, rc] > 0, na.rm = TRUE)
st1 <- tapply(filt$pos, list(filt$station, filt$code), function(x) sum(x) > 0)
s6 <- data.frame(criterion = "≥ 1% of the species' maximum in the same run")
for (code in names(species_models)) {
  d <- stations; d[[code]] <- as.integer(st1[d$station, code])
  s6[[paste0(code, "_n")]] <- sum(d[[code]])
  s6[[paste0(code, "_cvAUC")]] <- round(cv_auc(d, code, species_models[[code]]$terms), 2)
}
s6$any_focal_stations <- sum(apply(st1[stations$station, names(species_models)], 1, any))
write.csv(s6, file.path(path_results, "tableS6_run_maximum_filter.csv"), row.names = FALSE)
print(s6, row.names = FALSE)

# ---- Humpback whale: selection frequency vs nested AUC -------------------------
v <- c("lat", "lon", "bathy", "slope", "dist_shore", "sst")
cand <- Filter(function(x) !all(c("bathy", "dist_shore") %in% x),
               c(combn(v, 2, simplify = FALSE), combn(v, 3, simplify = FALSE)))
obs <- readRDS(file.path(path_results, "nested", "obs_mn.rds"))
sf <- data.frame(auc = sapply(obs, function(x) x$metrics["auc"]),
                 folds_bathy_sst = sapply(obs, function(x)
                   sum(sapply(cand[x$selected], function(m) all(c("bathy", "sst") %in% m)))))
ct <- suppressWarnings(cor.test(sf$auc, sf$folds_bathy_sst, method = "spearman"))
summ <- data.frame(
  spearman_rho = round(unname(ct$estimate), 2), p = signif(ct$p.value, 2),
  median_auc_le2 = round(median(sf$auc[sf$folds_bathy_sst <= 2]), 2), n_le2 = sum(sf$folds_bathy_sst <= 2),
  median_auc_ge4 = round(median(sf$auc[sf$folds_bathy_sst >= 4]), 2), n_ge4 = sum(sf$folds_bathy_sst >= 4))
write.csv(sf, file.path(path_results, "nested_selection_frequency_humpback.csv"), row.names = FALSE)
print(summ, row.names = FALSE)
