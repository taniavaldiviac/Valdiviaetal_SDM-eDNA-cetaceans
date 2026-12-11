###############################################################################
# 15_pcr_replicate_heterogeneity.R
# Are PCR replicates equally likely to amplify captured eDNA, as the
# occupancy model assumes (Appendix S1)? Two comparisons for the three focal
# species, using only extracts with at least one positive replicate:
#   (1) Sequencing run: replicates 1-3 of each extract were amplified and
#       sequenced in runs 306, 307 and 308. Cochran's Q test on the paired
#       binary outcomes, with a permutation p value (outcomes permuted among
#       runs within each extract).
#   (2) Dilution: at 12 surface samples the extract was amplified both
#       undiluted (d1) and diluted (d5). Number of sample x species
#       detections recorded in d1 only, d5 only or both; exact sign test on
#       the discordant ones. Inhibition was not tested by other means.
#
# Output: results/pcr_replicate_heterogeneity.csv
###############################################################################

source("R/00_setup.R")
ra <- read.csv("data/derived/pcr_replicates_all_taxa.csv")
md <- read.csv("data/raw/sample_metadata.csv")
focal <- c("Lagenorhynchus obliquidens", "Megaptera novaeangliae", "Grampus griseus")
x <- ra[ra$species %in% focal, ]
x$y <- rowSums(x[, paste0("r", 1:5)] > 0, na.rm = TRUE)
x$sample_id <- md$sample_id[match(x$extract_id, md$extract_id)]
x$dilution  <- md$dilution[match(x$extract_id, md$extract_id)]

# (1) Sequencing run -----------------------------------------------------------
pos <- x[x$y > 0, ]
B <- (as.matrix(pos[, c("r1", "r2", "r3")]) > 0) * 1        # runs 306, 307, 308
cochran_q <- function(B) {
  k <- ncol(B); G <- colSums(B); L <- rowSums(B)
  (k - 1) * (k * sum(G^2) - sum(G)^2) / (k * sum(L) - sum(L^2))
}
q_obs <- cochran_q(B)
set.seed(seed)
q_null <- replicate(9999, cochran_q(t(apply(B, 1, sample))))
p_perm <- (sum(q_null >= q_obs - 1e-12) + 1) / (9999 + 1)
run_tab <- data.frame(comparison = "run", group = c("306", "307", "308"),
                      positive = colSums(B), of = nrow(B),
                      statistic = round(q_obs, 2), p_value = round(p_perm, 3))
by_sp <- do.call(rbind, lapply(focal, function(s) {
  b <- B[pos$species == s, , drop = FALSE]
  data.frame(comparison = paste("run,", s), group = c("306", "307", "308"),
             positive = colSums(b), of = nrow(b), statistic = NA, p_value = NA)
}))

# (2) Dilution -------------------------------------------------------------------
two <- names(which(tapply(md$dilution, md$sample_id, function(v) length(unique(v))) > 1))
z <- aggregate(y ~ sample_id + species + dilution, x[x$sample_id %in% two, ], sum)
w <- reshape(z, idvar = c("sample_id", "species"), timevar = "dilution", direction = "wide")
w <- w[w$y.d1 > 0 | w$y.d5 > 0, ]
n_d1 <- sum(w$y.d1 > 0 & w$y.d5 == 0); n_d5 <- sum(w$y.d5 > 0 & w$y.d1 == 0); n_both <- sum(w$y.d1 > 0 & w$y.d5 > 0)
p_sign <- binom.test(n_d5, n_d1 + n_d5)$p.value
dil_tab <- data.frame(comparison = "dilution", group = c("d1 only", "d5 only", "both"),
                      positive = c(n_d1, n_d5, n_both), of = nrow(w),
                      statistic = NA, p_value = round(p_sign, 3))
dil_tab$samples_with_two_dilutions <- length(two)

out <- rbind(cbind(rbind(run_tab, by_sp), samples_with_two_dilutions = NA), dil_tab)
write.csv(out, file.path(path_results, "pcr_replicate_heterogeneity.csv"), row.names = FALSE)
print(out, row.names = FALSE)
