###############################################################################
# 12_detection_subsampling.R
# How many detections are needed? Detections of Pacific white-sided dolphin
# (10 stations) are randomly thinned to k = 8, 6 and 4 stations, mimicking a
# lower station detectability, and the nested cross-validation of
# 11_nested_cv.R is repeated on each thinned data set. A permutation null is
# computed for each k with the same procedure.
#
# Usage:  Rscript R/12_detection_subsampling.R sub <k>     thinned data sets
#         Rscript R/12_detection_subsampling.R null <k>    permutation null
#         Rscript R/12_detection_subsampling.R summary
#
# Output: results/detection_subsampling.csv
#         results/fig_detection_subsampling.png
#         results/subsampling/ (intermediate .rds files)
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "summary"
k    <- if (length(args) > 1) as.integer(args[2]) else NA

# reuse candidate set and nested CV from 11_nested_cv.R without running it
nested_env <- new.env()
{
  src <- readLines("R/11_nested_cv.R")
  stop_at <- grep('^args <- commandArgs', src)[1] - 1
  eval(parse(text = src[seq_len(stop_at)]), envir = nested_env)
}
attach(nested_env, warn.conflicts = FALSE)
dir.create(file.path(path_results, "subsampling"), showWarnings = FALSE)

code      <- "pwsd"
n_sub     <- 10   # thinned data sets per k
reps_sub  <- 10   # nested CV repeats per thinned data set
n_null    <- 30   # permutations per k
reps_null <- 2    # nested CV repeats per permutation
if (quick_run) { n_sub <- 2; reps_sub <- 2; n_null <- 5; reps_null <- 1 }

if (mode == "sub") {
  set.seed(seed + 100 + k)
  pos <- which(stations[[code]] == 1)
  res <- parallel::mclapply(seq_len(n_sub), function(i) {
    d <- stations; drop <- sample(pos, length(pos) - k); d[[code]][drop] <- 0
    r <- run_nested(d, code, reps_sub, 1)
    data.frame(k = k, subset = i, auc = median(sapply(r, function(x) x$metrics["auc"]), na.rm = TRUE),
               brier = median(sapply(r, function(x) x$metrics["brier"]), na.rm = TRUE))
  }, mc.cores = n_cores, mc.set.seed = TRUE)
  saveRDS(do.call(rbind, res), file.path(path_results, "subsampling", sprintf("sub_k%d.rds", k)))
}

if (mode == "null") {
  set.seed(seed + 200 + k)
  pos <- which(stations[[code]] == 1)
  nn <- unlist(parallel::mclapply(seq_len(n_null), function(i) {
    d <- stations; d[[code]] <- 0; d[[code]][sample(nrow(d), k)] <- 1
    r <- run_nested(d, code, reps_null, 1)
    median(sapply(r, function(x) x$metrics["auc"]), na.rm = TRUE)
  }, mc.cores = n_cores, mc.set.seed = TRUE))
  saveRDS(nn, file.path(path_results, "subsampling", sprintf("null_k%d.rds", k)))
}

if (mode == "summary") {
  obs <- readRDS(file.path(path_results, "nested", "obs_pwsd.rds"))
  full <- data.frame(k = 10, subset = 1, auc = median(sapply(obs, function(x) x$metrics["auc"])),
                     brier = median(sapply(obs, function(x) x$metrics["brier"])))
  ks <- c(8, 6, 4)
  sub <- do.call(rbind, c(list(full), lapply(ks, function(k)
    readRDS(file.path(path_results, "subsampling", sprintf("sub_k%d.rds", k))))))
  nulls <- c(list(`10` = readRDS(file.path(path_results, "nested", "perm_pwsd.rds"))),
             setNames(lapply(ks, function(k) readRDS(file.path(path_results, "subsampling", sprintf("null_k%d.rds", k)))), ks))
  tab <- do.call(rbind, lapply(c(10, ks), function(k) {
    a <- sub$auc[sub$k == k]; nn <- nulls[[as.character(k)]]
    data.frame(detections = k, n_datasets = length(a),
               auc_median = round(median(a), 3), auc_min = round(min(a), 3), auc_max = round(max(a), 3),
               null_median = round(median(nn), 3), null_upper95 = round(quantile(nn, 0.95), 3),
               prop_above_null95 = round(mean(a > quantile(nn, 0.95)), 2),
               brier_median = round(median(sub$brier[sub$k == k]), 3),
               brier_prevalence = round(k / 43 * (1 - k / 43), 3), row.names = NULL)
  }))
  write.csv(tab, file.path(path_results, "detection_subsampling.csv"), row.names = FALSE)
  print(tab, row.names = FALSE)

  # Figure 3 ------------------------------------------------------------------
  # Shaded area: AUC values not distinguishable from chance (below the 95th
  # percentile of the permutation null for each number of detections).
  # Small points: thinned Pacific white-sided dolphin data sets; line: their
  # medians (observed value at 10); numbers: thinned data sets above the null
  # 95th percentile. Humpback whale and Risso's dolphin are compared with the
  # thinned data sets in the text, against their own permutation nulls.
  suppressPackageStartupMessages(library(ggplot2))
  sp_lab <- c("Pacific white-sided dolphin", "Humpback whale", "Risso's dolphin")
  cols <- setNames(c("#2a78d6", "#eb6834", "#1baf7a"), sp_lab)
  set.seed(1)
  pts <- sub[sub$k < 10, ]; pts$x <- pts$k - 0.22 + runif(nrow(pts), -0.12, 0.12)
  med <- data.frame(detections = tab$detections, auc = tab$auc_median,
                    species = factor(sp_lab[1], levels = sp_lab))
  frac <- tab[tab$detections < 10, ]
  frac$lab <- paste0(round(frac$prop_above_null95 * frac$n_datasets), "/", frac$n_datasets)
  y_lo <- 0.4
  f3 <- ggplot() +
    geom_ribbon(data = tab, aes(detections, ymin = y_lo, ymax = null_upper95), fill = "grey90") +
    geom_line(data = tab, aes(detections, null_upper95), colour = "grey55", linewidth = 0.35, linetype = "22") +
    geom_point(data = pts, aes(x, auc), colour = cols[1], alpha = 0.5, size = 1.3, stroke = 0) +
    geom_line(data = med, aes(detections, auc, colour = species), linewidth = 0.8) +
    geom_point(data = med, aes(detections, auc, colour = species), size = 2.3) +
    geom_text(data = frac, aes(detections, 0.425, label = lab), size = 2.4, colour = "grey25", family = font_family) +
    annotate("text", x = 10, y = 0.885, label = "Pacific white-sided\ndolphin", colour = cols[1], size = 2.5,
             hjust = 0.8, lineheight = 0.9, family = font_family) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = c(4, 6, 8, 10), limits = c(3.5, 10.4)) +
    scale_y_continuous(limits = c(y_lo, 1.02), breaks = seq(0.4, 1, 0.1), expand = c(0, 0)) +
    labs(x = "Stations with detection", y = "Cross-validated AUC (nested)") +
    theme_classic(base_size = 9, base_family = font_family) +
    theme(legend.position = "none")
  ggsave(file.path(path_results, "fig3_detection_subsampling.png"), f3, width = 110, height = 85,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(path_results, "fig3_detection_subsampling.pdf"), f3, width = 110, height = 85,
         units = "mm", bg = "white", device = if (capabilities("cairo")) cairo_pdf else "pdf")
}
