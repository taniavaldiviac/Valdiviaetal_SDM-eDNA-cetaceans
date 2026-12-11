###############################################################################
# 10_detection_structure.R
# Figure 4: how detections were distributed within stations, without any
# model. (a) Stations with a detection, by the water sample(s) that were
# positive (surface only, 50 m only, both). (b) Positive water samples, by the
# number of positive PCR replicates.
#
# Output: results/figS_detection_structure.png (+ .pdf)
###############################################################################

source("R/00_setup.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ragg) })
source("R/occupancy_functions.R")
labs_sp <- sapply(species_models, `[[`, "label")
sp_cols <- setNames(c("#2a78d6", "#eb6834", "#1baf7a"), names(labs_sp))
# (a) stations with detection by depth pattern
pat <- do.call(rbind, lapply(names(labs_sp), function(code) {
  d <- reps[reps$species == code, ]
  pos <- tapply(d$y > 0, list(d$station, d$depth50), any)
  pos[is.na(pos)] <- FALSE
  s0 <- pos[, "0"]; s50 <- pos[, "1"]
  data.frame(code = code, pattern = c("Surface only", "50 m only", "Both depths"),
             n = c(sum(s0 & !s50), sum(!s0 & s50), sum(s0 & s50)))
}))
pat$species <- factor(labs_sp[pat$code], levels = rev(labs_sp))
pat$pattern <- factor(pat$pattern, levels = c("Surface only", "Both depths", "50 m only"))
pat_cols <- c("Surface only" = "#8FB8DE", "Both depths" = "#5E6B78", "50 m only" = "#1F3A5F")
tot <- aggregate(n ~ species, pat, sum)
ga <- ggplot(pat, aes(n, species, fill = pattern)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.5, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(n > 0, n, "")), position = position_stack(vjust = 0.5, reverse = TRUE),
            colour = ifelse(pat$pattern == "Surface only", "grey10", "white"), size = 2.6, family = font_family) +
  geom_text(data = tot, aes(n + 0.25, species, label = paste0("n = ", n)), inherit.aes = FALSE,
            hjust = 0, size = 2.4, colour = "grey30", family = font_family) +
  scale_fill_manual(values = pat_cols, name = NULL) +
  scale_x_continuous(limits = c(0, 12), breaks = seq(0, 10, 2), expand = c(0, 0)) +
  labs(x = "Stations with detection", y = NULL, title = "(a)") +
  theme_classic(base_size = 8, base_family = font_family) +
  theme(plot.title = element_text(face = "bold", size = 10), legend.position = "bottom", legend.justification = "left",
        legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7),
        axis.line = element_line(colour = "grey50", linewidth = 0.3), axis.ticks = element_line(colour = "grey50", linewidth = 0.3),
        axis.text.y = element_text(size = 8, colour = "grey15"))
# (b) positive water samples by number of positive PCR replicates
pos <- reps[reps$y > 0, ]
pos$cls <- cut(pos$y, c(0, 1, 2, Inf), labels = c("1 replicate", "2 replicates", "3 or more"))
rb <- as.data.frame(table(code = pos$species, cls = pos$cls)); names(rb)[3] <- "n"
rb$species <- factor(labs_sp[as.character(rb$code)], levels = rev(labs_sp))
rb_cols <- c("1 replicate" = "#F2C6A0", "2 replicates" = "#D9824A", "3 or more" = "#8C3B12")
totb <- aggregate(n ~ species, rb, sum)
gb <- ggplot(rb, aes(n, species, fill = cls)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.5, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(n > 0, n, "")), position = position_stack(vjust = 0.5, reverse = TRUE),
            colour = ifelse(rb$cls == "1 replicate", "grey10", "white"), size = 2.6, family = font_family) +
  geom_text(data = totb, aes(n + 0.25, species, label = paste0("n = ", n)), inherit.aes = FALSE,
            hjust = 0, size = 2.4, colour = "grey30", family = font_family) +
  scale_fill_manual(values = rb_cols, name = "Positive PCR replicates per sample", guide = guide_legend(title.position = "top")) +
  scale_x_continuous(limits = c(0, 12), breaks = seq(0, 10, 2), expand = c(0, 0)) +
  labs(x = "Positive water samples", y = NULL, title = "(b)") +
  theme_classic(base_size = 8, base_family = font_family) +
  theme(plot.title = element_text(face = "bold", size = 10), legend.position = "bottom", legend.justification = "left",
        legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7), legend.title = element_text(size = 7),
        axis.line = element_line(colour = "grey50", linewidth = 0.3), axis.ticks = element_line(colour = "grey50", linewidth = 0.3),
        axis.text.y = element_blank(), axis.ticks.y = element_blank())
ga <- ga + scale_fill_manual(values = pat_cols, name = "Detected at", guide = guide_legend(title.position = "top")) + theme(legend.title = element_text(size = 7))
fig <- ga + gb + plot_layout(widths = c(1, 1))
ggsave(file.path(path_results, "figS_detection_structure.png"), fig, device = ragg::agg_png,
       width = 174, height = 68, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(path_results, "figS_detection_structure.pdf"), fig, width = 174, height = 68, units = "mm",
       bg = "white", device = if (capabilities("cairo")) cairo_pdf else "pdf")
