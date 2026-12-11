###############################################################################
# 17_haplotypes.R
# Appendix S2: haplotype composition of cetacean detections.
# Tests whether the Pacific white-sided dolphin detections, nine of which came
# from the ship's seawater intake, could derive from a single DNA source
# carried through the intake. The control-region ASVs retained by DADA2 are
# treated as putative maternal haplotypes and compared among stations, PCR
# replicates and collection methods, with stations ordered by sampling order.
# Humpback whale and Risso's dolphin are tabulated as a positive control
# (haplotypes shared between neighbouring stations).
#
# Haplotypes are labelled H1, H2, ... within each species by decreasing total
# reads. Pairwise differences are substitutions between ASVs of equal length;
# ASVs of different length (indels) are not compared. ASVs below 1% of the
# reads of a library and one substitution from the dominant ASV of that
# library are flagged as probable PCR or sequencing errors.
#
# GenBank: each Pacific white-sided dolphin ASV was queried with megablast
# against the nucleotide collection restricted to the species (web BLAST,
# 3 December 2026, RID H3JYPEUN014); the matches are read from
# data/raw/pwsd_genbank_matches.csv and joined by haplotype label, after
# checking that the labels below reproduce the read totals of that run.
#
# Input : data/raw/asv/30[678]_DL_ASV_table.csv (reads per ASV hash and library)
#         data/raw/asv/30[678]_DL_taxonomy_output.csv (hash, sequence, taxonomy)
#         data/raw/30[678]taxon_table.csv, data/raw/sample_metadata.csv,
#         data/raw/station_sampling_order.csv, data/raw/pwsd_genbank_matches.csv
# Output: results/tableS12a_pwsd_haplotypes.csv, results/tableS12b_pwsd_stations.csv,
#         results/haplotype_library_composition.csv (all three species),
#         results/haplotype_neighbour_pairs.csv,
#         results/figS8_haplotypes.png (+ .pdf)
###############################################################################

source("R/00_setup.R")
suppressPackageStartupMessages({ library(sf); library(ggplot2); library(patchwork) })
sf_use_s2(FALSE)

runs  <- c("306", "307", "308")
latin <- c("Lagenorhynchus obliquidens" = "pwsd", "Megaptera novaeangliae" = "mn",
           "Grampus griseus" = "gg")

# ---------------------------------------------------------------------------
# ASV reads per library for the three focal species
# ---------------------------------------------------------------------------
asv <- do.call(rbind, lapply(runs, function(r) {
  a  <- read.csv(sprintf("data/raw/asv/%s_DL_ASV_table.csv", r))
  tx <- read.csv(sprintf("data/raw/asv/%s_DL_taxonomy_output.csv", r))
  a$library <- sub("_S[0-9]+$", "", a$Sample_name)
  a <- merge(a, tx[, c("Hash", "Sequence", "Species")], by = "Hash")
  a <- a[a$Species %in% names(latin), ]
  # keep the libraries retained by the QAQC pipeline (columns of the taxon table)
  tt <- read.csv(sprintf("data/raw/%staxon_table.csv", r), check.names = FALSE)
  a <- a[a$library %in% names(tt), ]
  # the ASV table must reproduce the taxon table, species by library
  agg <- aggregate(nReads ~ Species + library, a, sum)
  for (i in seq_len(nrow(agg)))
    stopifnot(tt[tt$Species == agg$Species[i], agg$library[i]] == agg$nReads[i])
  data.frame(run = r, library = a$library, species = unname(latin[a$Species]),
             seq = a$Sequence, reads = a$nReads)
}))
asv <- asv[asv$reads > 0, ]

meta  <- read.csv("data/raw/sample_metadata.csv")
order <- read.csv("data/raw/station_sampling_order.csv")
asv$extract_id <- sub("^DL-", "", sub("-[0-9]+$", "", asv$library))
asv <- merge(asv, meta[, c("extract_id", "station", "niskin")], by = "extract_id")
asv$collection <- ifelse(asv$niskin == "sfc", "intake", "CTD 50 m")
asv <- merge(asv, order[, c("station", "sampling_order")], by = "station")

# haplotype labels within species, by decreasing total reads
lab <- do.call(rbind, lapply(split(asv, asv$species), function(d) {
  tot <- sort(tapply(d$reads, d$seq, sum), decreasing = TRUE)
  data.frame(species = d$species[1], seq = names(tot), hap = paste0("H", seq_along(tot)),
             total = as.numeric(tot))
}))
asv <- merge(asv, lab[, c("species", "seq", "hap")], by = c("species", "seq"))

nsub <- function(a, b) if (nchar(a) != nchar(b)) NA else
  sum(strsplit(a, "")[[1]] != strsplit(b, "")[[1]])

# ---------------------------------------------------------------------------
# Composition of each library; probable errors
# ---------------------------------------------------------------------------
comp <- do.call(rbind, lapply(split(asv, asv$library), function(d) {
  d <- d[order(-d$reads), ]
  d$share <- d$reads / sum(d$reads)
  d$diff_to_lib_dominant <- sapply(d$seq, nsub, b = d$seq[1])
  d
}))
comp$probable_error <- comp$share < 0.01 & comp$diff_to_lib_dominant %in% 1
write.csv(comp[order(comp$species, comp$sampling_order, comp$library, -comp$reads),
               c("species", "library", "run", "station", "sampling_order", "collection",
                 "hap", "reads", "share", "diff_to_lib_dominant", "probable_error")],
          file.path(path_results, "haplotype_library_composition.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# Table S11a: Pacific white-sided dolphin ASVs
# ---------------------------------------------------------------------------
pw  <- asv[asv$species == "pwsd", ]
hp  <- lab[lab$species == "pwsd", ]
gb  <- read.csv("data/raw/pwsd_genbank_matches.csv")
stopifnot(setequal(gb$haplotype, hp$hap))
s12a <- do.call(rbind, lapply(seq_len(nrow(hp)), function(i) {
  d <- pw[pw$hap == hp$hap[i], ]
  dd <- sapply(hp$seq[-i], nsub, b = hp$seq[i])
  st <- unique(d[order(d$sampling_order), "station"])
  data.frame(Haplotype = hp$hap[i], Length_bp = nchar(hp$seq[i]),
             Total_reads = sum(d$reads), Max_reads_one_library = max(d$reads),
             Positive_libraries = length(unique(d$library)),
             Stations = paste(st, collapse = ", "),
             Collection = paste(unique(d$collection[order(d$sampling_order)]), collapse = ", "),
             Runs = paste(sort(unique(d$run)), collapse = ", "),
             Min_substitutions_to_other_ASV = if (all(is.na(dd))) "indel" else min(dd, na.rm = TRUE),
             GenBank_exact_match_351bp = {
               g <- gb[gb$haplotype == hp$hap[i], ]
               if (g$genbank_exact_match_351bp == "none")
                 sprintf("none (best %s%%)", g$best_identity_pct) else g$genbank_exact_match_351bp
             })
}))
write.csv(s12a, file.path(path_results, "tableS12a_pwsd_haplotypes.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# Table S11b: composition of each station with Pacific white-sided dolphin
# ---------------------------------------------------------------------------
s12b <- do.call(rbind, lapply(split(pw, pw$station), function(d) {
  h <- sort(tapply(d$reads, d$hap, sum), decreasing = TRUE)
  data.frame(Station = d$station[1], Sampling_order = d$sampling_order[1],
             Collection = paste(unique(d$collection), collapse = ", "),
             Positive_PCR_libraries = length(unique(d$library)), Reads = sum(d$reads),
             Dominant_haplotype = names(h)[1], Dominant_share = round(h[[1]] / sum(h), 3),
             Haplotypes_reads = paste(sprintf("%s(%d)", names(h), h), collapse = ";"))
}))
s12b <- s12b[order(s12b$Sampling_order), ]
write.csv(s12b, file.path(path_results, "tableS12b_pwsd_stations.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# Positive stations sampled within two positions of each other: shared haplotypes
# ---------------------------------------------------------------------------
pairs <- do.call(rbind, lapply(names(latin), function(sp) {
  d <- asv[asv$species == latin[[sp]], ]
  so <- unique(d[, c("station", "sampling_order")]); so <- so[order(so$sampling_order), ]
  out <- NULL
  for (i in seq_len(nrow(so))) for (j in seq_len(nrow(so))) {
    if (j <= i || so$sampling_order[j] - so$sampling_order[i] > 2) next
    hi <- unique(d$hap[d$station == so$station[i]]); hj <- unique(d$hap[d$station == so$station[j]])
    out <- rbind(out, data.frame(species = latin[[sp]], station_1 = so$station[i],
                                 station_2 = so$station[j],
                                 positions_apart = so$sampling_order[j] - so$sampling_order[i],
                                 shared = paste(intersect(hi, hj), collapse = ";")))
  }
  out
}))
write.csv(pairs, file.path(path_results, "haplotype_neighbour_pairs.csv"), row.names = FALSE)

# values reported in the manuscript and Appendix S2
stopifnot(nrow(hp) == 14, nrow(s12b) == 10, length(unique(s12b$Dominant_haplotype)) == 10,
          all(pairs$shared[pairs$species == "pwsd"] == ""),
          sum(pairs$species == "pwsd") == 7,
          round(min(s12b$Dominant_share), 2) == 0.78)
cat(sprintf("Pacific white-sided dolphin: %d ASVs, %d stations, %d distinct dominant haplotypes\n",
            nrow(hp), nrow(s12b), length(unique(s12b$Dominant_haplotype))))

# ---------------------------------------------------------------------------
# Figure S5
# ---------------------------------------------------------------------------
st   <- read.csv(path_stations)
land <- st_read("data/basemap/land_10m.geojson", quiet = TRUE)
th <- theme_bw(base_family = font_family, base_size = 8) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 9))
pos <- merge(st, s12b, by.x = "station", by.y = "Station")
# label: dominant haplotype, plus any other haplotype with >= 10% of station reads
pos$label <- sapply(pos$station, function(s) {
  d <- pw[pw$station == s, ]; h <- sort(tapply(d$reads, d$hap, sum), decreasing = TRUE)
  paste(names(h)[h / sum(h) >= 0.1], collapse = "+")
})
# where two positive stations lie close on the same transect, the western label goes below
pos$below <- sapply(seq_len(nrow(pos)), function(i)
  any(abs(pos$lat[-i] - pos$lat[i]) < 0.05 & pos$lon[-i] > pos$lon[i] &
      pos$lon[-i] - pos$lon[i] < 0.4))
pa <- ggplot() +
  geom_sf(data = land, fill = "grey90", colour = "grey70", linewidth = 0.2) +
  geom_point(data = st, aes(lon, lat), shape = 21, fill = "white", colour = "grey50", size = 1) +
  geom_point(data = pos, aes(lon, lat), colour = "#2a78d6", size = 1.8) +
  geom_text(data = pos[!pos$below, ], aes(lon, lat, label = label), size = 2.3, vjust = -0.9,
            family = font_family) +
  geom_text(data = pos[pos$below, ], aes(lon, lat, label = label), size = 2.3, vjust = 1.9,
            family = font_family) +
  scale_x_continuous(breaks = c(-126.5, -125.5, -124.5)) +
  coord_sf(xlim = range(st$lon) + c(-0.15, 0.3), ylim = range(st$lat) + c(-0.12, 0.15),
           expand = FALSE) +
  labs(x = NULL, y = NULL, title = "a  Dominant dolphin haplotype") + th

bubble <- function(code, title) {
  d <- asv[asv$species == code, ]
  s <- aggregate(reads ~ station + sampling_order + hap, d, sum)
  s$share <- s$reads / ave(s$reads, s$station, FUN = sum)
  col <- tapply(d$collection, d$station, function(x)
    paste(sort(unique(ifelse(x == "intake", "I", "C"))), collapse = "+"))
  s$ylab <- sprintf("%s [%d] %s", s$station, s$sampling_order, col[s$station])
  s$ylab <- factor(s$ylab, levels = rev(unique(s$ylab[order(s$sampling_order)])))
  s$hap <- factor(s$hap, levels = paste0("H", 1:30))
  ggplot(s, aes(hap, ylab, size = share)) + geom_point(colour = "#2a78d6") +
    scale_size_area(max_size = 4, limits = c(0, 1), breaks = c(0.1, 0.5, 1),
                    labels = c("10%", "50%", "100%"), name = "Share of station reads") +
    scale_x_discrete(drop = TRUE) +
    labs(x = "Haplotype (ASV)", y = NULL,
         title = sprintf("%s  %s\n(%d ASVs, %d stations)", substr(title, 1, 1), substring(title, 3),
                         length(unique(d$hap)), length(unique(d$station)))) +
    th + theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
}
pb <- bubble("pwsd", "b Pacific white-sided dolphin")
pc <- bubble("mn",   "c Humpback whale")
pd <- bubble("gg",   "d Risso’s dolphin")
fig <- ((pa | pb) + plot_layout(widths = c(1, 1.3))) / ((pc | pd) + plot_layout(widths = c(1.4, 1))) +
  plot_layout(guides = "collect") +
  plot_annotation(caption = paste("Station labels: station [sampling order] and collection",
                                  "method (I, seawater intake at the surface; C, CTD rosette at 50 m)."))
ggsave(file.path(path_results, "figS8_haplotypes.png"), fig, width = 180, height = 170,
       units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
ggsave(file.path(path_results, "figS8_haplotypes.pdf"), fig, width = 180, height = 170,
       units = "mm", bg = "white",
       device = if (capabilities("cairo")) cairo_pdf else "pdf")
