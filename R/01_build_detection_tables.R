###############################################################################
# 01_build_detection_tables.R
# Builds every table used by the analysis from the raw inputs:
#   * taxon tables of the three MiSeq runs (reads per species and library,
#     output of the metabarcoding QAQC pipeline)
#   * sample metadata (one row per extract x dilution)
#   * predictor rasters
#
# Sequencing design. Each extract x dilution was sequenced once in each of the
# three runs: run 306 = PCR replicate 1, run 307 = replicate 2, run 308 =
# replicate 3. Run 308 also holds two additional replicates (4 and 5) of four
# 50 m samples (listed in `extra_reps` below, from the run 308 sample sheet).
# Libraries that produced no target reads after filtering are absent from the
# taxon tables, so a sequenced library missing from a table has 0 reads.
#
# Input : data/raw/306taxon_table.csv, 307taxon_table.csv, 308taxon_table.csv
#         data/raw/sample_metadata.csv
#         data/predictors/*.tif
# Output: data/derived/pcr_replicates_all_taxa.csv  reads per PCR replicate,
#                                                   all cetacean taxa
#         data/derived/pcr_replicates_focal.csv     same, focal species (used
#                                                   by the occupancy model)
#         data/derived/station_data.csv             one row per station:
#                                                   coordinates, predictors,
#                                                   presence of focal species
#         results/table1_detections_all_taxa.csv (Table 1)
###############################################################################

source("R/00_setup.R")
suppressPackageStartupMessages(library(terra))

meta <- read.csv("data/raw/sample_metadata.csv", stringsAsFactors = FALSE)
meta$sample_row <- seq_len(nrow(meta))

# ---------------------------------------------------------------------------
# 1. Taxon tables -> long table of reads per library
# ---------------------------------------------------------------------------
non_target <- c("Sus scrofa", "Bos taurus")   # domestic mammals, not modelled
read_taxon_table <- function(f) {
  t <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  t <- t[, names(t) != ""]                    # drop the row-number column
  t <- t[!is.na(t$Species) & !(t$Species %in% non_target), ]
  libs <- setdiff(names(t), "Species")
  data.frame(species = rep(t$Species, times = length(libs)),
             library = rep(libs, each = nrow(t)),
             reads   = unlist(t[libs], use.names = FALSE),
             stringsAsFactors = FALSE)
}
tt <- do.call(rbind, lapply(sprintf("data/raw/%staxon_table.csv", c(306, 307, 308)),
                            read_taxon_table))
tt <- tt[!grepl("positive-control|NTC", tt$library), ]
tt$extract_id <- sub("^DL-", "", sub("-[0-9]+$", "", tt$library))
tt$replicate  <- as.integer(sub(".*-", "", tt$library))
stopifnot(all(tt$extract_id %in% meta$extract_id), !anyDuplicated(tt[, c("species", "library")]))

taxa <- sort(unique(tt$species))
extra_reps <- c("52193-1525-d1", "52193-1733-d1", "52193-1816-d1", "52193-1904-d1")
stopifnot(setequal(unique(tt$extract_id[tt$replicate > 3]), extra_reps))

# ---------------------------------------------------------------------------
# 2. Reads per PCR replicate (r1-r5) for every extract x dilution and taxon
#    0  = library sequenced, no reads; NA = replicate not sequenced
# ---------------------------------------------------------------------------
reps <- expand.grid(sample_row = meta$sample_row, species = taxa, stringsAsFactors = FALSE)
reps <- reps[order(reps$sample_row, match(reps$species, taxa)), ]
reps <- cbind(meta[reps$sample_row, c("sample_row", "extract_id", "station")],
              depth_m = meta$depth_class[reps$sample_row], species = reps$species)
reps$n_reps <- ifelse(reps$extract_id %in% extra_reps, 5L, 3L)
key <- paste(tt$extract_id, tt$species, tt$replicate)
for (r in 1:5) {
  v <- tt$reads[match(paste(reps$extract_id, reps$species, r), key)]
  v[is.na(v)] <- 0
  v[r > reps$n_reps] <- NA
  reps[[paste0("r", r)]] <- v
}
rownames(reps) <- NULL
dir.create("data/derived", showWarnings = FALSE)
write.csv(reps, "data/derived/pcr_replicates_all_taxa.csv", row.names = FALSE)

codes <- setNames(names(species_models), sapply(species_models, `[[`, "latin"))
focal <- reps[reps$species %in% names(codes), ]
focal$species <- unname(codes[focal$species])
focal <- focal[order(focal$sample_row, match(focal$species, names(species_models))),
               c("sample_row", "station", "depth_m", "species", "n_reps", paste0("r", 1:5))]
rownames(focal) <- NULL
write.csv(focal, path_replicates, row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Station table: coordinates, predictors and presence (>= 1 read in any
#    PCR replicate of either water sample)
# ---------------------------------------------------------------------------
st <- meta[!duplicated(meta$station), c("station", "lat", "lon")]
pred <- c(bathy = "bathy.tif", slope = "slope.tif", dist_shore = "dist_shore.tif",
          sst = "SWT.tif")
pts <- vect(st[, c("lon", "lat")], geom = c("lon", "lat"), crs = "EPSG:4326")
for (v in names(pred)) {
  r <- rast(file.path(path_predictors, pred[[v]]))[[1]]   # SWT.tif: surface layer
  st[[v]] <- extract(r, pts, ID = FALSE)[[1]]
}
stopifnot(!anyNA(st[, names(pred)]))
pos_any <- function(x) any(x[!is.na(x)] > 0)
reps$pos <- apply(reps[, paste0("r", 1:5)], 1, pos_any)
pres <- tapply(reps$pos, list(reps$station, reps$species), any)
for (code in names(species_models)) {
  st[[code]] <- as.integer(pres[st$station, species_models[[code]]$latin])
}
st <- st[order(st$lat, st$lon), ]
write.csv(st, path_stations, row.names = FALSE)

# Table 1: stations with detection, all cetacean taxa
tab1 <- data.frame(species = colnames(pres), stations_positive = colSums(pres))
tab1 <- tab1[order(-tab1$stations_positive, tab1$species), ]
tab1$percent_of_stations <- round(100 * tab1$stations_positive / nrow(st), 1)
write.csv(tab1, file.path(path_results, "table1_detections_all_taxa.csv"), row.names = FALSE)

cat("\nStations:", nrow(st), " water samples:", nrow(unique(meta[, c("station", "depth_class")])),
    " libraries with reads:", length(unique(tt$library)), "\n")
print(tab1, row.names = FALSE)
