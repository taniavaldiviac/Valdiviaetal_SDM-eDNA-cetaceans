###############################################################################
# 04_prediction_maps.R
# Predicted eDNA presence probability of each focal species over the
# Washington coast mask (best GAM, fitted to all stations), with the 200 m
# isobath, sampling stations and cells where predictions extrapolate beyond
# the covariate range sampled by the survey. Defines the map style and
# base_map() used by 05 and 14 (Figure 2 and maps not shown in the manuscript). Panel subtitles
# report the nested cross-validated AUC and permutation p value (11).
#
# Output: results/not_in_paper/figS_prediction_uncertainty.png (confidence intervals; not shown in the manuscript)
#         results/prediction_grid.csv
###############################################################################

source("R/00_setup.R")
suppressPackageStartupMessages({
  library(terra); library(sf); library(ggplot2); library(patchwork)
})
sf_use_s2(FALSE)
source("R/utils/map_style.R")

stations <- read.csv(path_stations)
models   <- readRDS(file.path(path_results, "fitted_models.rds"))

# ---------------------------------------------------------------------------
# Environmental grid (0.083 deg, August 2019), masked to the WA coast
# ---------------------------------------------------------------------------
env <- c(rast(file.path(path_predictors, "bathy.tif")),
         rast(file.path(path_predictors, "dist_shore.tif")),
         rast(file.path(path_predictors, "slope.tif")),
         rast(file.path(path_predictors, "SWT.tif"))[[1]])
names(env) <- c("bathy", "dist_shore", "slope", "sst")

mask_poly <- st_read(file.path(path_predictors, "Mask_WA_Coast_short_B.geojson"),
                     quiet = TRUE)
st_crs(mask_poly) <- 4326

view_ext <- ext(-126.9, -123.3, 46.15, 48.85)      # map window
env_v    <- crop(env, view_ext)
lonlat   <- crds(env_v, na.rm = FALSE)
env_v$lon <- env_v$lat <- env_v[[1]]
values(env_v$lon) <- lonlat[, 1]; values(env_v$lat) <- lonlat[, 2]
env_m <- mask(env_v, vect(mask_poly))

grid <- as.data.frame(env_m, xy = TRUE, na.rm = TRUE)

# Basemap: Natural Earth 1:10m land and state/province boundaries
# (cropped once with R/prepare_basemap.R)
land  <- st_read("data/basemap/land_10m.geojson", quiet = TRUE)
bound <- st_read("data/basemap/boundaries_10m.geojson", quiet = TRUE)
place_labels <- data.frame(            # same positions as Figure 1
  x = c(-123.93, -124.32, -126.42),
  y = c(47.42, 48.62, 46.40),
  label = c("Washington", "Vancouver Island", "Pacific\nOcean"),
  face = c("plain", "plain", "italic"))

isobath <- isobath_200()   # smoothed, as in Figure 1

# ---------------------------------------------------------------------------
# Predictions, uncertainty and extrapolation flags
# ---------------------------------------------------------------------------
perm_file <- file.path(path_results, "nested_permutation_test.csv")   # nested CV (11_nested_cv.R)
perm <- if (file.exists(perm_file)) read.csv(perm_file) else NULL

pred_long <- list()
for (code in names(species_models)) {
  spec <- species_models[[code]]
  m  <- models[[code]]$original
  pr <- predict(m, newdata = grid, type = "link", se.fit = TRUE)
  rng <- sapply(spec$terms, function(v) range(stations[[v]]))
  outside <- Reduce(`|`, lapply(spec$terms, function(v)
    grid[[v]] < rng[1, v] | grid[[v]] > rng[2, v]))
  pred_long[[code]] <- data.frame(
    species = spec$label, code = code, x = grid$x, y = grid$y,
    prob = plogis(pr$fit),
    ci_width = plogis(pr$fit + 1.96 * pr$se.fit) - plogis(pr$fit - 1.96 * pr$se.fit),
    extrapolation = outside)
}
pred_long <- do.call(rbind, pred_long)
write.csv(pred_long, file.path(path_results, "prediction_grid.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
seq_orange <- c("#FFF5EB", "#FDD9B4", "#FDB07A", "#F98A4B", "#E6622B", "#BF3F17", "#7F2704")
seq_grey <- c("#F7F7F7", "#D4D4D4", "#A3A3A3", "#6E6E6E", "#3D3D3D")
cell     <- res(env_v)[2] * 1.01   # tile size (grid spacing has float noise)

subtitle_for <- function(code) {
  lab <- species_models[[code]]$label
  n   <- sum(stations[[code]])
  if (is.null(perm)) return(sprintf("n = %d detections", n))
  r <- perm[perm$species == lab, ]
  sprintf("n = %d detections\nCV AUC = %.2f, p = %.2f%s", n, r$observed_auc, r$p_value,
          if (r$p_value > 0.05) " (exploratory)" else "")
}

base_map <- function(d, fill_var, palette, limits, legend_title, code,
                     ocean_label = TRUE) {
  lab_plain  <- place_labels[place_labels$face == "plain", ]
  lab_italic <- if (ocean_label) place_labels[place_labels$face == "italic", ] else place_labels[0, ]
  st <- stations; st$detected <- factor(ifelse(st[[code]] == 1, "Detected", "Not detected"),
                                        levels = c("Detected", "Not detected"))
  ggplot() +
    geom_tile(data = d, aes(x, y, fill = .data[[fill_var]]), width = cell, height = cell) +
    geom_point(data = d[d$extrapolation, ], aes(x, y), size = 0.25,
               colour = "white", alpha = 0.9) +
    geom_sf(data = isobath, colour = iso_col, linewidth = 0.45, linetype = "22") +
    geom_sf(data = land, fill = land_col, colour = coast_col, linewidth = 0.25) +
    geom_sf(data = bound, colour = bound_col, linewidth = 0.3, linetype = "42") +
    geom_text(data = lab_plain[lab_plain$label != "Washington", ], aes(x, y, label = label),
              size = 1.75, colour = label_col, lineheight = 0.85, fontface = "plain", family = font_family) +
    # narrow land strip in these panels: Washington label set vertically
    annotate("text", x = -123.90, y = 47.45, label = "Washington", angle = 90,
             size = 1.85, colour = label_col, family = font_family) +
    geom_text(data = lab_italic, aes(x, y, label = label),
              size = 2, colour = ocean_lab, lineheight = 0.85, fontface = "italic", family = font_family) +
    geom_point(data = st[st$detected == "Not detected", ], aes(lon, lat, shape = detected),
               size = 1.55, stroke = 0.45, colour = "#1F1F1F", fill = "white") +
    geom_point(data = st[st$detected == "Detected", ], aes(lon, lat, shape = detected),
               size = 1.55, stroke = 0.45, colour = "#1F1F1F", fill = "#1F1F1F") +
    scale_fill_gradientn(colours = palette, limits = limits, name = legend_title,
                         guide = guide_colourbar(barwidth = unit(45, "mm"),
                                                 barheight = unit(3, "mm"),
                                                 title.vjust = 0.9, order = 1)) +
    scale_shape_manual(values = c("Detected" = 21, "Not detected" = 21),
                       name = "eDNA station", drop = FALSE,
                       guide = guide_legend(order = 2, override.aes = list(
                         fill = c("#1F1F1F", "white"), size = 2))) +
    coord_sf(xlim = map_xlim, ylim = map_ylim, expand = FALSE) +
    scale_x_continuous(breaks = c(-126, -125, -124), labels = degree_lon) +
    scale_y_continuous(breaks = c(46.5, 47, 47.5, 48, 48.5), labels = degree_lat) +
    labs(title = species_models[[code]]$label, subtitle = subtitle_for(code),
         x = NULL, y = NULL) +
    theme_bw(base_size = 9, base_family = font_family) +
    theme(panel.grid = element_line(colour = "white", linewidth = 0.15),
          panel.background = element_rect(fill = sea_col),
          panel.border = element_rect(colour = frame_col, linewidth = 0.5),
          axis.text = element_text(colour = frame_col, size = 7),
          plot.title = element_text(face = "bold", size = 9.5, colour = "black"),
          plot.subtitle = element_text(size = 7.5, colour = "grey25"),
          legend.title = element_text(size = 8), legend.text = element_text(size = 7.5),
          legend.position = "bottom", legend.box = "horizontal",
          legend.box.spacing = unit(1, "mm"))
}

# Locator inset: western North America with the study area outlined
land_in      <- st_read("data/basemap/land_inset.geojson", quiet = TRUE)
states_in    <- st_read("data/basemap/states_inset.geojson", quiet = TRUE)
countries_in <- st_read("data/basemap/countries_inset.geojson", quiet = TRUE)
study_box <- st_as_sfc(st_bbox(c(xmin = -126.9, ymin = 46.15, xmax = -123.3, ymax = 48.85),
                               crs = st_crs(4326)))
inset <- ggplot() +
  geom_sf(data = land_in, fill = land_col, colour = coast_col, linewidth = 0.15) +
  geom_sf(data = states_in, colour = "#C9C3B8", linewidth = 0.12) +
  geom_sf(data = countries_in, colour = "#8E877B", linewidth = 0.25) +
  geom_sf(data = study_box, fill = NA, colour = "#1F1F1F", linewidth = 0.5) +
  annotate("text", x = c(-118.5, -117.5), y = c(54, 41.5), label = c("Canada", "USA"),
           size = 1.5, colour = "#6B655A", family = font_family) +
  coord_sf(xlim = c(-136, -112), ylim = c(31, 56.5), expand = FALSE) +
  theme_void() +
  theme(panel.background = element_rect(fill = sea_col, colour = NA),
        panel.border = element_rect(fill = NA, colour = "#555555", linewidth = 0.35))

codes <- names(species_models)
# Uncertainty: turbo (high-contrast rainbow; set UNC_PAL=viridis for a
# colour-vision-deficiency-safe alternative). Limits cover the observed range
# of CI widths (0.03 to 0.80).
unc_pal <- switch(Sys.getenv("UNC_PAL", "turbo"),
                  viridis = viridisLite::viridis(9, begin = 0.12),
                  turbo   = viridisLite::turbo(9, begin = 0.08, end = 0.95))
unc <- lapply(seq_along(codes), function(i)
  base_map(pred_long[pred_long$code == codes[i], ], "ci_width", unc_pal,
           c(0, 0.8), "Width of 95% confidence interval", codes[i]) +
    labs(title = sprintf("(%s) %s", letters[i], species_models[[codes[i]]]$label)))
figS <- wrap_plots(unc, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(path_not_in_paper, "figS_prediction_uncertainty.png"), figS,
       width = 190, height = 112, units = "mm", dpi = 400, bg = "white")

cat("Maps written to", normalizePath(path_results), "\n")
