###############################################################################
# map_style.R
# Map window, colours, place labels and the smoothed bathymetry shared by
# Figure 1 (09), Figure 2 (04, 05, 14), so all maps match.
###############################################################################

map_xlim <- c(-126.75, -123.70)
map_ylim <- c(46.20, 48.68)

land_col   <- "#EDEAE3"   # land fill
coast_col  <- "#7D776B"   # coastline
bound_col  <- "#A8A196"   # state/province boundaries
sea_col    <- "#F3F5F7"   # sea (continental shelf tone of Figure 1)
iso_col    <- "#2F3B2F"   # 200 m isobath
label_col  <- "#6B655A"   # land labels
ocean_lab  <- "#7F96AD"   # sea labels
frame_col  <- "#333333"   # panel border

# Focal species colours (Figures 1 and 3)
species_col <- c(pwsd = "#2a78d6", mn = "#eb6834", gg = "#1baf7a")

# Bathymetry resampled to a finer grid and smoothed, so zone edges and the
# 200 m isobath follow the shelf break rather than the 0.083 degree cells
smoothed_bathy <- function(path = file.path(path_predictors, "bathy.tif")) {
  b <- terra::crop(terra::rast(path), terra::ext(map_xlim[1] - 0.3, map_xlim[2] + 0.3,
                                                 map_ylim[1] - 0.3, map_ylim[2] + 0.3))
  b <- terra::disagg(b, 6, method = "bilinear")
  terra::focal(b, w = 15, fun = mean, na.policy = "omit", na.rm = TRUE)
}
isobath_200 <- function(b = smoothed_bathy()) {
  iso <- sf::st_as_sf(terra::as.contour(b, levels = -200))
  sf::st_crs(iso) <- 4326
  iso
}

degree_lon <- function(x) sprintf("%.1f\u00b0W", abs(x))
degree_lat <- function(y) sprintf("%.1f\u00b0N", y)
