###############################################################################
# prepare_basemap.R  (run once; output is versioned in data/basemap/)
# Crops Natural Earth 1:10m land polygons and state/province boundaries to the
# study window for use as the basemap in 04_prediction_maps.R.
#
# Source: Natural Earth (public domain), https://www.naturalearthdata.com
#   ne_10m_land, ne_10m_admin_1_states_provinces_lines
# Download the shapefiles to a local folder and set `ne_dir` below.
###############################################################################

suppressPackageStartupMessages(library(sf))
sf_use_s2(FALSE)

ne_dir  <- "ne_10m"                       # folder with the Natural Earth files
out_dir <- "data/basemap"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
window  <- st_bbox(c(xmin = -127.5, ymin = 45.5, xmax = -122.0, ymax = 49.5),
                   crs = st_crs(4326))

land <- st_read(file.path(ne_dir, "ne_10m_land.shp"), quiet = TRUE)
land <- st_make_valid(st_crop(st_make_valid(land), window))
st_write(land["geometry"], file.path(out_dir, "land_10m.geojson"),
         delete_dsn = TRUE, quiet = TRUE)

bnd <- st_read(file.path(ne_dir, "ne_10m_admin_1_states_provinces_lines.shp"), quiet = TRUE)
bnd_study <- st_crop(bnd, window)
st_write(bnd_study["geometry"], file.path(out_dir, "boundaries_10m.geojson"),
         delete_dsn = TRUE, quiet = TRUE)

# Locator inset: western North America, simplified to keep files small
inset_window <- st_bbox(c(xmin = -142, ymin = 26, xmax = -108, ymax = 58),
                        crs = st_crs(4326))
land_all <- st_make_valid(st_read(file.path(ne_dir, "ne_10m_land.shp"), quiet = TRUE))
land_in  <- st_simplify(st_make_valid(st_crop(land_all, inset_window)),
                        dTolerance = 0.03, preserveTopology = TRUE)
st_write(land_in["geometry"], file.path(out_dir, "land_inset.geojson"),
         delete_dsn = TRUE, quiet = TRUE)

countries <- st_read(file.path(ne_dir, "ne_10m_admin_0_boundary_lines_land.shp"), quiet = TRUE)
states_in <- st_simplify(st_crop(bnd, inset_window), dTolerance = 0.03)
st_write(st_simplify(st_crop(countries, inset_window), dTolerance = 0.03)["geometry"],
         file.path(out_dir, "countries_inset.geojson"), delete_dsn = TRUE, quiet = TRUE)
st_write(states_in["geometry"], file.path(out_dir, "states_inset.geojson"),
         delete_dsn = TRUE, quiet = TRUE)
