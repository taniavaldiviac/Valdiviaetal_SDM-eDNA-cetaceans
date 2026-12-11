###############################################################################
# 09_figure1_detection_map.R
# Figure 1: cetacean taxa detected by eDNA metabarcoding at each station.
# Each circle is divided into equal sectors, one per taxon detected at the
# station (presence/absence, not read proportions). Background: bathymetric
# zones from the MARSPEC bathymetry, 200 m isobath, Natural Earth coastline.
#
# Input : data/derived/pcr_replicates_all_taxa.csv, data/derived/station_data.csv,
#         data/predictors/bathy.tif, data/basemap/*.geojson
# Output: results/fig1_detection_map.png (+ .pdf)
###############################################################################

source("R/00_setup.R")
suppressPackageStartupMessages({ library(terra); library(sf); library(ggplot2) })
source("R/utils/map_style.R")
sf_use_s2(FALSE)

st   <- read.csv(path_stations)
reps <- read.csv("data/derived/pcr_replicates_all_taxa.csv")
reps$pos <- apply(reps[, paste0("r", 1:5)], 1, function(x) any(x[!is.na(x)] > 0))
det <- unique(reps[reps$pos, c("station", "species")])

# Taxa, common names and colours. The three focal species keep the colours of
# Figure 3; the others were chosen so that taxa detected together at a station
# are distinguishable (checked for normal and colour-deficient vision).
taxa <- data.frame(
  species = c("Lagenorhynchus obliquidens", "Megaptera novaeangliae", "Grampus griseus",
              "Lissodelphis borealis", "Phocoenoides dalli", "Orcinus orca",
              "Balaenoptera physalus", "Berardius bairdii", "Phocoena phocoena"),
  common  = c("Pacific white-sided dolphin", "Humpback whale", "Risso\u2019s dolphin",
              "Northern right whale dolphin", "Dall\u2019s porpoise", "Killer whale",
              "Fin whale", "Baird\u2019s beaked whale", "Harbor porpoise"),
  colour  = c("#2a78d6", "#eb6834", "#1baf7a", "#a64ca6", "#d8c200", "#1f1f1f",
              "#3d3d8f", "#e87ba4", "#6b4226"),
  stringsAsFactors = FALSE)
taxa$n <- sapply(taxa$species, function(s) sum(det$species == s))
stopifnot(setequal(taxa$species, unique(reps$species)))
taxa$label <- sprintf("%s (%d)", taxa$common, taxa$n)

# ---------------------------------------------------------------------------
# Pie sectors in lon/lat; x radius stretched by 1/cos(lat) so circles are round
# ---------------------------------------------------------------------------
r_lat <- 0.032   # circle radius (degrees of latitude)
sector <- function(x0, y0, a0, a1, n = 40, r = r_lat) {
  a <- seq(a0, a1, length.out = n)
  rx <- r / cos(y0 * pi / 180)
  data.frame(x = c(x0, x0 + rx * sin(a), x0), y = c(y0, y0 + r * cos(a), y0))
}
pies <- do.call(rbind, lapply(st$station, function(s) {
  sp <- taxa$species[taxa$species %in% det$species[det$station == s]]
  if (!length(sp)) return(NULL)
  x0 <- st$lon[st$station == s]; y0 <- st$lat[st$station == s]
  k <- length(sp); br <- seq(0, 2 * pi, length.out = k + 1)
  do.call(rbind, lapply(seq_len(k), function(i)
    cbind(sector(x0, y0, br[i], br[i + 1]), station = s, species = sp[i],
          id = paste(s, i))))
}))
seps <- do.call(rbind, lapply(st$station, function(s) {
  k <- sum(det$station == s); if (k < 2) return(NULL)
  x0 <- st$lon[st$station == s]; y0 <- st$lat[st$station == s]
  a <- seq(0, 2 * pi, length.out = k + 1)[-(k + 1)]
  data.frame(x0 = x0, y0 = y0, x1 = x0 + r_lat / cos(y0 * pi / 180) * sin(a), y1 = y0 + r_lat * cos(a))
}))
pies$label <- factor(taxa$label[match(pies$species, taxa$species)], levels = taxa$label)
st$n_taxa <- sapply(st$station, function(s) sum(det$station == s))
circle <- do.call(rbind, lapply(seq_len(nrow(st)), function(i)
  cbind(sector(st$lon[i], st$lat[i], 0, 2 * pi, 80)[-c(1, 82), ], station = st$station[i])))

# ---------------------------------------------------------------------------
# Background: bathymetric zones, 200 m isobath, coastline
# ---------------------------------------------------------------------------
xl <- map_xlim; yl <- map_ylim
b  <- smoothed_bathy()
# smooth zone polygons from isobands of the smoothed depth surface
dg <- as.data.frame(-b, xy = TRUE, na.rm = FALSE)
xs <- sort(unique(dg$x)); ys <- sort(unique(dg$y))
zm <- matrix(dg[[3]], nrow = length(ys), byrow = TRUE)[length(ys):1, ]
brk <- c(-1e4, 200, 500, 2500, 1e5)
bands <- isoband::isobands(xs, ys, zm, brk[-5], brk[-1])
zones <- st_sf(zone = 1:4, geometry = st_sfc(isoband::iso_to_sfg(bands), crs = 4326))
zones <- st_make_valid(zones)
zone_lab <- c("0\u2013200 m (shelf)", "200\u2013500 m (upper slope)",
              "500\u20132500 m (lower slope)", "> 2500 m (rise)")
zones$zone <- factor(zone_lab[zones$zone], levels = zone_lab)
zone_col <- setNames(c("#F3F5F7", "#E2E7EC", "#CDD5DD", "#B6C0CA"), zone_lab)
isobath <- isobath_200(b)
land  <- st_read("data/basemap/land_10m.geojson", quiet = TRUE)
bound <- st_read("data/basemap/boundaries_10m.geojson", quiet = TRUE)

# Legend inside the map, over the empty deep water in the southwest
lx <- -126.70; dy <- 0.056; rx <- function(y) r_lat / cos(y * pi / 180)
y_h1 <- 47.50
y_tax <- y_h1 - 0.075 - dy * (0:(nrow(taxa)))            # 9 taxa + "no detection"
y_h2 <- min(y_tax) - 0.085
y_bat <- y_h2 - 0.075 - dy * (0:4)                        # 4 zones + isobath
leg_box <- data.frame(xmin = lx - 0.05, xmax = -125.68, ymin = min(y_bat) - 0.05, ymax = y_h1 + 0.06)
leg_tax <- data.frame(x = lx + 0.05, y = y_tax, text = c(taxa$label, "No cetacean detected"),
                      col = c(taxa$colour, "white"))
leg_circ <- do.call(rbind, lapply(seq_len(nrow(leg_tax)), function(i)
  cbind(sector(leg_tax$x[i], leg_tax$y[i], 0, 2 * pi, 60, r = 0.022)[-c(1, 62), ], id = i, col = leg_tax$col[i])))
leg_bat <- data.frame(x = lx + 0.05, y = y_bat, text = c(zone_lab, "200 m isobath (shelf break)"),
                      col = c(unname(zone_col), NA))
leg_txt <- rbind(leg_tax[, c("y", "text")], leg_bat[, c("y", "text")])
leg_head <- data.frame(y = c(y_h1, y_h2), text = c("Cetacean eDNA detections", "Bathymetry"))

# Scale bar (50 km) and north arrow, below the legend
km_per_deg <- 111.32 * cos(46.3 * pi / 180)
sb_x0 <- lx; sb_y <- 46.29; sb_len <- 50 / km_per_deg
sb <- data.frame(x = sb_x0 + c(0, sb_len / 2), xend = sb_x0 + c(sb_len / 2, sb_len),
                 fill = c("black", "white"))

# station labels below the circle (above for 77-MT505, between two close stations)
above <- st$station %in% c("77-MT505")
st$lab_y <- ifelse(above, st$lat + r_lat + 0.021, st$lat - r_lat - 0.021)
zones$col <- zone_col[as.character(zones$zone)]
pies$col  <- taxa$colour[match(pies$species, taxa$species)]
txt <- function(...) annotate("text", family = font_family, ...)

fig1 <- ggplot() +
  geom_sf(data = zones, aes(fill = I(col)), colour = NA) +
  geom_sf(data = isobath, colour = "#2F3B2F", linewidth = 0.5, linetype = "22") +
  geom_sf(data = land, fill = "#EDEAE3", colour = "#7D776B", linewidth = 0.3) +
  geom_sf(data = bound, colour = "#A8A196", linewidth = 0.3, linetype = "42") +
  txt(x = -123.93, y = 47.42, label = "Washington", size = 2.9, colour = "#6B655A") +
  txt(x = -124.32, y = 48.62, label = "Vancouver Island", size = 2.6, colour = "#6B655A") +
  txt(x = -126.35, y = 48.0, label = "Pacific\nOcean", size = 3.2, colour = "#7F96AD",
      fontface = "italic", lineheight = 0.85) +
  # stations
  geom_polygon(data = circle, aes(x, y, group = station), fill = "white", colour = NA) +
  geom_polygon(data = pies, aes(x, y, group = id, fill = I(col)), colour = NA) +
  geom_segment(data = seps, aes(x = x0, y = y0, xend = x1, yend = y1), colour = "white", linewidth = 0.35) +
  geom_polygon(data = circle, aes(x, y, group = station), fill = NA, colour = "#1F1F1F", linewidth = 0.4) +
  geom_text(data = st, aes(lon, lab_y, label = station), size = 2.05, colour = "#2B2B2B",
            family = font_family) +
  # legend
  geom_rect(data = leg_box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "white", alpha = 0.88, colour = "#9AA3AC", linewidth = 0.3) +
  geom_polygon(data = leg_circ, aes(x, y, group = id, fill = I(col)), colour = "#1F1F1F", linewidth = 0.35) +
  geom_rect(data = leg_bat[1:4, ], aes(xmin = x - 0.035, xmax = x + 0.035, ymin = y - 0.018, ymax = y + 0.018,
                                       fill = I(col)), colour = "grey55", linewidth = 0.2) +
  geom_segment(data = leg_bat[5, ], aes(x = x - 0.04, xend = x + 0.04, y = y, yend = y),
               colour = "#2F3B2F", linewidth = 0.5, linetype = "22") +
  geom_text(data = leg_txt, aes(lx + 0.12, y, label = text), hjust = 0, size = 2.3,
            colour = "#222222", family = font_family) +
  geom_text(data = leg_head, aes(lx - 0.01, y, label = text), hjust = 0, size = 2.5,
            fontface = "bold", family = font_family) +
  # scale bar and north arrow
  geom_rect(data = sb, aes(xmin = x, xmax = xend, ymin = sb_y, ymax = sb_y + 0.018, fill = I(fill)),
            colour = "black", linewidth = 0.25) +
  txt(x = sb_x0 + c(0, sb_len / 2, sb_len), y = sb_y + 0.05, label = c("0", "25", "50 km"), size = 2.3) +
  annotate("segment", x = -125.80, xend = -125.80, y = 46.26, yend = 46.38,
           arrow = arrow(length = unit(1.8, "mm"), type = "closed"), linewidth = 0.45) +
  txt(x = -125.80, y = 46.42, label = "N", size = 2.6, fontface = "bold") +
  coord_sf(xlim = xl, ylim = yl, expand = FALSE) +
  scale_x_continuous(breaks = c(-126.5, -126, -125.5, -125, -124.5, -124),
                     labels = degree_lon) +
  scale_y_continuous(breaks = c(46.5, 47, 47.5, 48, 48.5),
                     labels = degree_lat) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 8, base_family = font_family) +
  theme(panel.grid = element_line(colour = "white", linewidth = 0.15),
        panel.background = element_rect(fill = zone_col[[1]]),
        panel.border = element_rect(colour = "#333333", linewidth = 0.5),
        axis.text = element_text(colour = "#333333", size = 7.5),
        plot.margin = margin(3, 4, 2, 2))

ggsave(file.path(path_results, "fig1_detection_map.png"), fig1,
       width = 140, height = 166, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(path_results, "fig1_detection_map.pdf"), fig1,
       width = 140, height = 166, units = "mm", bg = "white",
       device = if (capabilities("cairo")) cairo_pdf else "pdf")
print(taxa[, c("common", "n")], row.names = FALSE)
