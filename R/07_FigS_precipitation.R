# Figure of the appendix: precipitation of southern Chile.
# Left: land cells of CRU TS 4.06 in the box 80-69 W, 37-57 S. Filled cells have their center
#   inside Chile and are the ones averaged. Open cells are not used.
# Right: annual precipitation (mean of the filled cells) and the smoothed series used in the models.
# Output: results/figs/PPT_southern_Chile.png
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
source(file.path(PROJ, "R", "lib", "fig_theme.R"))
suppressPackageStartupMessages(library(sf)); sf_use_s2(FALSE)

cells <- tsv_read(file.path(PROJ, "data", "derived", "PPT_cells.txt"))
clim  <- tsv_read(file.path(PROJ, "data", "derived", "climate_smoothed.txt"))
land  <- st_read(file.path(PROJ, "data", "external", "natural_earth_paises_10m.geojson"), quiet = TRUE)
land  <- suppressWarnings(suppressMessages(st_crop(st_make_valid(land), xmin = -81, xmax = -62, ymin = -58, ymax = -36)))

map <- ggplot() +
  geom_sf(data = land, fill = "grey92", colour = "grey60", linewidth = 0.2) +
  geom_point(data = cells[!cells$in_chile, ], aes(lon, lat), shape = 22, fill = "white", colour = "grey55", size = 0.9, stroke = 0.25) +
  geom_point(data = cells[cells$in_chile, ], aes(lon, lat), shape = 22, fill = "#2f5f9e", colour = "#2f5f9e", size = 0.9, stroke = 0.25) +
  annotate("text", x = -Inf, y = Inf, label = "a)", hjust = -0.7, vjust = 1.5, size = 3.4, fontface = "plain") +
  coord_sf(xlim = c(-80.5, -63), ylim = c(-57.5, -36.5), expand = FALSE) +
  scale_x_continuous(breaks = c(-80, -75, -70, -65)) + scale_y_continuous(breaks = seq(-55, -40, 5)) +
  labs(x = NULL, y = NULL) + theme_pub() + theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3), axis.line = element_blank())

p <- subset(clim, year >= 1957)
series <- ggplot(p, aes(year)) +
  geom_line(aes(y = PPT_raw), colour = "grey70", linewidth = 0.3) +
  geom_point(aes(y = PPT_raw), colour = "grey35", size = 0.9) +
  geom_line(aes(y = PPT), colour = PRED_COL, linewidth = 0.8) +
  annotate("text", x = -Inf, y = Inf, label = "b)", hjust = -0.7, vjust = 1.5, size = 3.4, fontface = "plain") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  labs(x = "Year", y = "Annual precipitation (mm)") + theme_pub()

save_fig(wrap_plots(map, series, ncol = 2, widths = c(1, 1.5)), "PPT_southern_Chile", width_cm = 18, height_cm = 10)
