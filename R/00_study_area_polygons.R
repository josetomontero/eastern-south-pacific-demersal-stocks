# Study-area polygons used by the SST extraction and by Figure 1.
#   Fishing region of the three stocks: the part of the Humboldt Current Large Marine Ecosystem
#   (NOAA LME programme) between 41 28.6' S and 57 S. These parallels are the limits of the
#   fishery units of the southern demersal fishery (IFOP assessment of southern hake, 2022:
#   "entre las latitudes 41 28.6' S a 57 S").
#   Humboldt Current LME polygon, re-exported as GeoJSON.
# Outputs: data/derived/fishing_region_polygon.geojson, data/derived/LME_Humboldt.geojson
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
suppressPackageStartupMessages(library(sf)); sf_use_s2(FALSE)

hum <- st_transform(st_read(file.path(PROJ, "data", "external", "LME_Humboldt.gpkg"), quiet = TRUE), 4326)

LAT_N <- -(41 + 28.6 / 60); LAT_S <- -57
band <- st_as_sfc(st_bbox(c(xmin = -90, xmax = -60, ymin = LAT_S, ymax = LAT_N), crs = 4326))
reg  <- suppressWarnings(suppressMessages(st_intersection(st_make_valid(st_geometry(hum)), band)))
reg  <- st_sf(name = "Fishing region, Humboldt Current LME between 41 28.6' S and 57 S", geometry = st_union(reg))
cat(sprintf("fishing region: %.0f km2, lat %.2f to %.2f, lon %.2f to %.2f\n",
            as.numeric(st_area(st_transform(reg, 32718))) / 1e6,
            st_bbox(reg)["ymin"], st_bbox(reg)["ymax"], st_bbox(reg)["xmin"], st_bbox(reg)["xmax"]))
st_write(reg, file.path(PROJ, "data", "derived", "fishing_region_polygon.geojson"), driver = "GeoJSON", quiet = TRUE, delete_dsn = TRUE)
st_write(hum, file.path(PROJ, "data", "derived", "LME_Humboldt.geojson"), driver = "GeoJSON", quiet = TRUE, delete_dsn = TRUE)
