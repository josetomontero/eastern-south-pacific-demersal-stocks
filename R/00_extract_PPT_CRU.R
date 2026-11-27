# Annual precipitation of southern Chile from CRU TS 4.06 (Harris et al. 2020), 1901-2021.
# Mean of the 0.5 degree land cells whose centre lies inside Chile between 37 S and 57 S.
# Input : pr-annual-mean-timeseries_mean_1901-2021.nc (CRU TS 4.06 annual precipitation as
#         distributed by the World Bank Climate Change Knowledge Portal; not in the repository,
#         about 126 MB). Set its location in R/config.R (CRU_PRE_NC) or the env var CRU_PRE_NC.
# Output: data/derived/PPT_southern_Chile_raw.txt
#           year, PPT (mm, cells inside Chile), n_cells,
#           PPT_box (mm, every land cell of the box 80-69 W, 37-57 S, which includes Argentina;
#           kept for comparison, it is not used in the models)
#         data/derived/PPT_cells.txt (centre of each cell and whether it is used)
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
suppressPackageStartupMessages({ library(terra); library(sf) }); sf_use_s2(FALSE)

BOX <- c(xmin = -80, xmax = -69, ymin = -57, ymax = -37)

pre <- crop(rast(CRU_PRE_NC), ext(BOX[["xmin"]], BOX[["xmax"]], BOX[["ymin"]], BOX[["ymax"]]))
years <- as.integer(format(time(pre), "%Y")); stopifnot(years == 1901:2021)

countries <- st_read(file.path(PROJ, "data", "external", "natural_earth_paises_10m.geojson"), quiet = TRUE)
chile <- st_make_valid(countries[countries$ADMIN == "Chile", ]); stopifnot(nrow(chile) == 1)

cells <- as.data.frame(pre[[1]], xy = TRUE, cells = TRUE, na.rm = TRUE)[, c("cell", "x", "y")]
pts <- st_as_sf(cells, coords = c("x", "y"), crs = 4326)
cells$in_chile <- lengths(suppressMessages(st_intersects(pts, chile))) > 0
cat("land cells in the box:", nrow(cells), " inside Chile:", sum(cells$in_chile), "\n")

v <- values(pre)                                            # cells x years
ppt <- data.frame(year = years,
                  PPT = colMeans(v[cells$cell[cells$in_chile], , drop = FALSE]),
                  n_cells = sum(cells$in_chile),
                  PPT_box = colMeans(v[cells$cell, , drop = FALSE]))
cat(sprintf("correlation between the two series, 1957-2021: %.3f\n", with(subset(ppt, year >= 1957), cor(PPT, PPT_box))))
tsv_write(ppt, file.path(PROJ, "data", "derived", "PPT_southern_Chile_raw.txt"))
names(cells) <- c("cell", "lon", "lat", "in_chile")
tsv_write(cells[, c("lon", "lat", "in_chile")], file.path(PROJ, "data", "derived", "PPT_cells.txt"))
