# Annual mean sea surface temperature of the fishing region from HadISST1 (Rayner et al. 2003),
# 1930-2021. Mean of the monthly fields of each year, over the 1 degree cells whose center lies
# inside the fishing-region polygon (00_study_area_polygons.R).
# Input : HadISST_sst.nc (not in the repository, about 485 MB).
#         Download: https://www.metoffice.gov.uk/hadobs/hadisst/
#         Set its location in R/config.R (HADISST_NC) or the env var HADISST_NC.
# Output: data/derived/SST_fishing_region_raw.txt
#           year, SST (C, cells inside the polygon), n_cells,
#           SST_box (C, rectangular box 77-69 W, 57-41 S; kept for comparison, not used in the models)
#         data/derived/SST_cells.txt (center of each cell of the polygon)
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
suppressPackageStartupMessages({ library(terra); library(sf) }); sf_use_s2(FALSE)

YEARS <- 1930:2021
sst <- rast(HADISST_NC)
tt  <- as.Date(time(sst))
sst <- sst[[which(as.integer(format(tt, "%Y")) %in% YEARS)]]
yr  <- as.integer(format(as.Date(time(sst)), "%Y")); stopifnot(table(yr) == 12)

reg <- st_read(file.path(PROJ, "data", "derived", "fishing_region_polygon.geojson"), quiet = TRUE)
bb  <- st_bbox(reg)
crp <- crop(sst, ext(floor(bb[["xmin"]]), ceiling(bb[["xmax"]]), floor(bb[["ymin"]]), ceiling(bb[["ymax"]])))
crp <- clamp(crp, lower = -50, values = FALSE)              # HadISST codes land as -1000
cells <- as.data.frame(crp[[1]], xy = TRUE, cells = TRUE, na.rm = TRUE)[, c("cell", "x", "y")]
pts <- st_as_sf(cells, coords = c("x", "y"), crs = 4326)
inside <- lengths(suppressMessages(st_intersects(pts, reg))) > 0
cat("HadISST sea cells with center inside the fishing region:", sum(inside), "\n")
v <- values(crp)[cells$cell[inside], , drop = FALSE]         # cells x months
stopifnot(!anyNA(v))
monthly <- colMeans(v)
polygon_mean <- tapply(monthly, yr, mean)

box <- clamp(crop(sst, ext(-77, -69, -57, -41)), lower = -50, values = FALSE)
box_mean <- tapply(global(box, "mean", na.rm = TRUE)[, 1], yr, mean)

out <- data.frame(year = YEARS, SST = as.numeric(polygon_mean), n_cells = sum(inside), SST_box = as.numeric(box_mean))
cat(sprintf("correlation between polygon and box series: %.3f\n", cor(out$SST, out$SST_box)))
tsv_write(out, file.path(PROJ, "data", "derived", "SST_fishing_region_raw.txt"))
cc <- cells[inside, c("x", "y")]; names(cc) <- c("lon", "lat")
tsv_write(cc, file.path(PROJ, "data", "derived", "SST_cells.txt"))
