# Smooth the environmental series used as predictors with a cubic smoothing spline
# (stats::smooth.spline). Each series is smoothed over its full record and restricted to the
# years of the stocks afterwards. Smoothing parameters (spar) are set in R/config.R (SPAR).
#
#   ENSO   annual mean of the monthly Nino 3.4 sea surface temperature (HadISST1, 1870-2021).
#          data/climate/enso34.txt: columns 1..12 = months, ENSO34 = annual mean.
#   SAMwi, SAMsp   Southern Annular Mode index of Marshall (2003), winter (June-August) and
#          spring (September-November), 1957-2021. data/climate/SAM_seasonal_Marshall.txt.
#   PPT    annual precipitation of southern Chile, CRU TS 4.06 (00_extract_PPT_CRU.R), 1901-2021.
#   SST    annual mean sea surface temperature of the fishing region, HadISST1
#          (00_extract_SST_HadISST.R), 1930-2021.
#
# Outputs: data/derived/climate_smoothed.txt (year, raw and smoothed value of each series)
#          results/tables/climate_smoothing.txt (spar, equivalent degrees of freedom, record)
#          results/figs/climate_smoothing.png (raw against smoothed)
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))

enso_raw <- tsv_read(file.path(PROJ, "data", "climate", "enso34.txt"))
names(enso_raw)[2:13] <- month.abb
stopifnot(max(abs(enso_raw$ENSO34 - rowMeans(enso_raw[, month.abb]))) < 1e-6)   # ENSO34 is the annual mean
sam <- tsv_read(file.path(PROJ, "data", "climate", "SAM_seasonal_Marshall.txt"))
ppt <- tsv_read(file.path(PROJ, "data", "derived", "PPT_southern_Chile_raw.txt"))
sst <- tsv_read(file.path(PROJ, "data", "derived", "SST_fishing_region_raw.txt"))

raw <- list(ENSO  = data.frame(year = enso_raw$Year, value = enso_raw$ENSO34),
            SAMwi = data.frame(year = sam$Year, value = sam$WIN),
            SAMsp = data.frame(year = sam$Year, value = sam$SPR),
            PPT   = data.frame(year = ppt$year, value = ppt$PPT),
            SST   = data.frame(year = sst$year, value = sst$SST))
stopifnot(sapply(raw, function(x) !anyNA(x$value) && all(diff(x$year) == 1)))

fits <- lapply(names(raw), function(v) smooth.spline(raw[[v]]$value, spar = SPAR[[v]]))
names(fits) <- names(raw)

years <- 1957:2021
out <- data.frame(year = years)
for (v in ENV) {
  i <- match(years, raw[[v]]$year)
  out[[paste0(v, "_raw")]] <- raw[[v]]$value[i]
  out[[v]] <- fits[[v]]$y[i]
}
tsv_write(out, file.path(PROJ, "data", "derived", "climate_smoothed.txt"))

info <- data.frame(series = ENV, spar = unname(SPAR[ENV]),
                   equivalent_df = round(sapply(fits[ENV], function(f) f$df), 2),
                   record = sapply(raw[ENV], function(x) sprintf("%d-%d", min(x$year), max(x$year))),
                   n_years = sapply(raw[ENV], nrow))
tsv_write(info, file.path(RES, "tables", "climate_smoothing.txt"))
print(info, row.names = FALSE)

# Raw against smoothed series, 1977-2019 (years of the stocks)
lab <- c(SAMwi = "SAM winter", SAMsp = "SAM spring", ENSO = "Niño 3.4 SST (°C)",
         PPT = "Precipitation (mm)", SST = "SST fishing region (°C)")
ragg::agg_png(file.path(RES, "figs", "climate_smoothing.png"), width = 16, height = 20, units = "cm", res = 600)
par(mfrow = c(5, 1), mar = c(2.2, 4.5, 0.6, 1), oma = c(2, 0, 0, 0), bty = "l", cex = 0.75)
p <- subset(out, year >= 1977 & year <= 2019)
for (v in ENV) {
  y <- p[[paste0(v, "_raw")]]
  plot(p$year, y, type = "b", pch = 19, cex = 0.6, col = "grey40", xlab = "", ylab = lab[[v]],
       ylim = c(min(y), max(y) + 0.22 * diff(range(y))))            # room above for the letter and the key
  lines(p$year, p[[v]], lwd = 2.5, col = "#C0392B")
  u <- par("usr"); text(u[1] + 0.012 * (u[2] - u[1]), u[4] - 0.10 * (u[4] - u[3]), paste0(letters[match(v, ENV)], ")"), adj = 0, cex = 1.15)
  if (v == ENV[1]) legend("topright", c("Annual value", "Cubic smoothing spline"), col = c("grey40", "#C0392B"),
                          lwd = c(1, 2.5), pch = c(19, NA), bty = "n", cex = 0.9, horiz = TRUE)
}
mtext("Year", side = 1, outer = TRUE, line = 0.6, cex = 0.75)
invisible(dev.off())
cat("wrote results/figs/climate_smoothing.png\n")
