# Analysis dataset of each stock, one row per year.
#   data/fisheries/IFOP_assessments_2020.txt   total biomass and catch of the statistical
#       catch-at-age assessments of IFOP (assessments of 2020).
#   data/fisheries/SBW_catch_IFOP_2023.txt     catch of southern blue whiting: Chilean landings
#       plus the Argentine catch south of 54 S, the catch that the assessment of this stock is
#       fitted to (Table 6 of the IFOP report of 2023).
#   data/derived/climate_smoothed.txt          smoothed environmental series (01_smooth_climate.R)
#
# Columns written:
#   catch_t    catch (t). SBW: Chile plus Argentina south of 54 S.
#   biomass_t  total biomass (t)
#   X          ln of the total biomass in the unit used by the models (t, STOCKS$unit in config.R)
#   R          reproductive rate, R_t = ln(B_t+1 / B_t). Its last year uses the biomass of the
#              following year, which is why each series ends one year before the assessment.
#   U          exploitation rate, catch / total biomass
#   SAMwi, SAMsp, PPT, SST, ENSO   smoothed environmental predictors of the same year
# Outputs: data/derived/SBW_dataset.txt, PTG_dataset.txt, SH_dataset.txt
if (!exists("PROJ")) source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))

ifop <- tsv_read(file.path(PROJ, "data", "fisheries", "IFOP_assessments_2020.txt"))
sbw_catch <- tsv_read(file.path(PROJ, "data", "fisheries", "SBW_catch_IFOP_2023.txt"))
clim <- tsv_read(file.path(PROJ, "data", "derived", "climate_smoothed.txt"))

for (code in names(STOCKS)) {
  a <- ifop[ifop$stock == code, ]; a <- a[order(a$year), ]
  stopifnot(all(diff(a$year) == 1))
  to_t <- if (a$biomass_unit[1] == "thousand t") 1000 else 1
  in_model <- if (STOCKS[[code]]$unit == "thousand t") a$total_biomass * to_t / 1000 else a$total_biomass * to_t
  catch <- if (code == "SBW") sbw_catch$catch_total_t[match(a$year, sbw_catch$year)] else a$catch_t
  d <- data.frame(year = a$year, catch_t = catch, biomass_t = a$total_biomass * to_t,
                  X = log(in_model), R = c(diff(log(in_model)), NA))
  d$U <- d$catch_t / d$biomass_t
  d <- cbind(d, clim[match(d$year, clim$year), ENV])
  d <- d[!is.na(d$R), ]
  stopifnot(range(d$year) == STOCKS[[code]]$years, !anyNA(d))
  cat(sprintf("%s: %d-%d, n = %d, max R = %.4f, U from %.4f to %.4f\n", code, min(d$year), max(d$year), nrow(d), max(d$R), min(d$U), max(d$U)))
  tsv_write(d, file.path(PROJ, "data", "derived", paste0(code, "_dataset.txt")))
}
