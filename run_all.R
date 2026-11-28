# Run the complete analysis. From the repository root:  Rscript run_all.R
# Steps 00_extract_SST_HadISST and 00_extract_PPT_CRU need large source files that are not
# distributed (see R/config.R). They are skipped when the files are absent, because their
# outputs (data/derived/SST_fishing_region_raw.txt, SST_cells.txt, PPT_southern_Chile_raw.txt
# and PPT_cells.txt) are distributed with the repository.
source(file.path(rprojroot::find_root(rprojroot::has_file("R/config.R")), "R", "config.R"))
steps <- c("00_study_area_polygons",
           if (file.exists(HADISST_NC)) "00_extract_SST_HadISST" else { message("HadISST_sst.nc not found: skipping 00_extract_SST_HadISST.R (using the distributed SST series)"); NULL },
           if (file.exists(CRU_PRE_NC)) "00_extract_PPT_CRU" else { message("CRU precipitation file not found: skipping 00_extract_PPT_CRU.R (using the distributed precipitation series)"); NULL },
           "01_smooth_climate", "02_build_datasets", "03_fit_models", "04_simulations", "05_Fig2", "06_Fig3",
           "07_FigS_precipitation", "08_FigS_reproduction_curve", "09_Fig4_predictor_effects", "10_model_checks", "11_Fig5_exploitation_rate")
for (s in steps) {
  cat("\n==========", s, "==========\n")
  .step <- s; .t0 <- proc.time()[["elapsed"]]   # the scripts run in this session and define variables such as s
  source(file.path(PROJ, "R", paste0(s, ".R")), echo = FALSE)
  cat(sprintf("[%s: %.1f s]\n", .step, proc.time()[["elapsed"]] - .t0))
}

# Figure 1 (map) is drawn in Python from the polygons written by 00_study_area_polygons.
# Needs a python3 (>= 3.9) with matplotlib, numpy, pyproj and shapely. Set the environment
# variable PYTHON to choose the interpreter.
py <- Sys.getenv("PYTHON", "python3")
run_py <- function(args) {
  cat("\n==========", paste(args, collapse = " "), "==========\n")
  st <- system2(py, shQuote(args))   # system2 quotes the command but not the arguments; paths may contain spaces
  if (st != 0) message("Python step failed (exit ", st, "); run it by hand: ", py, " ", paste(args, collapse = " "))
}
run_py(c(file.path(PROJ, "python", "fig1_map.py"), "--out", file.path(RES, "figs")))

# R version and packages used in this run
writeLines(capture.output(sessionInfo()), file.path(RES, "sessionInfo.txt"))
cat("sessionInfo written to results/sessionInfo.txt\n")
