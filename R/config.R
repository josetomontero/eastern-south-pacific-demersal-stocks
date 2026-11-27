# Project configuration. Every script sources this file first.
PROJ <- rprojroot::find_root(rprojroot::has_file("R/config.R"))

# Large external inputs, not distributed with the repository (see README, "Source data").
#   HadISST1 sea surface temperature (about 485 MB), https://www.metoffice.gov.uk/hadobs/hadisst/
#   CRU TS 4.06 annual precipitation (about 126 MB), World Bank Climate Change Knowledge Portal
# Place them in data/external/ or point the environment variables to them. The steps that read
# them are skipped when the files are absent, because their outputs are in data/derived/.
HADISST_NC <- Sys.getenv("HADISST_NC", unset = file.path(PROJ, "data", "external", "HadISST_sst.nc"))
CRU_PRE_NC <- Sys.getenv("CRU_PRE_NC", unset = file.path(PROJ, "data", "external",
                                                         "pr-annual-mean-timeseries_mean_1901-2021.nc"))

RES <- file.path(PROJ, "results")

# Output folders. lapply (not a for loop) so no stray variable is left in the global
# environment: the model scripts use parameter names such as b, c, d, e.
invisible(lapply(c(file.path(PROJ, "data", "derived"), file.path(RES, c("tables", "models", "figs"))),
  function(p) dir.create(p, recursive = TRUE, showWarnings = FALSE)))

# Shared helpers
source(file.path(PROJ, "R", "lib", "auto_R_Verhulst_8.R"))   # pop_models(): builds and fits the 27 model structures of three predictors
source(file.path(PROJ, "R", "lib", "simula_v3.R"))           # simula3(): complete-trajectory simulation
source(file.path(PROJ, "R", "lib", "model_selector.R"))      # modelSelector(): picks one model and its simulation strings

# Stocks. `years` are the years of the reproductive rate R_t = ln(B_t+1 / B_t). `unit` is the unit
# of the biomass inside the models (the intraspecific competition parameter c depends on it).
# The three stocks are modeled in t.
STOCKS <- list(
  SBW = list(name = "Southern blue whiting", species = "Micromesistius australis", years = c(1978, 2019), unit = "t"),
  PTG = list(name = "Patagonian grenadier",  species = "Macruronus magellanicus",  years = c(1985, 2019), unit = "t"),
  SH  = list(name = "Southern hake",         species = "Merluccius australis",     years = c(1977, 2018), unit = "t")
)

# Environmental predictors (columns of the stock datasets) and their smoothing parameter
# (cubic smoothing spline, smooth.spline). Every model holds the exploitation rate and at most two
# of these five.
ENV  <- c("SAMwi", "SAMsp", "PPT", "SST", "ENSO")
SPAR <- c(SAMwi = 0.45, SAMsp = 0.45, PPT = 0.45, SST = 0.35, ENSO = 0.35)

tsv_write <- function(x, path, rownames = FALSE) {
  write.table(x, path, sep = "\t", row.names = rownames, quote = FALSE)
  cat("wrote", sub(paste0(PROJ, "/"), "", path, fixed = TRUE), "\n")
}
tsv_read <- function(path) read.delim(path, check.names = FALSE)
