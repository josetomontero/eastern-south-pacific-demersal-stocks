# Climate Variability and Fishing Pressure Constrain Recovery in Collapsed Eastern South Pacific Demersal Stocks

Archived version: Zenodo, https://doi.org/10.5281/zenodo.24651045 (release v1.0.0).

Data and code of the manuscript EAP26-0281 (*Ecological Applications*): Figures 1 to 3, Table 1 and
the candidate models of each stock with their selection. Population-dynamics models
(Verhulst-Royama reproductive curve with lateral and vertical exogenous effects) are fitted to the
IFOP stock-assessment biomass of three demersal stocks of southern Chile: southern blue whiting
(*Micromesistius australis*, 1978-2019), Patagonian grenadier (*Macruronus magellanicus*, 1985-2019)
and southern hake (*Merluccius australis*, 1977-2018).

Repository: <https://github.com/josetomontero/eastern-south-pacific-demersal-stocks>

License: MIT for the code and CC BY 4.0 for the data and outputs produced by the authors (see
"License" below).

## How to run

```sh
# from the repository root
Rscript run_all.R
PYTHON=/path/to/python Rscript run_all.R   # to choose the Python interpreter of Figure 1
```

`run_all.R` runs the R steps in one R session and then the Python map. All outputs are written to
`results/` and `data/derived/`. The complete run takes a few minutes, most of them in
`R/03_fit_models.R`. Each R script can also be run alone from the repository root
(`Rscript R/<script>.R`) once the earlier steps have been run.

Figures are written as PNG at 600 dpi. The figure number is not printed inside the files.

## Software

- R 4.5.1 with the packages rprojroot, minpack.lm, MuMIn, plyr, MASS, sf, ggplot2, patchwork and
  ragg. The packages loaded by the steps and their versions are written to
  `results/sessionInfo.txt`.
- The optional steps `R/00_extract_SST_HadISST.R` and `R/00_extract_PPT_CRU.R` also need the
  package terra.
- Python 3.9 or later with matplotlib, numpy, pyproj and shapely 2 (Figure 1 only).

AICc in the model tables is `MuMIn::AICc`, where the residual variance counts as a parameter.

Random numbers. Every step that draws random numbers sets its seed in the script
(seed 1 inside `royama_models()` for the starting values of the fits, seed 6 inside `simula3()` and in `R/11_Fig5_exploitation_rate.R`,
`set.seed(1)` in `R/10_model_checks.R`).

## Steps and outputs

| Step | Script | Output | Item |
|---|---|---|---|
| 00 | `R/00_study_area_polygons.R` | `data/derived/fishing_region_polygon.geojson`, `LME_Humboldt.geojson` | Polygons of Figure 1 and of the SST extraction |
| 00 (optional) | `R/00_extract_SST_HadISST.R` | `data/derived/SST_fishing_region_raw.txt`, `SST_cells.txt` | Annual sea surface temperature of the fishing region. Skipped when the HadISST file is absent |
| 00 (optional) | `R/00_extract_PPT_CRU.R` | `data/derived/PPT_southern_Chile_raw.txt`, `PPT_cells.txt` | Annual precipitation of southern Chile. Skipped when the CRU file is absent |
| 01 | `R/01_smooth_climate.R` | `data/derived/climate_smoothed.txt`, `results/tables/climate_smoothing.txt`, `results/figs/climate_smoothing.png` | Environmental predictors, figure of the appendix with the raw and smoothed series |
| 02 | `R/02_build_datasets.R` | `data/derived/SBW_dataset.txt`, `PTG_dataset.txt`, `SH_dataset.txt` | Analysis dataset of each stock |
| 03 | `R/03_fit_models.R` | `results/tables/candidate_models_SBW.csv`, `_PTG.csv`, `_SH.csv`, `candidate_models_selection.txt`, `selected_models.txt`, `results/models/fits_*.rds` | The 153 candidate models of each stock (the model tables of the appendix) and their selection, Table 1 |
| 04 | `R/04_simulations.R` | `results/models/sim_SBW.txt`, `sim_PTG.txt`, `sim_SH.txt`, `results/tables/simulation_summary.txt` | Complete-trajectory simulations |
| 05 | `R/05_Fig2.R` | `results/figs/Fig_2.png` | Figure 2. Its environmental panels show the annual values. The smoothed series are in `climate_smoothing.png` |
| 06 | `R/06_Fig3.R` | `results/figs/Fig_3.png` | Figure 3 |
| 07 | `R/07_FigS_precipitation.R` | `results/figs/PPT_southern_Chile.png` | Figure of the appendix: cells and series of the precipitation |
| 08 | `R/08_FigS_reproduction_curve.R` | `results/figs/Reproduction_curve_effects.png` | Figure of the appendix: vertical and lateral effects on the reproduction curve, with illustrative values |
| 09 | `R/09_Fig4_predictor_effects.R` | `results/figs/Fig_4.png`, `results/tables/predictor_effects_equilibria.txt` | Figure 4: reproduction curve of the selected model of each stock with each environmental predictor at its lower and upper quartile |
| 10 | `R/10_model_checks.R` | `results/tables/model_checks.txt`, `implied_equilibrium.txt` | Checks of the selected model of each stock: precipitation against a linear trend, autocorrelation of the residuals and equilibrium biomass without fishing in each year |
| 11 | `R/11_Fig5_exploitation_rate.R` | `results/figs/Fig_5.png`, `results/tables/exploitation_rate_no_change.txt`, `exploitation_rate_no_change_precipitation.txt` | Figure 5: observed exploitation rate and replacement exploitation rate, at which the biomass does not change (R = 0), by year and stock, and its value with the precipitation before 2010 and from 2010 on |
| Python | `python/fig1_map.py` | `results/figs/Fig_1.png` | Figure 1 |

`run_all.R` also writes the R version and the packages of the run to `results/sessionInfo.txt`. The
complete run was repeated on 2026-11-29 and reproduced every file of `results/` and `data/derived/`
without a change.

The columns of every table are described in `METADATA.md`.

## Method

Model. R_t = ln(B_t+1 / B_t) is the realized per capita rate of change of the total biomass and
X_t = ln(B_t). The models have the form of equation 4.9 of Royama (2021),
R_t = (Rm + vertical terms) − exp[(C + lateral terms) + X_t]. Rm is the maximum per capita rate of
change, fixed at the highest observed R_t of the stock, rounded to two decimals. C = ln(c) is the
logarithm of the intraspecific competition parameter of R_t = Rm − c exp(X_t). A predictor with a
lateral effect acts on C and moves the reproduction curve along the X axis. A predictor with a
vertical effect acts on Rm and moves the curve up or down. The lateral effect is inside the
exponential, so the competition term exp(C + lateral terms) is positive for any value of the
predictors.

Predictors. The fishing variable `U` is the exploitation rate, catch / total biomass. The
environmental predictors are the Southern Annular Mode index of winter and of spring (`SAMwi`,
`SAMsp`), the annual precipitation of southern Chile (`PPT`), the annual mean sea surface
temperature of the fishing region (`SST`) and the annual mean sea surface temperature of the
Niño 3.4 region (`ENSO`). Each series is smoothed with a cubic smoothing spline
(`stats::smooth.spline`) over its full record. The smoothing parameters and the equivalent degrees
of freedom are in `results/tables/climate_smoothing.txt`.

Candidate models. Every model holds at most three predictors, the exploitation rate and at most
two environmental predictors, each as a lateral or as a vertical effect, which gives 153 models
per stock. They are fitted by nonlinear least squares (`minpack.lm::nlsLM`) in two steps. First
the model is written with standardized predictors, which is the same model, better conditioned,
and it is fitted from 33 starting values. The fit with the lowest residual sum of squares is
kept. Then the estimates are converted to the units of the predictors and the model is fitted
once more from them. The script stops if the two residual sums of squares differ.

Models without a finite estimate of C. In some models the residual sum of squares keeps
decreasing as C goes to minus infinity. The fit removes the intraspecific competition, the
least-squares estimate of C does not exist and the model has no equilibrium at the mean of its
predictors. In the first step C, at the mean of the lateral predictors, is bounded below at the
value that places the equilibrium at 1000 times the highest observed biomass. A model whose best
fit ends at that bound is flagged `estimable = FALSE`. These models are listed without parameters
and are left out of the comparison. AICc differences and Akaike weights are computed over the
estimable models of the stock.

Selection. Models within two AICc units of the lowest AICc have substantial support (Burnham &
Anderson 2002). Among them the model with fewest parameters is taken and, with the same number of
parameters, the one with the lowest RMSD of the simulated biomass. The models of each stock and
the selected model are in `results/tables/candidate_models_selection.txt`.

Simulation. `simula3()` gives a model the first observed biomass and predicts the rest of the
series. Each of 5000 draws of the parameters (multivariate normal with the estimates and their
covariance matrix) runs its own trajectory. The files `sim_*.txt` hold the median trajectory, the
95% confidence interval from parameter uncertainty and the 95% prediction interval, which adds the
residual error of the fit each year.

RMSD. Every predicted year of the complete trajectory is compared with the observed log biomass
of the same year, RMSD = sqrt(Σ(P − O)² / (n − 1)), with n the number of predicted years. The first
year is the initial value given to the model and is not counted.

R². The column `R2` is the squared correlation between the observed and the fitted R_t. It is a
description of the fit and not a measure of goodness of fit of a nonlinear model.

Shared code. `R/config.R` (project root, stocks, predictors, smoothing parameters),
`R/lib/royama_models.R` (`royama_models()`, fits the model structures listed in
`data/model_templates/`, and `royama_parts()`, gives the lateral and the vertical part of a model
formula), `R/lib/simula_v3.R` (`simula3()`), `R/lib/fig_theme.R`.

Previous form of the lateral effect. The analysis with the previous form of the lateral effect,
R_t = Rm − (c + lateral terms) exp(X_t) + vertical terms, is kept under the git tag
`v0-linear-lateral`.

## Outputs that are not regenerated

- `data/derived/SST_fishing_region_raw.txt` and `SST_cells.txt` are distributed. They are
  regenerated only when the HadISST1 file `HadISST_sst.nc` (about 485 MB, not distributed) is placed
  in `data/external/` or the environment variable `HADISST_NC` points to it. Source
  <https://www.metoffice.gov.uk/hadobs/hadisst/>.
- `data/derived/PPT_southern_Chile_raw.txt` and `PPT_cells.txt` are distributed. They are
  regenerated only when the CRU TS 4.06 file `pr-annual-mean-timeseries_mean_1901-2021.nc` (about
  126 MB, not distributed) is placed in `data/external/` or the environment variable `CRU_PRE_NC`
  points to it. The file is the annual precipitation of CRU TS 4.06 as distributed by the Climate
  Change Knowledge Portal of the World Bank.

## Data

`data/fisheries/`
- `IFOP_assessments_2020.txt`. Total biomass, spawning biomass, catch and fishing rate of the
  statistical catch-at-age assessments of the Instituto de Fomento Pesquero (IFOP) carried out in
  2020, by stock and year. The models use the total biomass and the catch. The fishing rates that
  the assessments estimate (`F`, `mu`) are not used.
- `SBW_catch_IFOP_2023.txt`. Catch of southern blue whiting, 1978-2021: Chilean landings and
  Argentine catch south of 54° S (Table 6 of the IFOP status report of 2023). The assessment of
  this stock is fitted to the sum of both, and the exploitation rate of this stock uses that sum.

`data/climate/`
- `enso34.txt`. Monthly Niño 3.4 sea surface temperature from HadISST1 (1870-2021), with seasonal
  and annual means.
- `SAM_seasonal_Marshall.txt`. Seasonal and annual values of the station-based Southern Annular
  Mode index of Marshall (2003), 1957-2021, British Antarctic Survey,
  <https://legacy.bas.ac.uk/met/gjma/sam.html>.

`data/external/`
- `LME_Humboldt.gpkg`. Humboldt Current Large Marine Ecosystem polygon (NOAA LME program).
- `natural_earth_paises_10m.geojson`. Natural Earth 1:10m countries.

`data/model_templates/`. The 27 model structures of three predictors that `royama_models()` fits
(`allComb2.txt`) and the same terms as `simula3()` evaluates them (`allComb2_sim.txt`). Column
`det1` holds the lateral terms and `det2` the vertical terms.

`figures/`. Silhouettes of the three species, used in Figure 1.

`data/derived/`. Files written by the steps. The fishing region is the part of the Humboldt
Current Large Marine Ecosystem between 41°28.6′ S and 57° S, the limits of the fishery units of
the southern demersal fishery. Sea surface temperature is the mean of the 77 HadISST1 cells of
1° whose centre lies inside the fishing region. Precipitation is the mean of the 151 land cells of
0.5° of CRU TS 4.06 whose centre lies inside Chile between 37° S and 57° S.

## References

Burnham, K. P., & Anderson, D. R. (2002). Model selection and multimodel inference: a practical
information-theoretic approach (2nd ed.). Springer. <https://doi.org/10.1007/b97636>

Harris, I., Osborn, T. J., Jones, P., & Lister, D. (2020). Version 4 of the CRU TS monthly
high-resolution gridded multivariate climate dataset. Scientific Data, 7, 109.
<https://doi.org/10.1038/s41597-020-0453-3>

Marshall, G. J. (2003). Trends in the Southern Annular Mode from observations and reanalyses.
Journal of Climate, 16, 4134–4143.
<https://doi.org/10.1175/1520-0442(2003)016%3C4134:TITSAM%3E2.0.CO;2>

Rayner, N. A., Parker, D. E., Horton, E. B., Folland, C. K., Alexander, L. V., Rowell, D. P., Kent,
E. C., & Kaplan, A. (2003). Global analyses of sea surface temperature, sea ice, and night marine
air temperature since the late nineteenth century. Journal of Geophysical Research, 108(D14), 4407.
<https://doi.org/10.1029/2002JD002670>

Royama, T. (2021). Animal population ecology: an analytical approach. Cambridge University Press.
<https://doi.org/10.1017/9781108951135>

## License

- Code (`R/`, `python/`, `run_all.R`). MIT License, see `LICENSE`.
- Data and outputs produced by the authors (`data/derived/`, `results/`, `figures/`). Creative Commons
  Attribution 4.0 International (CC BY 4.0), <https://creativecommons.org/licenses/by/4.0/>.
- Source data of other institutions. The stock-assessment series of IFOP, the HadISST1 sea surface
  temperature of the Met Office Hadley Centre, the CRU TS precipitation of the Climatic Research
  Unit, the Southern Annular Mode index of the British Antarctic Survey, the Large Marine Ecosystem
  boundary of NOAA and the Natural Earth coastline are data of those institutions. They are
  included to reproduce the analysis and remain under the terms of their providers, who must be
  cited as their source.
