# Metadata of the tables

Files with the extension `.csv` are comma separated. Files with the extension `.txt` in `data/` and
`results/` are tab separated, with a header row. Missing values are `NA`. Years are calendar years.

Stocks. `SBW` is southern blue whiting (*Micromesistius australis*), `PTG` Patagonian grenadier
(*Macruronus magellanicus*) and `SH` southern hake (*Merluccius australis*).

Notation of the models. `R` is the realized per capita rate of change of the total biomass,
R_t = ln(B_t+1 / B_t). `Xt` is the natural logarithm of the total biomass in t. The models have the
form of equation 4.9 of Royama (2021), R_t = (Rm + vertical terms) − exp[(C + lateral terms) + X_t].
The first number of a model is the maximum per capita rate of change (Rm), fixed at the highest
observed R_t of the stock. `C` is the logarithm of the intraspecific competition parameter,
C = ln(c). `U` is the exploitation rate (catch / total biomass), `SAMwi` and `SAMsp` the smoothed Southern Annular Mode index of
winter and of spring, `PPT` the smoothed annual precipitation of southern Chile, `SST` the smoothed
annual mean sea surface temperature of the fishing region and `ENSO` the smoothed annual mean sea
surface temperature of the Niño 3.4 region. All the predictors are of the same year as `R`.
Variables inside `exp()`, added to `C`, act on intraspecific competition (lateral effect) and
variables outside act on the maximum per capita rate of change (vertical effect).

## data/fisheries/IFOP_assessments_2020.txt

Outputs of the IFOP stock assessments of 2020, one row per stock and year.

| Column | Description | Unit |
|---|---|---|
| `stock` | Stock code | |
| `year` | Year | |
| `catch_t` | Catch | t |
| `total_biomass` | Total biomass | see `biomass_unit` |
| `spawning_biomass` | Spawning biomass | see `biomass_unit` |
| `biomass_unit` | Unit of the two biomass columns, `t` or `thousand t` | |
| `F` | Annual fishing mortality estimated by the assessment (SBW and SH). Not used in the models | per year |
| `mu` | Exploitation rate estimated by the assessment (PTG). Not used in the models | |

For SBW `catch_t` is the Chilean landing only. The models of SBW use the catch of
`SBW_catch_IFOP_2023.txt`.

## data/fisheries/SBW_catch_IFOP_2023.txt

Catch of southern blue whiting, one row per year (1978-2021), from Table 6 of the IFOP status
report of 2023.

| Column | Description | Unit |
|---|---|---|
| `year` | Year | |
| `landings_Chile_t` | Official Chilean landings | t |
| `catch_Argentina_S54_t` | Argentine catch south of 54° S (0 before 1990) | t |
| `catch_total_t` | Sum of the two columns | t |

## data/climate/enso34.txt

Monthly sea surface temperature of the Niño 3.4 region (HadISST1), one row per year (1870-2021).
Columns `1` to `12` are the months, `Sum`, `Aut`, `Win` and `Spring` seasonal means and `ENSO34` the
annual mean, in °C.

## data/climate/SAM_seasonal_Marshall.txt

Station-based Southern Annular Mode index of Marshall (2003), one row per year (1957-2021). `ANN` is
the annual value and `AUT`, `WIN`, `SPR` and `SUM` the values of austral autumn (March-May), winter
(June-August), spring (September-November) and summer (December of the year to February of the
next).

## data/derived/SST_fishing_region_raw.txt, SST_cells.txt

| Column | Description | Unit |
|---|---|---|
| `year` | Year (1930-2021) | |
| `SST` | Annual mean sea surface temperature of the HadISST1 cells whose centre lies inside the fishing region | °C |
| `n_cells` | Number of cells | |
| `SST_box` | Annual mean over the box 77-69° W, 57-41° S. Not used in the models | °C |

`SST_cells.txt` holds the centre of each cell (`lon`, `lat`, decimal degrees).

## data/derived/PPT_southern_Chile_raw.txt, PPT_cells.txt

| Column | Description | Unit |
|---|---|---|
| `year` | Year (1901-2021) | |
| `PPT` | Annual precipitation, mean of the CRU TS 4.06 land cells whose centre lies inside Chile between 37° S and 57° S | mm |
| `n_cells` | Number of cells | |
| `PPT_box` | Mean of every land cell of the box 80-69° W, 37-57° S, which includes Argentina. Not used in the models | mm |

`PPT_cells.txt` holds the centre of each land cell of the box (`lon`, `lat`) and whether it lies
inside Chile (`in_chile`).

## data/derived/climate_smoothed.txt

One row per year (1957-2021). For each predictor (`SAMwi`, `SAMsp`, `PPT`, `SST`, `ENSO`) the column
with the suffix `_raw` is the annual value and the column without suffix is the smoothed value used
in the models. SAM has no unit, PPT is in mm and SST and ENSO in °C.

## data/derived/SBW_dataset.txt, PTG_dataset.txt, SH_dataset.txt

Analysis dataset of a stock, one row per year.

| Column | Description | Unit |
|---|---|---|
| `year` | Year | |
| `catch_t` | Catch. SBW, Chilean landings plus Argentine catch south of 54° S | t |
| `biomass_t` | Total biomass of the IFOP assessment | t |
| `X` | Natural logarithm of the total biomass in t | |
| `R` | Reproductive rate, ln(B_t+1 / B_t) | per year |
| `U` | Exploitation rate, `catch_t` / `biomass_t` | |
| `SAMwi`, `SAMsp`, `PPT`, `SST`, `ENSO` | Smoothed environmental predictors | see above |

## results/tables/candidate_models_SBW.csv, candidate_models_PTG.csv, candidate_models_SH.csv

The 153 candidate models of a stock, one row per model. The estimable models come first, ordered by
AICc. The models that are not estimable follow, without parameters (`NA`).

| Column | Description |
|---|---|
| `rank` | Order of the model in the file |
| `ID` | Number of the model |
| `Models` | Model formula |
| `lateral`, `vertical` | Predictors with a lateral effect and with a vertical effect |
| `N.param` | Number of estimated parameters, `C` and one coefficient per predictor |
| `C` | Logarithm of the intraspecific competition parameter, C = ln(c), with the biomass in t. In a model with lateral predictors it is the value at zero of those predictors |
| `b`, `e`, `d` | Coefficients of the predictors, as written in `Models`, in the units of the predictors. `b` is the coefficient of U |
| `C_mean` | `C` plus the lateral terms at the mean of the lateral predictors, that is, the logarithm of the competition parameter in mean conditions. It is `C` in a model without lateral predictors |
| `AICc` | Akaike information criterion corrected for small samples |
| `R2` | Squared correlation between the observed and the fitted reproductive rates |
| `RMSD` | Root mean squared deviation between the observed and the simulated log biomass, every predicted year against the observation of the same year |
| `estimable` | `TRUE` when the model has a finite least-squares estimate of `C`. `FALSE` when the fit removes the intraspecific competition (`C` goes to minus infinity and the best fit ends at the lower bound of `C` set in `R/lib/royama_models.R`). Such a model has no equilibrium, is listed without parameters and is not part of the comparison |
| `DAICc` | Difference in AICc from the estimable model with the lowest AICc |
| `wi` | Akaike weight over the estimable models |
| `evidence_ratio` | exp(DAICc / 2), evidence of the estimable model with the lowest AICc against the model |

In a model that is not estimable the columns `C`, `b`, `e`, `d`, `C_mean`, `AICc`, `R2`, `RMSD`,
`DAICc`, `wi` and `evidence_ratio` are `NA`.

## results/tables/selected_models.txt

Models of Table 1, with the columns `ID`, `Models`, `N.param`, `C`, `b`, `e`, `d`, `C_mean`, `AICc`,
`DAICc`, `wi`, `R2`, `RMSD` and `estimable` of the `candidate_models` files. `stock` is the stock
code, `Rm` the fixed maximum per capita rate of change and `role` the role of the model: `selected`,
`U only` (the model with the exploitation rate as a vertical effect and no environmental predictor)
or `DAICc < 2` (another model within two AICc units of the lowest AICc). A U-only model that is not
estimable is listed with `NA` in its parameters and in `AICc`, `DAICc`, `wi`, `R2` and `RMSD`.

## results/tables/predictor_effects_equilibria.txt

Equilibria of the reproduction curves of Figure 4 (`Fig_4.png`). One row per stock,
environmental predictor of its selected model and level of the predictor.

| Column | Description |
|---|---|
| `stock` | Stock code |
| `predictor` | Environmental predictor of the selected model |
| `effect` | Effect of the predictor in the selected model, `lateral` or `vertical` |
| `level` | `lower quartile` or `upper quartile` of the predictor over the years of the stock |
| `value` | Value of the predictor at that level, in its unit |
| `equilibrium_kt` | Equilibrium biomass (R = 0) of the selected model with the predictor at that level and the other predictors, including the exploitation rate, at their means, in thousand t. `NA` when Rm plus the vertical terms is not positive and the curve has no equilibrium |
| `observed_min_kt`, `observed_max_kt` | Lowest and highest total biomass of the years of the stock dataset, in thousand t |
| `within_observed` | `TRUE` when the equilibrium lies within the observed biomass. Only these equilibria are drawn in the figure |

## results/tables/model_checks.txt

Checks of the selected model of each stock, one row per stock.

| Column | Description |
|---|---|
| `stock` | Stock code |
| `ID`, `model` | Number and formula of the selected model |
| `AICc` | AICc of the selected model |
| `DAICc_calendar_year_for_PPT` | AICc of the selected model fitted with the calendar year in the place of precipitation, minus `AICc` |
| `DAICc_centered_year_for_PPT` | The same with the year centered on the mean year of the stock |
| `DAICc_year_free_origin_for_PPT` | The same with the year with a free origin, which adds one parameter |
| `residual_lag1_autocorrelation` | Lag-1 autocorrelation of the residuals of the selected model |
| `Ljung_Box_p` | P value of the Ljung-Box test of the residuals with 5 lags (`stats::Box.test`) |

The three `DAICc` columns are `NA` when the selected model does not hold precipitation. A positive
value means that precipitation fits better than a linear trend.

## results/tables/implied_equilibrium.txt

Equilibrium biomass that the selected model of each stock implies in each year without fishing, one
row per stock and year.

| Column | Description |
|---|---|
| `stock` | Stock code |
| `year` | Year |
| `biomass_kt` | Total biomass of the IFOP assessment, in thousand t |
| `equilibrium_without_fishing_kt` | exp(ln(Rm + vertical environmental terms) − C − lateral environmental terms), in thousand t. The term of the exploitation rate is left out. `NA` when Rm plus the vertical environmental terms is not positive |

## Other tables of results/tables

| File | Columns |
|---|---|
| `candidate_models_selection.txt` | Text summary of the selection of each stock |
| `climate_smoothing.txt` | `series`, smoothing parameter (`spar`), equivalent degrees of freedom (`equivalent_df`), `record` smoothed and its number of years (`n_years`) |
| `simulation_summary.txt` | `stock`, `ID`, `role` and formula (`model`) of each simulated model, number of predicted years (`n_predicted`), RMSD on log biomass (`RMSD_log`), correlation between observed and predicted log biomass (`cor_obs_pred`), proportion of the observed years inside the 95% confidence interval (`coverage_CI`) and inside the 95% prediction interval (`coverage_PI`) and residual standard error of the fit (`sigma`) |

## results/models

`fits_SBW.rds`, `fits_PTG.rds` and `fits_SH.rds` are R objects with the fitted models that are
simulated (the selected model, the other models within two AICc units and the U-only model when it
is estimable), their simulation formulas and their data. `sim_SBW.txt`, `sim_PTG.txt` and `sim_SH.txt`
hold the simulations of Figure 3, in thousand t: `stock`, `ID` and `role` of the model, `year`,
observed biomass (`observed`), median of the complete-trajectory prediction (`Sim2`), its 95%
confidence interval from parameter uncertainty (`Sim2.CI.L`, `Sim2.CI.U`) and the 95% prediction
interval with the residual error (`Sim2.PI.L`, `Sim2.PI.U`).

## results/tables/exploitation_rate_no_change.txt

Replacement exploitation rate (`U_rep`), the exploitation rate at which the biomass does not change, by year (`R/11_Fig5_exploitation_rate.R`,
Figure 5). In the selected model of each stock the exploitation rate is a vertical effect with
coefficient `b`. Setting `R_t = 0` gives `U_rep = [Rm + vertical environmental terms − exp(C + lateral
environmental terms + X_t)] / (−b)`. The biomass grows when `U` is below `U_rep` and declines when it
is above.

| Column | Description |
|---|---|
| `stock`, `year` | Stock code and year |
| `U` | Observed exploitation rate (catch / total biomass) |
| `R` | Observed `R_t = ln(B_t+1 / B_t)` |
| `U_rep` | Exploitation rate at which `R_t = 0`, with the biomass and the environment of the year |
| `lower`, `upper` | 2.5% and 97.5% quantiles of `U_rep` over 5000 draws of the parameters (multivariate normal, seed 6) |

## results/tables/exploitation_rate_no_change_precipitation.txt

The same exploitation rate at the biomass of the last year of each stock, with the other
environmental predictors at their mean from 2010 on, and precipitation at its mean before 2010 and
at its mean from 2010 on. Two rows per stock.

| Column | Description |
|---|---|
| `stock` | Stock code |
| `precipitation_period` | `before 2010` or `2010 on` |
| `PPT` | Mean smoothed precipitation of that period (mm) |
| `biomass_year` | Year of the biomass used |
| `U_rep`, `lower`, `upper` | Exploitation rate at which `R_t = 0` and its 95% interval |
| `U_mean_last_5_years` | Mean observed exploitation rate of the last five years of the stock |
