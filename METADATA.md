# Metadata of the tables

Files with the extension `.csv` are comma separated. Files with the extension `.txt` in `data/` and
`results/` are tab separated, with a header row. Missing values are `NA`. Years are calendar years.

Stocks. `SBW` is southern blue whiting (*Micromesistius australis*), `PTG` Patagonian grenadier
(*Macruronus magellanicus*) and `SH` southern hake (*Merluccius australis*).

Notation of the models. `R` is the realized per capita rate of change of the total biomass,
R_t = ln(B_t+1 / B_t). `Xt` is the natural logarithm of the total biomass in t. The first number of
a model is the maximum per capita rate of change (Rm), fixed at the highest observed R_t of the
stock. `U` is the exploitation rate (catch / total biomass), `SAMwi` and `SAMsp` the smoothed Southern Annular Mode index of
winter and of spring, `PPT` the smoothed annual precipitation of southern Chile, `SST` the smoothed
annual mean sea surface temperature of the fishing region and `ENSO` the smoothed annual mean sea
surface temperature of the Niño 3.4 region. All the predictors are of the same year as `R`.
Variables inside the parentheses that multiply `exp(Xt)` act on intraspecific competition (lateral
effect) and variables outside act on the reproductive rate (vertical effect).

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

The 153 candidate models of a stock, one row per model, ordered by validity and AICc.

| Column | Description |
|---|---|
| `rank` | Order of the model in the file |
| `ID` | Number of the model |
| `Models` | Model formula |
| `lateral`, `vertical` | Predictors with a lateral effect and with a vertical effect |
| `N.param` | Number of estimated parameters |
| `c` | Intraspecific competition parameter, with the biomass in t |
| `b`, `e`, `d` | Coefficients of the predictors, as written in `Models`. `b` is the coefficient of U |
| `AICc` | Akaike information criterion corrected for small samples |
| `R2` | Squared correlation between the observed and the fitted reproductive rates |
| `RMSD` | Root mean squared deviation between the observed and the simulated log biomass, every predicted year against the observation of the same year |
| `min_k` | Lowest value of the competition term of the model over the years |
| `valid` | `TRUE` when the competition term is positive in every year |
| `converged` | `TRUE` when the fit converged |
| `DAICc` | Difference in AICc from the valid model with the lowest AICc |
| `wi` | Akaike weight over the valid models |
| `evidence_ratio` | exp(DAICc / 2), evidence of the valid model with the lowest AICc against the model |

## results/tables/selected_models.txt

Models of Table 1, with the columns of the `candidate_models` files. `stock` is the stock code, `Rm`
the fixed maximum per capita rate of change and `role` the role of the model: `selected`, `U only`
(the model with the exploitation rate as a vertical effect and no environmental predictor) or
`DAICc < 2` (another model within two AICc units of the lowest AICc). For an invalid model `DAICc`
is its difference from the valid model with the lowest AICc and `wi` is 0.

## Other tables of results/tables

| File | Columns |
|---|---|
| `candidate_models_selection.txt` | Text summary of the selection of each stock |
| `climate_smoothing.txt` | `series`, smoothing parameter (`spar`), equivalent degrees of freedom (`equivalent_df`), `record` smoothed and its number of years (`n_years`) |
| `simulation_summary.txt` | `stock`, `ID`, `role` and formula (`model`) of each simulated model, number of predicted years (`n_predicted`), RMSD on log biomass (`RMSD_log`), correlation between observed and predicted log biomass (`cor_obs_pred`), proportion of the observed years inside the 95% confidence interval (`coverage_CI`) and inside the 95% prediction interval (`coverage_PI`) and residual standard error of the fit (`sigma`) |

## results/models

`fits_SBW.rds`, `fits_PTG.rds` and `fits_SH.rds` are R objects with the fitted models that are
simulated (the selected model, the other models within two AICc units and the U-only model when it
is valid), their simulation formulas and their data. `sim_SBW.txt`, `sim_PTG.txt` and `sim_SH.txt`
hold the simulations of Figure 3, in thousand t: `stock`, `ID` and `role` of the model, `year`,
observed biomass (`observed`), median of the complete-trajectory prediction (`Sim2`), its 95%
confidence interval from parameter uncertainty (`Sim2.CI.L`, `Sim2.CI.U`) and the 95% prediction
interval with the residual error (`Sim2.PI.L`, `Sim2.PI.U`).
