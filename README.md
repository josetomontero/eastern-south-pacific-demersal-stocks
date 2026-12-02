# Climate variability and fishing pressure constrain recovery in collapsed eastern South Pacific demersal stocks

Archived in Zenodo: https://doi.org/10.5281/zenodo.24651044. This DOI covers all versions and resolves to the latest one. The manuscript cites the DOI of release v1.0.3, which is listed on that page.

Data and code of the manuscript EAP26-0281 (*Ecological Applications*): Figures 1 to 4, Table 1 and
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
(seed 1 inside `royama_models()` for the starting values of the fits, seed 6 inside `simula3()`,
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
| 09 | `R/09_Fig4_scenarios.R` | `results/figs/Fig_4.png`, `results/tables/scenario_trajectories.txt`, `scenario_effects.txt` | Figure 4: biomass predicted from 2010 by the selected model with the observed fishing and climate, without the megadrought, with half the exploitation rate and without fishing, and the change of the biomass of the last year in each scenario with its 95% interval |
| 10 | `R/10_model_checks.R` | `results/tables/model_checks.txt`, `implied_equilibrium.txt` | Checks of the selected model of each stock: precipitation against a linear trend, autocorrelation of the residuals and equilibrium biomass without fishing in each year |
| Python | `python/fig1_map.py` | `results/figs/Fig_1.png` | Figure 1 |

`run_all.R` also writes the R version and the packages of the run to `results/sessionInfo.txt`. The
complete run was repeated on 2026-12-02 and reproduced every file of `results/` and `data/derived/`
without a change.

## Data

The methods are described in the manuscript and its Appendix S1. The files, their columns, their
units and their sources are described in `METADATA.md`.

| Folder | Content | Source |
|---|---|---|
| `data/fisheries/` | Total biomass and catch of the three stocks | Stock assessments of the Instituto de Fomento Pesquero (IFOP) of 2020, and the IFOP status report of 2023 for the catch of southern blue whiting |
| `data/climate/` | Niño 3.4 sea surface temperature and Southern Annular Mode index | HadISST1 (Rayner et al. 2003) and Marshall (2003), <https://legacy.bas.ac.uk/met/gjma/sam.html> |
| `data/derived/` | Sea surface temperature of the fishing region, precipitation of southern Chile, smoothed predictors and the dataset of each stock | Written by the steps, from HadISST1 and CRU TS 4.06 (Harris et al. 2020) |
| `data/external/` | Polygon of the Humboldt Current Large Marine Ecosystem and country borders | NOAA LME program and Natural Earth |
| `data/model_templates/` | The model structures that `royama_models()` fits | Authors |
| `figures/` | Silhouettes of the three species, used in Figure 1 | Authors |

The two optional steps read files that are too large to distribute. Their outputs are distributed,
so the rest of the run does not need them.

- HadISST1, `HadISST_sst.nc` (about 485 MB), <https://www.metoffice.gov.uk/hadobs/hadisst/>. Place it
  in `data/external/` or point the environment variable `HADISST_NC` to it.
- CRU TS 4.06 annual precipitation, `pr-annual-mean-timeseries_mean_1901-2021.nc` (about 126 MB), as
  distributed by the Climate Change Knowledge Portal of the World Bank. Place it in
  `data/external/` or point the environment variable `CRU_PRE_NC` to it.

The analysis with the previous form of the lateral effect is kept under the git tag
`v0-linear-lateral`.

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
