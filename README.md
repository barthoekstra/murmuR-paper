# murmuR-paper
[![DOI](https://zenodo.org/badge/1194467651.svg)](https://doi.org/10.5281/zenodo.19823028)

Analysis and figure scripts accompanying the paper:

> **Simulation-informed forecasts of peak nocturnal bird migration events to reduce human-wildlife conflicts**
>
> Bart Hoekstra, Emiel van Loon, Judy Shamoun-Baranes

This repository contains the code to reproduce all analyses and figures presented in the paper. Most scripts depend on the [murmuR](https://github.com/barthoekstra/murmuR) R package for data paths, constants, and model infrastructure.

## Setup

### Install murmuR

```r
# install.packages("remotes")
remotes::install_github("barthoekstra/murmuR@e4456fa3de0481ff0d8ae8417b3c5c89f0af1559")
```

### Configure data path

All scripts expect the data path to be set before running:

```r
library(murmuR)
options(murmuR.data_path = "/path/to/your/data/")
```

### Environmental sampling (Figure 2)

Run from the repository root. The inputs are separate from this repository. For each radar, season and year (2017–2024) the following files are needed under `murmuR.data_path`:

- `model-data/{radar}/{radar}_{year}_{season}.parquet` with hourly densities, solar and radar predictors
- `vpts/{radar}/{year}/{radar}_{year}_{season}.parquet` with density and ground speed per 50 m layer (Den Helder release `dhl-recipe-v1`)
- `processed/tracks/hourly/{fixed,weather}-{radar}-{season}-{year}.rds` with the archived catchment and flight summaries. Use the original flights at 825 hPa, with a 650 km sector for Den Helder in autumn and 400 km elsewhere. New simulations will differ.

```r
# Additional packages: withr, ggplot2, ggdist, ggh4x and ggsci
source("analysis/prepare_sampling.R")
source("analysis/sampling_benchmark.R")
run_sampling_benchmarks()
source("figures/figure_sampling_comparison.R")
```

With the 16 benchmark files in `models/sampling_benchmarks`, only the last line is needed. The figures and paired comparisons go to `models/plots/sampling_benchmark`. `benchmark-low.pdf` uses heights below 300 m. `benchmark.pdf` uses the full profile. The `-rbo` versions include rank-biased overlap (p = 0.9).

For each radar, season and sampling method we selected predictors on the seven training years, then fitted five seeds with the same LightGBM settings (Tweedie, 100 rounds). We scored the same predictions twice. The traffic ratio uses measured traffic on the ten nights selected by predicted density divided by that on the ten nights selected by observed density, within each height range. Rebuild older model tables to include `mtr_low`.

In `comparisons.csv`, differences are Dyn minus the other method, in the units shown in the figure. We averaged paired differences within year and tested all 256 sign changes of the eight annual differences. `p_holm` adjusts for three comparisons per metric and height range. `p_holm_all` covers the 18 comparisons for nights, hours and traffic together. The five seeds are repeats of each fit.

Tested with R 4.6.0, LightGBM 4.6.0, mlr3 1.7.1, mlr3fselect 1.6.0 and DuckDB 1.5.2.

## Repository structure

### `analysis/`

| Script | Description |
|--------|-------------|
| `training.R` | Full training pipeline: initial benchmarks, feature selection, sampling benchmarks, HPO, predictions, variable importance, VPTS visualisations, ROC analysis |
| `benchmark_ibm.R` | IBM simulation runtime benchmark (Appendix) |
| `comparison_roy_et_al.R` | Harmonized comparison with Roy et al. (2025) (Appendix) |
| `sensitivity_nbirds.R` | Predictor stability as a function of IBM population size (Appendix) |

### `figures/`

| Script | Description |
|--------|-------------|
| `figure_sampling_comparison.R` | Comparison of environmental sampling strategies (Figure 2) |
| `figure_pred_vs_obs.R` | Predicted vs. observed bird density scatter plots (Figure 3) |
| `figure_vpts.R` | Vertical profile time series of bird densities (Figure 4) |
| `figure_variable_importance.R` | Variable importance across predictor groups (Figure 5) |
| `figure_cum_mtr_ranked_hours.R` | Cumulative migration traffic by ranked hours |
| `figure_roc_curves.R` | ROC curves for peak night classification |
| `figure_catchment_areas.R` | Radar catchment area map (Appendix) |
| `custom_geom_stripes.R` | Custom ggplot2 geom for alternating background stripes |
