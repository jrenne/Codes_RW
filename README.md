# Debt Maturity, Inflation Indexation, and the Yield Curve

Replication code for Jean-Paul Renne and Lisa Wenger. The estimation sample
ends in 2026Q1.

## Reproduce the results

The scripts use the data and the saved estimate included in this repository.
They were tested with R 4.5.1. Install the R packages below and use a C++
compiler compatible with R.

```r
install.packages(c("Rcpp", "RcppEigen", "optimx", "ggplot2", "dplyr",
                   "tidyr", "zoo", "scales"))
```

Run these commands from the repository root:

```sh
RW_EVALUATE_COMPLETE_MODEL=1 Rscript Scripts/model/runs/complete_model_estimation.R
Rscript Scripts/model/runs/post_estimation_all.R
RW_PH_PLOT_DIR=Results/figures/model Rscript Scripts/figures/runs/plot_ph_holding_proxies.R
```

The first command evaluates the likelihood at the saved parameters and writes
the estimation figures. The second runs the yield and debt-management
exercises. The last plots the investor holdings proxies. Tables and figures
are written to `Results/tables/model/` and `Results/figures/model/`.

## Estimation and data

To rerun the optimizer, run `complete_model_estimation.R` without setting
`RW_EVALUATE_COMPLETE_MODEL`. It starts from the saved model. The two
preliminary estimation scripts and their saved estimates are included.
See [preliminary estimates](Scripts/model/README_preliminary_blocks.md)
for the starting values and calibrations.

`Data/` holds the frozen estimation inputs and the series used to draw
the figures. The main inputs combine Treasury auction records, Federal
Reserve yield curves and Financial Accounts, Treasury International
Capital data, macroeconomic series, and Survey of Professional Forecasters
forecasts. `Scripts/data/` and `Data/load_*.R` contain the data construction
code. Rebuilding the inputs requires the original source files and, for
FRED downloads, an API key.
