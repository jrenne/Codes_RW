# Debt Maturity, Inflation Indexation, and the Yield Curve

Replication package for the paper by Jean-Paul Renne and Lisa Wenger.

## Reproduce the results

Replication uses R, a C++ compiler, and the packages below. The commands
were run with R 4.5.1.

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

These commands use the paper's saved estimates to evaluate the likelihood
and reproduce the figures and table inputs. Tables and figures are written
to `Results/tables/model/` and `Results/figures/model/`.

## Re-estimate the model

Run `Rscript Scripts/model/runs/complete_model_estimation.R` to re-estimate
the model from the saved parameter values. The preliminary estimation scripts
and calibrations are described in [Preliminary estimates](Scripts/model/README_preliminary_blocks.md).

## Data and license

The package includes the prepared estimation inputs and the series used in
the figures. [Data sources and construction](DATA.md)

The original replication code and documentation are released under the
[MIT License](LICENSE). Data remain subject to the applicable terms of their
original providers.
