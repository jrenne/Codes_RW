# ==============================================================================
# Preliminary estimation of the macro block under the expectations hypothesis
#
# This is a deliberately simple first pass. It estimates the L,S,C,pi transition
# and the affine GDP-growth equation using GDP growth, inflation, and nominal
# yields. Measurement-error standard deviations are fixed below.
#
# Role in the complete-model workflow:
#   This script produces starting/calibration values for the complete PH model,
#   especially:
#     - spec$macro:        persistence and inflation-dynamics coefficients;
#     - spec$gdp_growth:   mu_y0 and the direction of mu_y1;
#     - spec$state_sd:     macro shock standard deviations;
#     - spec$pi_bar_ann and spec$real_rate_bar_ann, through pi_bar and delta_0.
#
# GDP-growth discipline:
#   The 1-year forecast disciplines the expected path of GDP growth, so the
#   artificial variance normalization of mu_y1 is not used in the baseline run.
#   The sparse annual RGDP10 series is excluded from the benchmark.
#
# Output:
#   Results/model/prelim_macro_EH.Rda
#   Results/figures/model/prelim_macro_EH_fit.pdf
# ==============================================================================

rm(list = ls())

source("Scripts/model/functions/prelim_macro_EH_functions.R")

# ------------------------------------------------------------------------------
# User choices
# ------------------------------------------------------------------------------

H <- 120L                                    # 30-year maximum maturity, quarterly
yield_maturities <- c(4L, 8L, 20L, 40L, 80L, 120L)
tips_yield_maturities <- c(20L, 40L, 80L)
inflation_forecast_horizons <- c(CPI1_quarterly = 4L,
                                 CPI10_quarterly = 40L)
gdp_growth_forecast_horizons <- c(RGDP1_quarterly = 4L)

first_date <- as.Date("1997-01-01")         # align with the complete-model sample
last_date <- NULL                           # optional date filter
remove_covid_gdp_outliers <- TRUE           # removes 2020Q2 and 2020Q3 GDP growth

estimate <- TRUE                            # TRUE launches optimization
nb_loops <- 3                               # optimizer loops
methods <- c("nlminb", "Nelder-Mead")       # optimizer(s)
maxit <- c(nlminb = 100,
           "Nelder-Mead" = 2000)            # maximum iterations by optimizer
constrain_dy_variance <- FALSE              # RGDP1 disciplines mu_y1
# Each macro persistence is estimated independently inside macro_phi_bounds.
# Set one of the *_upper values to a finite number only for sensitivity checks.
macro_phi_bounds <- c(-0.995, 0.995)
macro_phi_S_upper <- Inf
macro_phi_C_upper <- Inf
macro_phi_pi_upper <- Inf

# Impose unconditional inflation and the short nominal rate from sample means
# or from user-specified annualized targets. NULL means use the sample average.
# For example, 0.02 is 2 percent per year.
anchor_macro_bars_to_sample <- TRUE
inflation_anchor_name <- "CPI10_quarterly"
inflation_target_ann <- NULL
short_rate_target_ann <- NULL

output_file <- "Results/model/prelim_macro_EH.Rda"
fit_plot_file <- "Results/figures/model/prelim_macro_EH_fit.pdf"
show_yield_loading_plot <- FALSE            # set TRUE only in an interactive session

# Fixed measurement standard deviations, in quarterly-decimal units.
# The GDP-growth measurement error is floored below at
# sd_dy_floor_share * sd(observed dy), to prevent the macro state from fitting
# high-frequency GDP growth too tightly.
sd_dy <- 0.002
sd_dy_floor_share <- 0.5
sd_inflation <- 0.001
sd_short_rate <- 0.001
sd_yields <- 0.001
sd_tips_yields <- 0.0015
sd_inflation_forecasts <- c(CPI1_quarterly = 0.001,
                            CPI10_quarterly = 0.00025)
sd_gdp_growth_forecasts <- 0.002

# ------------------------------------------------------------------------------
# Data and starting values
# ------------------------------------------------------------------------------

data <- load_prelim_macro_EH_data(
  file = "Data/macro_data.Rda",
  yield_maturities = yield_maturities,
  tips_yield_maturities = tips_yield_maturities,
  inflation_forecast_horizons = inflation_forecast_horizons,
  gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
  first_date = first_date,
  last_date = last_date,
  remove_covid_gdp_outliers = remove_covid_gdp_outliers,
  freq = 4
)

Y <- data$Y
meas_sd <- make_prelim_macro_meas_sd(
  Y,
  sd_dy = sd_dy,
  sd_dy_floor_share = sd_dy_floor_share,
  sd_inflation = sd_inflation,
  sd_short_rate = sd_short_rate,
  sd_yields = sd_yields,
  sd_tips_yields = sd_tips_yields,
  sd_inflation_forecasts = sd_inflation_forecasts,
  sd_gdp_growth_forecasts = sd_gdp_growth_forecasts
)

theta_init <- make_initial_theta_prelim_macro_EH(
  Y,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper
)
fixed_bars <- if (isTRUE(anchor_macro_bars_to_sample)) {
  make_prelim_macro_fixed_bars(
    Y,
    use_inflation = TRUE,
    use_short_rate = TRUE,
    inflation_anchor_name = inflation_anchor_name,
    inflation_target_ann = inflation_target_ann,
    short_rate_target_ann = short_rate_target_ann,
    freq = 4
  )
} else {
  NULL
}
theta_init <- apply_prelim_macro_fixed_bars(theta_init, fixed_bars)
objective_init <- loglik_prelim_macro_EH(
  theta = theta_init,
  Y = Y,
  yield_maturities = yield_maturities,
  tips_yield_maturities = tips_yield_maturities,
  inflation_forecast_horizons = inflation_forecast_horizons,
  gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
  meas_sd = meas_sd,
  H = H,
  constrain_dy_variance = constrain_dy_variance,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  fixed_bars = fixed_bars
)

cat("Sample:        ", as.character(min(data$dates)), " to ",
    as.character(max(data$dates)), "\n", sep = "")
cat("Observations:  ", nrow(Y), "\n", sep = "")
cat("Variables:     ", paste(colnames(Y), collapse = ", "), "\n", sep = "")
if (!is.null(fixed_bars)) {
  cat("Fixed macro bars: pi_bar_ann = ",
      signif(4 * fixed_bars$pi_bar, 6),
      ", nominal_short_ann = ",
      signif(4 * fixed_bars$delta_0, 6),
      "\n", sep = "")
  cat("Macro-bar targets: inflation_target_ann = ",
      if (is.null(inflation_target_ann)) "sample" else signif(inflation_target_ann, 6),
      ", short_rate_target_ann = ",
      if (is.null(short_rate_target_ann)) "sample" else signif(short_rate_target_ann, 6),
      "\n", sep = "")
}
cat("Initial objective (-loglik): ", round(objective_init, 4), "\n", sep = "")

# ------------------------------------------------------------------------------
# Estimation
# ------------------------------------------------------------------------------

est <- estimate_prelim_macro_EH(
  theta_init = theta_init,
  Y = Y,
  yield_maturities = yield_maturities,
  tips_yield_maturities = tips_yield_maturities,
  inflation_forecast_horizons = inflation_forecast_horizons,
  gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
  meas_sd = meas_sd,
  H = H,
  constrain_dy_variance = constrain_dy_variance,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  fixed_bars = fixed_bars,
  estimate = estimate,
  nb_loops = nb_loops,
  methods = methods,
  maxit = maxit
)

theta_hat <- est$theta
objective_hat <- loglik_prelim_macro_EH(
  theta = theta_hat,
  Y = Y,
  yield_maturities = yield_maturities,
  tips_yield_maturities = tips_yield_maturities,
  inflation_forecast_horizons = inflation_forecast_horizons,
  gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
  meas_sd = meas_sd,
  H = H,
  constrain_dy_variance = constrain_dy_variance,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  fixed_bars = fixed_bars
)
theta_hat <- apply_prelim_macro_fixed_bars(theta_hat, fixed_bars)

StateSpace <- build_SS_prelim_macro_EH(
  Y = Y,
  theta = theta_hat,
  yield_maturities = yield_maturities,
  tips_yield_maturities = tips_yield_maturities,
  inflation_forecast_horizons = inflation_forecast_horizons,
  gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
  meas_sd = meas_sd,
  H = H,
  constrain_dy_variance = constrain_dy_variance,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  fixed_bars = fixed_bars
)
KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
pars_hat <- StateSpace$model$parameters
fit_plot_file <- plot_prelim_macro_EH_fit(
  Y = Y,
  dates = data$dates,
  KF_out = KF_out,
  output_file = fit_plot_file,
  type = "updated"
)
if (show_yield_loading_plot) {
  yield_loading_plot <- plot_prelim_macro_EH_yield_loadings(
    StateSpace = StateSpace,
    freq = 4,
    maturity_max = H
  )
}

cat("Final objective (-loglik):   ", round(objective_hat, 4), "\n", sep = "")
cat("\nEstimated/preliminary parameters:\n")
print(pars_hat)

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(
  data, Y, meas_sd, theta_init, theta_hat, objective_init, objective_hat,
  StateSpace, KF_out, pars_hat, est, fit_plot_file,
  macro_phi_bounds, macro_phi_S_upper, macro_phi_C_upper, macro_phi_pi_upper,
  anchor_macro_bars_to_sample, inflation_anchor_name,
  inflation_target_ann, short_rate_target_ann,
  fixed_bars,
  file = output_file
)
cat("\nSaved preliminary macro objects to: ", output_file, "\n", sep = "")
cat("Saved fit diagnostics to: ", fit_plot_file, "\n", sep = "")
