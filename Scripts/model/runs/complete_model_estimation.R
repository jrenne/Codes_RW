# ==============================================================================
# Estimate selected blocks of the complete PH model
#
# The `estimate_blocks` vector below determines which parameters move. The
# same script can estimate macro, government, private-PH, and GDP-growth blocks
# sequentially or jointly.
#
# Output:
#   Results/model/complete_model_estimation.Rda
#   Results/model/complete_best_model.Rda, if the run improves the saved best
#   Results/figures/model/complete_model_estimation_fit.pdf
# ==============================================================================

rm(list = ls())

source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")
Rcpp::sourceCpp("Scripts/model/functions/functions_kalman.cpp")

# ------------------------------------------------------------------------------
# User choices
# ------------------------------------------------------------------------------

H <- 120L                                    # 30-year maximum maturity, quarterly
freq <- 4                                   # quarterly model
first_date <- as.Date("1997-01-01")         # optional date filter
last_date <- NULL                           # optional date filter
dollar_yield_maturities <- c(4L, 8L, 20L, 40L, 80L, 120L)
pi_yield_maturities <- c(20L, 40L, 80L)

best_model_file <- Sys.getenv("RW_COMPLETE_START_MODEL",
                              unset = "Results/model/complete_best_model.Rda")
has_saved_start <- file.exists(best_model_file)
gdp_growth_mode <- match.arg(
  Sys.getenv("RW_GDP_GROWTH_MODE", if (has_saved_start) "saved" else "ols"),
  c("ols", "saved")
)
inflation_trend_mode <- match.arg(
  Sys.getenv("RW_INFLATION_TREND_MODE", if (has_saved_start) "saved" else "preliminary"),
  c("preliminary", "saved")
)
debt_transition_mode <- match.arg(
  Sys.getenv("RW_DEBT_TRANSITION_MODE", if (has_saved_start) "saved" else "preliminary"),
  c("preliminary", "saved")
)
estimate <- Sys.getenv("RW_EVALUATE_COMPLETE_MODEL", "0") != "1"
resume_from_checkpoint <- Sys.getenv("RW_RESUME_COMPLETE_CHECKPOINT", "0") == "1"
print_initial_theta <- FALSE

# Estimate the benchmark parameters jointly by default.
# A fixed inflation weight can be used for the endpoint comparisons.
inflation_deflation_env <- Sys.getenv("RW_INFLATION_DEFLATION")
estimate_blocks <- c("macro", "curvature_shock", "government", "private_PH",
                     "debt_persistence")
if (!nzchar(inflation_deflation_env)) {
  estimate_blocks <- c(estimate_blocks, "inflation_deflation")
}
estimate_blocks_override <- trimws(Sys.getenv("RW_COMPLETE_BLOCKS"))
if (nzchar(estimate_blocks_override)) {
  estimate_blocks <- trimws(strsplit(estimate_blocks_override, ",", fixed = TRUE)[[1L]])
}

private_price_sensitivity_override <- as.numeric(Sys.getenv("RW_PRIVATE_PRICE_SENSITIVITY", "0"))
if (!is.finite(private_price_sensitivity_override) || private_price_sensitivity_override < 0) {
  stop("Invalid RW_PRIVATE_PRICE_SENSITIVITY.")
}
penalized <- Sys.getenv("RW_COMPLETE_PENALTIES", "0") == "1"
log_return_covariance_env <- Sys.getenv(
  "RW_LOG_RETURN_COVARIANCE",
  unset = if (nzchar(Sys.getenv("RW_COMPLETE_START_MODEL"))) "" else "1"
)
if (nzchar(log_return_covariance_env) && !log_return_covariance_env %in% c("0", "1")) {
  stop("RW_LOG_RETURN_COVARIANCE must be 0 or 1.")
}

# These preliminary estimates initialize a fresh complete-model specification.
# Once a compatible best complete model exists, its loadings are preserved so
# that sequential block runs do not undo earlier complete-model improvements.
use_prelim_macro_EH <- TRUE                  # initialize the yield-curve and inflation factors
prelim_macro_EH_file <- "Results/model/prelim_macro_EH.Rda"
# Legacy affine-growth estimates retain the normalization of their macro factors.
refresh_gdp_growth_when_starting_from_best <- FALSE
use_prelim_issuance <- TRUE                 # initialize government supply loadings
prelim_issuance_file <- "Results/model/prelim_gov_issuance_with_TIPS.Rda"
prelim_issuance_fallback_file <- "Results/model/SS_issuance_only_with_TIPS.Rda"
gamma_start <- 1                            # used only without a valid best model

# If this file exists and is compatible with H and freq, it has priority over
# the preliminary macro/issuance initializations above.
start_from_best_model <- TRUE
refresh_prelim_issuance_when_starting_from_best <- FALSE
# Set TRUE only after deliberately re-estimating the preliminary issuance block
# and wanting its new debt profile/TIPS schedule to replace those in the saved
# complete model. A joint government or full run should follow such a refresh.
save_as_best_model <- !nzchar(Sys.getenv("RW_COMPLETE_START_MODEL"))
refresh_selected_parameter_table <- TRUE      # regenerate paper/deck table after saving best model

# The preliminary issuance block estimates the nominal debt-level profile at
# the knots below and one bounded maturity-tilt curvature parameter. The
# complete-model government-loading block can re-estimate both. The TIPS knot
# list is retained only for compatibility checks with saved preliminary files;
# under debt_only mode the TIPS profile is the normalized decreasing isotonic
# projection of the average observed schedule rather than a free knot curve.
# The total-debt factor allocates its
# scale innovation across nominal debt and TIPS using their sample-average
# shares. The indexation factor has zero mean and opposite legs at each maturity.
government_nominal_knots <- c(
  1, 2, 3, 4, 5, 8, 9, 12, 13, 20, 21, 28, 29, 40, 41,
  79, 80, 81, 119, 120
)
government_tips_knots <- c(
  1, 17, 18, 19, 20, 21, 22, 23, 38, 39, 40, 41,
  78, 79, 80, 81, 117, 118, 119, 120
)

# The selected blocks receive one bounded optimizer cycle. Increase these
# controls only after inspecting the resulting holdings, state dynamics, and
# fit diagnostics.
nb_loops <- 1                              # optimizer loops
methods <- c("nlminb", "BFGS")            # optimizers, in this order
maxit_per_parameter <- c(
  nlminb = 3,
  BFGS = 10
)                                           # max iterations per estimated parameter

# Broad economic safeguards for accepting a new best model. Units are shares
# of GDP. These bounds are deliberately much wider than the observed sample;
# their purpose is to catch pathological filtered holdings, not to estimate by
# inequality constraint.
best_model_state_sanity_bounds <- list(
  d_G = c(0.00, 1.50),
  d_P_dollar = c(-0.05, 1.50),
  d_P_pi = c(-0.02, 0.20)
)
best_model_fitted_sanity_bounds <- list(
  d_total_obs = c(0.00, 1.50),
  d_tips_obs = c(-0.005, 0.20),
  Y_PH_dollar = c(-0.05, 1.50),
  Y_PH_pi = c(-0.02, 0.20),
  Y_PH_pi_backcast = c(-0.02, 0.20)
)

share_bounds <- c(0.05, 0.95)               # admissible private PH debt share
rho_bounds <- c(0.50, 0.995)                # admissible private PH persistence
kappa_bounds <- c(0.00, 0.50)               # error-correction loadings
xi_bounds <- c(-20, 20)                     # inflation tilt between nominal/TIPS PH
macro_phi_bounds <- c(-0.995, 0.995)        # admissible macro AR coefficients
macro_phi_S_upper <- Inf                    # set finite only for sensitivity checks
macro_phi_C_upper <- Inf                    # set finite only for sensitivity checks
macro_phi_pi_upper <- Inf                   # set finite only for sensitivity checks
gov_rho_bounds <- c(0.50, 0.995)            # admissible government persistence

ph_tol <- 1e-10                              # PH bond-pricing tolerance
# The price-sensitive extension uses the simultaneous price update.
ph_max_iter <- if (private_price_sensitivity_override > 0) 9000L else 500L
ph_damping <- 1                             # 1 is fastest in current calibration

# Good-deal penalty. The bound is on the square root of the unconditional mean
# of annualized eta_t' Sigma eta_t, using the structural PH price of risk.
good_deal_bound <- 4                        # annualized log-SDF sd bound
good_deal_penalty_weight <- if (penalized) 1e5 else 0             # penalty on squared bound violation

# Anchor long-run inflation and the short nominal rate from sample averages,
# or from user-specified targets, rather than estimating these intercepts
# indirectly. CPI10 is the direct empirical counterpart of long-run expected
# inflation, so it supplies the benchmark inflation mean.
anchor_macro_bars_to_sample <- TRUE
inflation_anchor_name <- "CPI10_quarterly"
inflation_target_ann <- NULL
short_rate_target_ann <- NULL

# Soft penalty on selected unconditional yield means, in annualized percentage
# points. A target_sd_pp of 0.50 means a 50 bp error is one scaled unit before
# multiplying by yield_mean_penalty_weight.
use_yield_mean_penalty <- penalized
yield_mean_penalty_weight <- if (penalized) 1000 else 0
yield_mean_penalty_target_sd_pp <- 0.50
yield_mean_penalty_dollar_maturities <- dollar_yield_maturities
yield_mean_penalty_pi_maturities <- pi_yield_maturities

# Soft penalty on selected unconditional yield standard deviations, in
# annualized percentage points. This complements the point-by-point yield fit
# by disciplining the stationary variability implied by the state dynamics.
use_yield_sd_penalty <- penalized
yield_sd_penalty_weight <- if (penalized) 1000 else 0
yield_sd_penalty_target_sd_pp <- 0.50
yield_sd_penalty_dollar_maturities <- dollar_yield_maturities
yield_sd_penalty_pi_maturities <- pi_yield_maturities

# Soft penalty on the unconditional standard deviations of realized GDP growth
# and its 1-year survey forecast. Without this moment discipline, the
# joint yield/debt filter can fit these relatively noisy series with almost
# constant conditional expectations even when their loadings are nonzero.
use_gdp_sd_penalty <- penalized
gdp_sd_penalty_weight <- if (penalized) 1000 else 0
gdp_sd_penalty_target_sd_pp <- 0.50

# Soft penalty on the unconditional average ILB share in government debt.
# The sample target is mean(ILB debt) / mean(total debt).
use_ilb_share_penalty <- penalized
ilb_share_penalty_weight <- if (penalized) 2000 else 0
ilb_share_penalty_target_sd_fraction <- 0.02

# Soft penalty on the unconditional standard deviation of the short nominal
# rate, in annualized percentage points.
use_short_rate_sd_penalty <- penalized
short_rate_sd_penalty_weight <- if (penalized) 2000 else 0
short_rate_sd_penalty_target_sd_pp <- 0.25

output_file <- "Results/model/complete_model_estimation.Rda"
fit_plot_file <- "Results/figures/model/complete_model_estimation_fit.pdf"
good_deal_plot_file <- "Results/figures/model/complete_model_estimation_good_deal.pdf"
term_premia_plot_file <- "Results/figures/model/complete_model_term_premia_diagnostic.pdf"
debt_stock_fit_plot_file <- "Results/figures/model/complete_model_estimation_debt_stock_fit.pdf"
debt_private_PH_fit_plot_file <- "Results/figures/model/complete_model_estimation_debt_private_PH_fit.pdf"
gov_issuance_fit_main_plot_file <- "Results/figures/model/complete_model_estimation_gov_issuance_fit_main.pdf"
nominal_issuance_fit_supp_plot_file <- "Results/figures/model/complete_model_estimation_nominal_issuance_fit_supplement.pdf"
tips_issuance_fit_supp_plot_file <- "Results/figures/model/complete_model_estimation_tips_issuance_fit_supplement.pdf"
yield_fit_plot_file <- "Results/figures/model/complete_model_estimation_yield_fit.pdf"
macro_survey_fit_plot_file <- "Results/figures/model/complete_model_estimation_macro_survey_fit.pdf"
short_rate_survey_fit_plot_file <- "Results/figures/model/complete_model_estimation_short_rate_survey_fit.pdf"
private_PH_fit_plot_file <- "Results/figures/model/complete_model_estimation_private_PH_fit.pdf"
filtered_states_plot_file <- "Results/figures/model/complete_model_estimation_filtered_states.pdf"
yield_factor_loadings_plot_file <- "Results/figures/model/complete_model_estimation_yield_factor_loadings.pdf"
PH_loading_curves_plot_file <- "Results/figures/model/complete_model_estimation_PH_loading_curves.pdf"

# Fixed measurement standard deviations, in model units.
sd_inflation <- 0.001
sd_short_rate <- 0.001
sd_gdp_growth <- 0.002
sd_yields_dollar <- 0.0005
sd_yields_pi <- 0.001
sd_surveys_inflation <- c(CPI1_quarterly = 0.001,
                          CPI10_quarterly = 0.00025)
sd_surveys_dollar_yields <- 0.00025
sd_surveys_gdp_growth <- 0.002
# RGDP10 is observed only annually and is poorly aligned with the affine GDP
# growth equation in this sample. RGDP1 retains the useful survey discipline.
gdp_growth_survey_horizons <- c(RGDP1_quarterly = 4L)

# Remove only realized GDP growth during the sharp Covid swing. Forecasts,
# inflation, yields, issuance, and debt-stock observations are kept.
dy_exclude_dates <- as.Date(c("2020-04-01", "2020-07-01"))

# Issuance measurement-error calibration. Relevant buckets receive errors
# proportional to average observed issuance; negligible buckets receive tight
# near-zero bands.
issuance_relevance_share <- 0.025
issuance_relative_sd <- 0.20
nominal_min_sd <- 5e-5
tips_min_sd <- 1e-4
nominal_zero_sd <- 2.5e-4
tips_zero_sd <- 1e-4
total_debt_sd <- 0.005
tips_debt_sd <- 0.002

# TIPS issuance is seasonal. The complete model uses a trailing 4-quarter moving
# average for TIPS issuance flows, as in the exploratory issuance-only work.
issuance_tips_ma_window <- 4

# Issuance is measured quarterly through two years, annually through ten years,
# and in five-year residual-maturity groups thereafter. This retains the
# distinct front end without giving the 30-year specification excessive weight.
issuance_dollar_groups <- make_issuance_measurement_groups(
  H, prefix = "iota_dollar", detailed_through = 8L,
  annual_through = 40L, long_group_years = 5L, freq = freq
)
issuance_pi_groups <- make_issuance_measurement_groups(
  H, prefix = "iota_pi", detailed_through = 8L,
  annual_through = 40L, long_group_years = 5L, freq = freq
)

# Private-PH holding proxies from Z.1/TIC. These are useful but approximate
# measurement equations, so the errors are deliberately large.
private_PH_holdings_relative_sd <- 0.30
private_PH_holdings_min_sd <- 0.005        # floor in GDP-share units, not percent
# Before the first annual TIC TIPS-share observation, use the first observed
# Y_PH_pi as a weak pseudo-observation. Its 1.5-percentage-point error remains
# about twice the uncertainty attached to the actual proxy while keeping the
# otherwise unanchored early-sample holdings economically plausible.
include_private_PH_pi_backcast <- TRUE
private_PH_pi_backcast_sd <- 0.015

# ------------------------------------------------------------------------------
# Data, measurement errors, and starting point
# ------------------------------------------------------------------------------

inputs <- make_complete_estimation_inputs(
  H = H,
  freq = freq,
  first_date = first_date,
  last_date = last_date,
  dollar_yield_maturities = dollar_yield_maturities,
  pi_yield_maturities = pi_yield_maturities,
  gdp_growth_survey_horizons = gdp_growth_survey_horizons,
  sd_inflation = sd_inflation,
  sd_short_rate = sd_short_rate,
  sd_gdp_growth = sd_gdp_growth,
  sd_yields_dollar = sd_yields_dollar,
  sd_yields_pi = sd_yields_pi,
  sd_surveys_inflation = sd_surveys_inflation,
  sd_surveys_dollar_yields = sd_surveys_dollar_yields,
  sd_surveys_gdp_growth = sd_surveys_gdp_growth,
  issuance_relevance_share = issuance_relevance_share,
  issuance_relative_sd = issuance_relative_sd,
  nominal_min_sd = nominal_min_sd,
  tips_min_sd = tips_min_sd,
  nominal_zero_sd = nominal_zero_sd,
  tips_zero_sd = tips_zero_sd,
  total_debt_sd = total_debt_sd,
  tips_debt_sd = tips_debt_sd,
  private_PH_holdings_relative_sd = private_PH_holdings_relative_sd,
  private_PH_holdings_min_sd = private_PH_holdings_min_sd,
  private_PH_pi_backcast_sd = private_PH_pi_backcast_sd,
  include_private_PH_pi_backcast = include_private_PH_pi_backcast,
  issuance_tips_ma_window = issuance_tips_ma_window,
  dy_exclude_dates = dy_exclude_dates,
  issuance_dollar_groups = issuance_dollar_groups,
  issuance_pi_groups = issuance_pi_groups
)

base_spec <- make_complete_model_default_spec(H = H, freq = freq)
if (isTRUE(use_prelim_macro_EH)) {
  base_spec <- update_complete_spec_from_prelim_macro_EH(
    spec = base_spec,
    prelim_file = prelim_macro_EH_file
  )
}
if (isTRUE(use_prelim_issuance)) {
  if (!file.exists(prelim_issuance_file) &&
      file.exists(prelim_issuance_fallback_file)) {
    message("Using legacy preliminary issuance file: ",
            prelim_issuance_fallback_file)
    prelim_issuance_file <- prelim_issuance_fallback_file
  }
}
started_from_best_model <- FALSE
best_model_previous_objective <- Inf
best_model_stored_objective <- NA_real_
if (isTRUE(start_from_best_model)) {
  if (file.exists(best_model_file)) {
    best_env <- new.env(parent = emptyenv())
    load(best_model_file, envir = best_env)
    if (exists("spec_best", envir = best_env, inherits = FALSE)) {
      candidate_spec <- get("spec_best", envir = best_env)
      if (!identical(candidate_spec$H, H) || !identical(candidate_spec$freq, freq)) {
        message("Best model file has a different H or freq; using default/preliminary calibration.")
      } else {
        needs_loading_migration <-
          is.null(candidate_spec$gov$lambda_spec) ||
          !identical(candidate_spec$gov$lambda_spec$mode, "debt_only") ||
          is.null(candidate_spec$private$lambda_P_pi_fixed) ||
          length(candidate_spec$private$lambda_P_pi_fixed) != H
        base_spec <- complete_spec_add_missing_fields(candidate_spec)
        if (isTRUE(use_prelim_macro_EH) &&
            isTRUE(refresh_gdp_growth_when_starting_from_best) &&
            is.null(base_spec$gdp_growth$rho)) {
          prelim_macro_spec <- update_complete_spec_from_prelim_macro_EH(
            spec = base_spec,
            prelim_file = prelim_macro_EH_file
          )
          base_spec$gdp_growth <- prelim_macro_spec$gdp_growth
          message("Refreshing the GDP-growth equation from the preliminary macro estimate.")
        }
        if (isTRUE(use_prelim_issuance) &&
            (isTRUE(refresh_prelim_issuance_when_starting_from_best) ||
             isTRUE(needs_loading_migration))) {
          base_spec <- update_complete_spec_from_prelim_issuance(
            spec = base_spec,
            prelim_file = prelim_issuance_file,
            expected_nominal_knots = government_nominal_knots,
            expected_tips_knots = government_tips_knots
          )
          message("Refreshing preliminary issuance inputs in the saved complete model.")
        } else if (isTRUE(use_prelim_issuance)) {
          message("Preserving government and private-ILB loadings from the saved complete model.")
        }
        started_from_best_model <- TRUE
        if (exists("objective_best", envir = best_env, inherits = FALSE)) {
          best_model_stored_objective <- get("objective_best", envir = best_env)
        }
        message("Starting from best complete model: ", best_model_file)
      }
    } else {
      message("Best model file does not contain spec_best; using default/preliminary calibration.")
    }
  } else {
    message("No best complete model found at ", best_model_file,
            "; using default/preliminary calibration.")
  }
}
if (!started_from_best_model && isTRUE(use_prelim_issuance)) {
  base_spec <- update_complete_spec_from_prelim_issuance(
    spec = base_spec,
    prelim_file = prelim_issuance_file,
    expected_nominal_knots = government_nominal_knots,
    expected_tips_knots = government_tips_knots
  )
  message("Initialized fresh complete model from preliminary issuance inputs.")
}
if (!started_from_best_model && !is.null(gamma_start)) {
  base_spec$gamma <- gamma_start
}
if (isTRUE(anchor_macro_bars_to_sample)) {
  base_spec <- anchor_complete_macro_bars_from_sample(
    spec = base_spec,
    Y = inputs$Y,
    measurement_config = inputs$measurement_config,
    freq = freq,
    use_inflation = TRUE,
    use_short_rate = TRUE,
    inflation_anchor_name = inflation_anchor_name,
    inflation_target_ann = inflation_target_ann,
    short_rate_target_ann = short_rate_target_ann
  )
}
# The paper specification is price-inelastic, including when restarting from
# a saved specification. A positive value requires an explicit experiment override.
base_spec$private[["price_sensitivity"]] <- private_price_sensitivity_override
if (nzchar(log_return_covariance_env)) {
  base_spec$log_return_covariance <- log_return_covariance_env == "1"
}
base_spec <- complete_spec_add_missing_fields(base_spec)
if (nzchar(inflation_deflation_env)) {
  base_spec$inflation_deflation <- suppressWarnings(as.numeric(inflation_deflation_env))
  base_spec$inflation_deflation <- inflation_deflation_weight(base_spec)
}
estimate_blocks <- normalize_complete_estimate_blocks(estimate_blocks)
price_sensitivity_run <- private_price_sensitivity_override > 0 ||
  any(c("private_price_sensitivity", "private_price_shape") %in% estimate_blocks)
price_experiment_dir <- Sys.getenv("RW_PRICE_EXPERIMENT_DIR")
deflation_experiment_dir <- Sys.getenv("RW_DEFLATION_EXPERIMENT_DIR")
experiment_dir <- if (nzchar(deflation_experiment_dir)) {
  deflation_experiment_dir
} else if (nzchar(price_experiment_dir)) {
  price_experiment_dir
} else if (price_sensitivity_run) {
  "Results/experiments/private_price_sensitivity"
} else if (!isTRUE(base_spec$log_return_covariance)) {
  "Results/experiments/gross_return_covariance"
} else if (nzchar(inflation_deflation_env) || penalized) {
  "Results/experiments/inflation_deflation"
}
if (!is.null(experiment_dir)) {
  dir.create(experiment_dir, recursive = TRUE, showWarnings = FALSE)
  output_names <- c("output_file", ls(pattern = "_plot_file$"))
  for (output_name in output_names) {
    assign(output_name, file.path(experiment_dir, basename(get(output_name))))
  }
  save_as_best_model <- FALSE
  refresh_selected_parameter_table <- FALSE
}
if (isTRUE(resume_from_checkpoint)) {
  if (!file.exists(output_file)) {
    stop("Cannot resume: estimation checkpoint does not exist at ",
         output_file, call. = FALSE)
  }
  checkpoint_env <- new.env(parent = emptyenv())
  load(output_file, envir = checkpoint_env)
  if (!exists("spec_hat", envir = checkpoint_env, inherits = FALSE)) {
    stop("Cannot resume: checkpoint does not contain spec_hat.", call. = FALSE)
  }
  checkpoint_spec <- get("spec_hat", envir = checkpoint_env)
  if (!identical(checkpoint_spec$H, H) ||
      !identical(checkpoint_spec$freq, freq)) {
    stop("Cannot resume: checkpoint has a different H or frequency.",
         call. = FALSE)
  }
  base_spec <- complete_spec_add_missing_fields(checkpoint_spec)
  if (!price_sensitivity_run && base_spec$private[["price_sensitivity"]] > 0) {
    stop("Cannot resume a positive-sensitivity checkpoint in the zero-sensitivity paper run. ",
         "Use an explicit positive RW_PRIVATE_PRICE_SENSITIVITY override and ",
         "RW_PRICE_EXPERIMENT_DIR for extension diagnostics.", call. = FALSE)
  }
  estimate <- FALSE
  message("Resuming diagnostics from compatible complete-model checkpoint: ",
          output_file)
} else if (identical(gdp_growth_mode, "ols") ||
           identical(inflation_trend_mode, "preliminary") ||
           identical(debt_transition_mode, "preliminary")) {
  yield_proxies <- fit_complete_yield_proxies(inputs)
  if (identical(gdp_growth_mode, "ols")) {
    inputs$gdp_growth_ols <- fit_complete_gdp_growth(inputs, proxies = yield_proxies)
    base_spec <- update_complete_spec_from_growth_ols(base_spec, inputs$gdp_growth_ols)
  }
  if (identical(inflation_trend_mode, "preliminary")) {
    initialize_level <- is.null(base_spec$inflation_trend) &&
      all(c("macro_dynamics", "macro_shocks") %in% normalize_complete_estimate_blocks(estimate_blocks))
    inputs$inflation_trend_preliminary <- fit_complete_inflation_trend(
      inputs, phi_L = if (initialize_level) NULL else base_spec$macro$phi_L,
      pi_bar = base_spec$pi_bar_ann / freq, proxies = yield_proxies
    )
    if (initialize_level) {
      base_spec$macro$phi_L <- inputs$inflation_trend_preliminary$phi_L
      base_spec$state_sd[["L"]] <- inputs$inflation_trend_preliminary$level_innovation_sd
    }
    base_spec <- update_complete_spec_from_inflation_trend(
      base_spec, inputs$inflation_trend_preliminary
    )
  }
  if (identical(debt_transition_mode, "preliminary")) {
    inputs$debt_transition_preliminary <- fit_complete_debt_transition(
      inputs, H, yield_proxies, persistence_bounds = gov_rho_bounds
    )
    base_spec <- update_complete_spec_from_debt_transition(base_spec, inputs$debt_transition_preliminary)
    message(sprintf("Preliminary debt transition: rho0 = %.6f, shock SD = %.6f, %d quarters.",
                    base_spec$debt_transition$rho0, base_spec$debt_transition$innovation_sd,
                    length(base_spec$debt_transition$dates)))
  }
}
yield_mean_penalty_config <- NULL
if (isTRUE(use_yield_mean_penalty)) {
  yield_mean_penalty_config <- make_complete_yield_mean_penalty_config(
    Y = inputs$Y,
    measurement_config = inputs$measurement_config,
    freq = freq,
    dollar_maturities = yield_mean_penalty_dollar_maturities,
    pi_maturities = yield_mean_penalty_pi_maturities,
    target_sd_pp = yield_mean_penalty_target_sd_pp
  )
}
yield_sd_penalty_config <- NULL
if (isTRUE(use_yield_sd_penalty)) {
  yield_sd_penalty_config <- make_complete_yield_sd_penalty_config(
    Y = inputs$Y,
    measurement_config = inputs$measurement_config,
    freq = freq,
    dollar_maturities = yield_sd_penalty_dollar_maturities,
    pi_maturities = yield_sd_penalty_pi_maturities,
    target_sd_pp = yield_sd_penalty_target_sd_pp
  )
}
gdp_sd_penalty_config <- NULL
if (isTRUE(use_gdp_sd_penalty)) {
  gdp_sd_penalty_config <- make_complete_gdp_sd_penalty_config(
    Y = inputs$Y,
    measurement_config = inputs$measurement_config,
    freq = freq,
    target_sd_pp = gdp_sd_penalty_target_sd_pp
  )
}
ilb_share_penalty_config <- NULL
if (isTRUE(use_ilb_share_penalty)) {
  ilb_share_penalty_config <- make_complete_ilb_share_penalty_config(
    Y = inputs$Y,
    target_sd_fraction = ilb_share_penalty_target_sd_fraction
  )
}
short_rate_sd_penalty_config <- NULL
if (isTRUE(use_short_rate_sd_penalty)) {
  short_rate_sd_penalty_config <- make_complete_short_rate_sd_penalty_config(
    Y = inputs$Y,
    measurement_config = inputs$measurement_config,
    freq = freq,
    target_sd_pp = short_rate_sd_penalty_target_sd_pp
  )
}
estimate_blocks <- normalize_complete_estimate_blocks(estimate_blocks)
theta_init <- pack_theta_complete(
  spec = base_spec,
  estimate_blocks = estimate_blocks,
  share_bounds = share_bounds,
  rho_bounds = rho_bounds,
  kappa_bounds = kappa_bounds,
  xi_bounds = xi_bounds,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  gov_rho_bounds = gov_rho_bounds
)
nb_estimated_parameters <- length(theta_init)
maxit <- ceiling(maxit_per_parameter * nb_estimated_parameters)

evaluate_objective <- function(theta) loglik_complete_model(
  theta = theta,
  base_spec = base_spec,
  Y = inputs$Y,
  measurement_config = inputs$measurement_config,
  meas_sd = inputs$meas_sd,
  estimate_blocks = estimate_blocks,
  share_bounds = share_bounds,
  rho_bounds = rho_bounds,
  kappa_bounds = kappa_bounds,
  xi_bounds = xi_bounds,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  gov_rho_bounds = gov_rho_bounds,
  good_deal_bound = good_deal_bound,
  good_deal_penalty_weight = good_deal_penalty_weight,
  yield_mean_penalty_config = yield_mean_penalty_config,
  yield_mean_penalty_weight = yield_mean_penalty_weight,
  yield_sd_penalty_config = yield_sd_penalty_config,
  yield_sd_penalty_weight = yield_sd_penalty_weight,
  gdp_sd_penalty_config = gdp_sd_penalty_config,
  gdp_sd_penalty_weight = gdp_sd_penalty_weight,
  ilb_share_penalty_config = ilb_share_penalty_config,
  ilb_share_penalty_weight = ilb_share_penalty_weight,
  short_rate_sd_penalty_config = short_rate_sd_penalty_config,
  short_rate_sd_penalty_weight = short_rate_sd_penalty_weight,
  ph_tol = ph_tol,
  ph_max_iter = ph_max_iter,
  ph_damping = ph_damping
)
objective_init <- evaluate_objective(theta_init)
if (isTRUE(estimate) && !is.null(base_spec$debt_transition) &&
    (!is.finite(objective_init) || objective_init >= 1e11) && "log_gamma" %in% names(theta_init)) {
  # A legacy equilibrium can be an infeasible starting point after changing
  # the transition. Try smaller starting values of the free risk aversion.
  for (multiplier in c(0.6, 0.35, 0.15)) {
    trial <- theta_init
    trial[["log_gamma"]] <- trial[["log_gamma"]] + log(multiplier)
    trial_objective <- evaluate_objective(trial)
    if (is.finite(trial_objective) && trial_objective < 1e11) {
      theta_init <- trial
      objective_init <- trial_objective
      message("Found a feasible starting value of risk aversion: ", exp(trial[["log_gamma"]]))
      break
    }
  }
}
if (!is.finite(objective_init) || objective_init >= 1e11) {
  stop("The starting specification does not have a finite equilibrium likelihood. ",
       "Use a feasible starting specification or estimate risk aversion jointly.", call. = FALSE)
}
objective_init_components <- decompose_complete_objective(
  theta = theta_init,
  base_spec = base_spec,
  Y = inputs$Y,
  measurement_config = inputs$measurement_config,
  meas_sd = inputs$meas_sd,
  estimate_blocks = estimate_blocks,
  share_bounds = share_bounds,
  rho_bounds = rho_bounds,
  kappa_bounds = kappa_bounds,
  xi_bounds = xi_bounds,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  gov_rho_bounds = gov_rho_bounds,
  good_deal_bound = good_deal_bound,
  good_deal_penalty_weight = good_deal_penalty_weight,
  yield_mean_penalty_config = yield_mean_penalty_config,
  yield_mean_penalty_weight = yield_mean_penalty_weight,
  yield_sd_penalty_config = yield_sd_penalty_config,
  yield_sd_penalty_weight = yield_sd_penalty_weight,
  gdp_sd_penalty_config = gdp_sd_penalty_config,
  gdp_sd_penalty_weight = gdp_sd_penalty_weight,
  ilb_share_penalty_config = ilb_share_penalty_config,
  ilb_share_penalty_weight = ilb_share_penalty_weight,
  short_rate_sd_penalty_config = short_rate_sd_penalty_config,
  short_rate_sd_penalty_weight = short_rate_sd_penalty_weight,
  ph_tol = ph_tol,
  ph_max_iter = ph_max_iter,
  ph_damping = ph_damping
)
if (isTRUE(started_from_best_model) &&
    identical(base_spec$gdp_growth, candidate_spec$gdp_growth) &&
    identical(base_spec$state_sd["g"], candidate_spec$state_sd["g"]) &&
    identical(base_spec$inflation_trend, candidate_spec$inflation_trend) &&
    identical(base_spec$debt_transition, candidate_spec$debt_transition)) {
  # The objective stored in the best-model file may have been computed under
  # older measurement-error settings, data windows, penalties, or measurement
  # groups. Compare the current run with the same specification recomputed
  # under the current settings instead.
  best_model_previous_objective <- objective_init
}

cat("Sample:        ", as.character(min(inputs$obs$dates)), " to ",
    as.character(max(inputs$obs$dates)), "\n", sep = "")
cat("Y dimension:   ", nrow(inputs$Y), " x ", ncol(inputs$Y), "\n", sep = "")
cat("Initial objective (penalized -loglik): ",
    signif(objective_init, 6), "\n", sep = "")
cat("Initial objective decomposition:\n")
print(unlist(objective_init_components))
if (isTRUE(started_from_best_model) && is.finite(best_model_stored_objective)) {
  cat("Stored best objective: ", signif(best_model_stored_objective, 6), "\n", sep = "")
}
if (!is.null(inputs$gdp_growth_ols)) {
  growth_ols <- inputs$gdp_growth_ols
  cat("Preliminary GDP growth regression (", length(growth_ols$dates),
      " quarters, quarterly decimal units):\n", sep = "")
  print(c(growth_ols$transition[c("intercept", "rho")], as.list(growth_ols$transition$beta),
          innovation_sd = growth_ols$innovation_sd))
}
if (!is.null(inputs$inflation_trend_preliminary)) {
  prelim_inflation <- inputs$inflation_trend_preliminary
  cat("Preliminary inflation trend (", length(prelim_inflation$inflation_dates),
      " inflation transitions, ", length(prelim_inflation$survey_dates),
      " ten-year SPF observations):\n", sep = "")
  print(c(unlist(prelim_inflation$transition), phi_L = prelim_inflation$phi_L,
          gap_innovation_sd = prelim_inflation$innovation_sd,
          survey_error_sd = prelim_inflation$survey_sd))
}
gamma_init <- if ("log_gamma" %in% names(theta_init)) exp(theta_init[["log_gamma"]]) else base_spec$gamma
cat("Initial gamma:  ", signif(gamma_init, 6), "\n", sep = "")
cat("Initial inflation deflation weight: ", signif(base_spec$inflation_deflation, 6),
    "\n", sep = "")
cat("Macro bars:     pi_bar_ann = ", signif(base_spec$pi_bar_ann, 6),
    ", real_rate_bar_ann = ", signif(base_spec$real_rate_bar_ann, 6),
    "\n", sep = "")
if (isTRUE(anchor_macro_bars_to_sample)) {
  cat("Macro-bar targets: inflation_target_ann = ",
      if (is.null(inflation_target_ann)) "sample" else signif(inflation_target_ann, 6),
      ", short_rate_target_ann = ",
      if (is.null(short_rate_target_ann)) "sample" else signif(short_rate_target_ann, 6),
      "\n", sep = "")
}
if (!is.null(yield_mean_penalty_config)) {
  cat("Yield-mean penalty obs: ",
      paste(yield_mean_penalty_config$obs_names, collapse = ", "),
      " ; weight = ", yield_mean_penalty_weight,
      " ; target sd = ", yield_mean_penalty_target_sd_pp,
      " pp\n", sep = "")
}
if (!is.null(yield_sd_penalty_config)) {
  cat("Yield-SD penalty obs: ",
      paste(yield_sd_penalty_config$obs_names, collapse = ", "),
      " ; weight = ", yield_sd_penalty_weight,
      " ; target sd = ", yield_sd_penalty_target_sd_pp,
      " pp\n", sep = "")
}
if (!is.null(gdp_sd_penalty_config)) {
  cat("GDP-growth SD penalty obs: ",
      paste(gdp_sd_penalty_config$obs_names, collapse = ", "),
      " ; weight = ", gdp_sd_penalty_weight,
      " ; target sd = ", gdp_sd_penalty_target_sd_pp,
      " pp\n", sep = "")
}
if (!is.null(ilb_share_penalty_config)) {
  cat("ILB-share penalty target: ",
      signif(ilb_share_penalty_config$sample_share, 6),
      " ; weight = ", ilb_share_penalty_weight,
      " ; target sd = ", ilb_share_penalty_target_sd_fraction,
      "\n", sep = "")
}
if (!is.null(short_rate_sd_penalty_config)) {
  cat("Short-rate SD penalty target: ",
      signif(short_rate_sd_penalty_config$sample_sd_pp, 6),
      " pp ; weight = ", short_rate_sd_penalty_weight,
      " ; target sd = ", short_rate_sd_penalty_target_sd_pp,
      " pp\n", sep = "")
}
cat("Estimate blocks after expanding bundles: ",
    paste(estimate_blocks, collapse = ", "), "\n", sep = "")
cat("Number of estimated parameters: ", nb_estimated_parameters, "\n", sep = "")
cat("Optimizer maxit: ",
    paste(paste0(names(maxit), "=", maxit), collapse = ", "),
    "\n", sep = "")
cat("Parameters optimized in this run:\n")
print(complete_parameter_block_map(base_spec)[estimate_blocks])
if (isTRUE(print_initial_theta)) {
  cat("Initial transformed theta:\n")
  print(theta_init)
}

# ------------------------------------------------------------------------------
# Estimation
# ------------------------------------------------------------------------------

est <- estimate_complete_model(
  theta_init = theta_init,
  base_spec = base_spec,
  Y = inputs$Y,
  measurement_config = inputs$measurement_config,
  meas_sd = inputs$meas_sd,
  estimate_blocks = estimate_blocks,
  estimate = estimate,
  share_bounds = share_bounds,
  rho_bounds = rho_bounds,
  kappa_bounds = kappa_bounds,
  xi_bounds = xi_bounds,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  gov_rho_bounds = gov_rho_bounds,
  nb_loops = nb_loops,
  methods = methods,
  maxit = maxit,
  good_deal_bound = good_deal_bound,
  good_deal_penalty_weight = good_deal_penalty_weight,
  yield_mean_penalty_config = yield_mean_penalty_config,
  yield_mean_penalty_weight = yield_mean_penalty_weight,
  yield_sd_penalty_config = yield_sd_penalty_config,
  yield_sd_penalty_weight = yield_sd_penalty_weight,
  gdp_sd_penalty_config = gdp_sd_penalty_config,
  gdp_sd_penalty_weight = gdp_sd_penalty_weight,
  ilb_share_penalty_config = ilb_share_penalty_config,
  ilb_share_penalty_weight = ilb_share_penalty_weight,
  short_rate_sd_penalty_config = short_rate_sd_penalty_config,
  short_rate_sd_penalty_weight = short_rate_sd_penalty_weight,
  ph_tol = ph_tol,
  ph_max_iter = ph_max_iter,
  ph_damping = ph_damping
)

theta_hat <- est$theta
objective_hat <- evaluate_objective(theta_hat)

spec_hat <- update_complete_spec(
  theta = theta_hat,
  base_spec = base_spec,
  estimate_blocks = estimate_blocks,
  share_bounds = share_bounds,
  rho_bounds = rho_bounds,
  kappa_bounds = kappa_bounds,
  xi_bounds = xi_bounds,
  macro_phi_bounds = macro_phi_bounds,
  macro_phi_S_upper = macro_phi_S_upper,
  macro_phi_C_upper = macro_phi_C_upper,
  macro_phi_pi_upper = macro_phi_pi_upper,
  gov_rho_bounds = gov_rho_bounds
)

cat("Final objective (penalized -loglik):   ",
    signif(objective_hat, 6), "\n", sep = "")
cat("\nEstimated PH parameters:\n")
print(list(
  gamma = spec_hat$gamma,
  inflation_deflation = spec_hat$inflation_deflation,
  price_sensitivity = spec_hat$private[["price_sensitivity"]],
  price_sensitivity_beta = spec_hat$private$price_sensitivity_beta,
  private_share = spec_hat$private$share,
  rho_P = spec_hat$private$rho,
  kappa_P = spec_hat$private$kappa,
  xi_P = spec_hat$private$xi_pi,
  sd_d_P = spec_hat$state_sd[c("d_P_dollar", "d_P_pi")],
  lambda_P_dollar_beta = spec_hat$private$lambda_P_dollar_beta,
  lambda_P_pi_profile = c(
    mean_maturity_quarters = sum(seq_len(spec_hat$H) *
      spec_hat$private$lambda_P_pi_fixed),
    short_share_h1_h4 = sum(spec_hat$private$lambda_P_pi_fixed[1:4])
  )
))

model_hat <- make_complete_model_from_spec(spec_hat)
solved_hat <- solve_complete_model(
  model = model_hat,
  use_eh_only = FALSE,
  tol = ph_tol,
  max_iter = ph_max_iter,
  damping = ph_damping,
  accelerate = TRUE
)
good_deal_penalty_hat <- compute_complete_good_deal_penalty(
  model_solved = solved_hat,
  bound = good_deal_bound,
  penalty_weight = good_deal_penalty_weight
)
yield_mean_penalty_hat <- compute_complete_yield_mean_penalty(
  model_solved = solved_hat,
  Y = inputs$Y,
  measurement_config = inputs$measurement_config,
  penalty_config = yield_mean_penalty_config,
  penalty_weight = yield_mean_penalty_weight
)
yield_sd_penalty_hat <- compute_complete_yield_sd_penalty(
  model_solved = solved_hat,
  Y = inputs$Y,
  measurement_config = inputs$measurement_config,
  penalty_config = yield_sd_penalty_config,
  penalty_weight = yield_sd_penalty_weight
)
gdp_sd_penalty_hat <- compute_complete_gdp_sd_penalty(
  model_solved = solved_hat,
  Y = inputs$Y,
  measurement_config = inputs$measurement_config,
  penalty_config = gdp_sd_penalty_config,
  penalty_weight = gdp_sd_penalty_weight
)
ilb_share_penalty_hat <- compute_complete_ilb_share_penalty(
  model_solved = solved_hat,
  penalty_config = ilb_share_penalty_config,
  penalty_weight = ilb_share_penalty_weight
)
short_rate_sd_penalty_hat <- compute_complete_short_rate_sd_penalty(
  model_solved = solved_hat,
  measurement_config = inputs$measurement_config,
  penalty_config = short_rate_sd_penalty_config,
  penalty_weight = short_rate_sd_penalty_weight
)
cat("\nGood-deal diagnostic at final parameters:\n")
print(list(
  bound = good_deal_bound,
  annualized_root_mean_q =
    good_deal_penalty_hat$unconditional$annualized_root_mean_q,
  annualized_mean_q = good_deal_penalty_hat$unconditional$annualized_mean_q,
  excess_sq = good_deal_penalty_hat$excess_sq,
  penalty = good_deal_penalty_hat$penalty
))
cat("\nUnconditional yield-mean diagnostic at final parameters:\n")
print(list(
  raw = yield_mean_penalty_hat$penalty_raw,
  penalty = yield_mean_penalty_hat$penalty,
  details = yield_mean_penalty_hat$details
))
cat("\nUnconditional yield-SD diagnostic at final parameters:\n")
print(list(
  raw = yield_sd_penalty_hat$penalty_raw,
  penalty = yield_sd_penalty_hat$penalty,
  details = yield_sd_penalty_hat$details
))
cat("\nUnconditional GDP-growth SD diagnostic at final parameters:\n")
print(list(
  raw = gdp_sd_penalty_hat$penalty_raw,
  penalty = gdp_sd_penalty_hat$penalty,
  details = gdp_sd_penalty_hat$details
))
cat("\nUnconditional ILB-share diagnostic at final parameters:\n")
print(list(
  raw = ilb_share_penalty_hat$penalty_raw,
  penalty = ilb_share_penalty_hat$penalty,
  details = ilb_share_penalty_hat$details
))
cat("\nUnconditional short-rate SD diagnostic at final parameters:\n")
print(list(
  raw = short_rate_sd_penalty_hat$penalty_raw,
  penalty = short_rate_sd_penalty_hat$penalty,
  details = short_rate_sd_penalty_hat$details
))
StateSpace <- build_SS_complete(
  Y = inputs$Y,
  model_solved = solved_hat,
  measurement_config = inputs$measurement_config,
  meas_sd = inputs$meas_sd
)
KF_out <- KF_filter_cpp(as.matrix(inputs$Y), StateSpace)
candidate_sanity <- assess_complete_candidate_sanity(
  KF_out = KF_out,
  StateSpace = StateSpace,
  state_names = spec_hat$state_names,
  state_bounds = best_model_state_sanity_bounds,
  fitted_bounds = best_model_fitted_sanity_bounds
)
cat("\nBest-model economic sanity checks:\n")
print(candidate_sanity$state_ranges, row.names = FALSE)
print(candidate_sanity$fitted_ranges, row.names = FALSE)
cat("Sanity checks passed: ", candidate_sanity$passed, "\n", sep = "")

# Save the estimated core before producing optional diagnostics. This keeps a
# recoverable estimate if a downstream plotting routine fails.
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
checkpoint_complete <- TRUE
save(
  inputs, base_spec, spec_hat, theta_init, theta_hat, objective_init,
  objective_hat, estimate_blocks, StateSpace, KF_out,
  best_model_state_sanity_bounds, best_model_fitted_sanity_bounds,
  candidate_sanity,
  checkpoint_complete,
  file = output_file
)
fit_plot_file <- plot_complete_model_fit(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = fit_plot_file,
  type = "updated",
  panels_per_page = 12
)
states_good_deal <- extract_complete_current_states(
  KF_out = KF_out,
  StateSpace = StateSpace,
  type = "updated"
)
good_deal_path_hat <- compute_complete_good_deal_diagnostics(
  model_solved = solved_hat,
  states = states_good_deal
)
good_deal_plot_file <- plot_complete_good_deal_diagnostics(
  good_deal = good_deal_path_hat,
  dates = inputs$obs$dates,
  output_file = good_deal_plot_file
)
term_premia_hat <- compute_complete_term_premia(
  spec = spec_hat,
  KF_out = KF_out,
  StateSpace = StateSpace,
  Y = inputs$Y,
  dates = inputs$obs$dates,
  ph_tol = ph_tol,
  ph_max_iter = ph_max_iter,
  ph_damping = ph_damping
)
term_premia_plot_file <- plot_complete_term_premia(
  term_premia = term_premia_hat,
  output_file = term_premia_plot_file
)
yield_factor_loadings_plot_file <- plot_complete_yield_factor_loadings(
  model_solved = solved_hat,
  output_file = yield_factor_loadings_plot_file
)
PH_loading_curves_plot_file <- plot_complete_PH_loading_curves(
  model_solved = solved_hat,
  output_file = PH_loading_curves_plot_file
)
debt_stock_fit_plot_file <- plot_complete_debt_stock_fit(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = debt_stock_fit_plot_file,
  type = "updated"
)
gov_issuance_fit_main_plot_file <- plot_complete_gov_issuance_fit_main(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = gov_issuance_fit_main_plot_file,
  type = "updated"
)
nominal_issuance_fit_supp_plot_file <- plot_complete_issuance_fit_supplement(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = nominal_issuance_fit_supp_plot_file,
  prefix = "iota_dollar",
  title_prefix = "Nominal",
  # The main figure now reports aggregates, so retain every underlying
  # measurement equation in the detailed supplement.
  exclude_series = character(0),
  type = "updated"
)
tips_issuance_fit_supp_plot_file <- plot_complete_issuance_fit_supplement(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = tips_issuance_fit_supp_plot_file,
  prefix = "iota_pi",
  title_prefix = "Inflation-indexed",
  exclude_series = character(0),
  type = "updated"
)
yield_fit_plot_file <- plot_complete_yield_fit(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = yield_fit_plot_file,
  type = "updated"
)
macro_survey_fit_plot_file <- plot_complete_macro_survey_fit(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = macro_survey_fit_plot_file,
  type = "updated"
)
short_rate_survey_fit_plot_file <- plot_complete_short_rate_survey_fit(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = short_rate_survey_fit_plot_file,
  type = "updated"
)
private_PH_fit_plot_file <- plot_complete_private_PH_fit(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = private_PH_fit_plot_file,
  type = "updated"
)
debt_private_PH_fit_plot_file <- plot_complete_debt_and_private_PH_fit(
  Y = inputs$Y,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = debt_private_PH_fit_plot_file,
  type = "updated"
)
filtered_states_plot_file <- plot_complete_filtered_states(
  spec = spec_hat,
  dates = inputs$obs$dates,
  KF_out = KF_out,
  output_file = filtered_states_plot_file,
  type = "updated"
)

best_model_updated <- FALSE
if (isTRUE(save_as_best_model)) {
  valid_best_candidate <- is.finite(objective_hat) && objective_hat < 1e11 &&
    is.list(KF_out) && is.finite(KF_out$loglik) &&
    isTRUE(candidate_sanity$passed)
  should_save_best <- isTRUE(valid_best_candidate) &&
    (!file.exists(best_model_file) ||
       objective_hat < best_model_previous_objective)
  if (isTRUE(should_save_best)) {
    spec_best <- spec_hat
    theta_best <- theta_hat
    objective_best <- objective_hat
    estimate_blocks_best <- estimate_blocks
    timestamp_best <- Sys.time()
    source_run_file <- "Scripts/model/runs/complete_model_estimation.R"
    dir.create(dirname(best_model_file), recursive = TRUE, showWarnings = FALSE)
    save(
      inputs, spec_best, theta_best, objective_best, estimate_blocks_best,
      StateSpace, KF_out, fit_plot_file, good_deal_plot_file,
      term_premia_plot_file, debt_stock_fit_plot_file,
      debt_private_PH_fit_plot_file,
      gov_issuance_fit_main_plot_file,
      nominal_issuance_fit_supp_plot_file, tips_issuance_fit_supp_plot_file,
      yield_fit_plot_file,
      macro_survey_fit_plot_file, short_rate_survey_fit_plot_file,
      private_PH_fit_plot_file, filtered_states_plot_file,
      yield_factor_loadings_plot_file, PH_loading_curves_plot_file,
      anchor_macro_bars_to_sample, inflation_anchor_name,
      inflation_target_ann,
      short_rate_target_ann,
      dollar_yield_maturities, pi_yield_maturities,
      use_yield_mean_penalty, yield_mean_penalty_weight,
      yield_mean_penalty_target_sd_pp, yield_mean_penalty_dollar_maturities,
      yield_mean_penalty_pi_maturities, yield_mean_penalty_config,
      yield_mean_penalty_hat,
      use_yield_sd_penalty, yield_sd_penalty_weight,
      yield_sd_penalty_target_sd_pp, yield_sd_penalty_dollar_maturities,
      yield_sd_penalty_pi_maturities, yield_sd_penalty_config,
      yield_sd_penalty_hat,
      use_gdp_sd_penalty, gdp_sd_penalty_weight,
      gdp_sd_penalty_target_sd_pp, gdp_sd_penalty_config,
      gdp_sd_penalty_hat,
      share_bounds, rho_bounds, kappa_bounds, xi_bounds,
      use_ilb_share_penalty, ilb_share_penalty_weight,
      ilb_share_penalty_target_sd_fraction, ilb_share_penalty_config,
      ilb_share_penalty_hat,
      use_short_rate_sd_penalty, short_rate_sd_penalty_weight,
      short_rate_sd_penalty_target_sd_pp, short_rate_sd_penalty_config,
      short_rate_sd_penalty_hat,
      best_model_state_sanity_bounds, best_model_fitted_sanity_bounds,
      candidate_sanity,
      nb_estimated_parameters, maxit_per_parameter, maxit,
      objective_init_components,
      timestamp_best, source_run_file,
      file = best_model_file
    )
    best_model_updated <- TRUE
    message("Saved best complete model to: ", best_model_file)
    if (isTRUE(refresh_selected_parameter_table)) {
      parameter_table_env <- new.env(parent = globalenv())
      sys.source(
        "Scripts/model/runs/post_estimation_selected_parameter_table.R",
        envir = parameter_table_env
      )
    }
  } else if (!isTRUE(valid_best_candidate)) {
    message("Refusing to save an invalid best-model candidate: objective = ",
            objective_hat, ".")
  } else {
    message("Kept existing best complete model because objective ",
            round(objective_hat, 4), " did not improve on ",
            round(best_model_previous_objective, 4), ".")
  }
}

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(
  inputs, base_spec, spec_hat, theta_init, theta_hat, objective_init,
  objective_hat, estimate_blocks, share_bounds, rho_bounds,
  kappa_bounds, xi_bounds,
  macro_phi_bounds, macro_phi_S_upper, macro_phi_C_upper, macro_phi_pi_upper,
  gov_rho_bounds,
  use_prelim_macro_EH, prelim_macro_EH_file,
  gdp_growth_mode, inflation_trend_mode,
  refresh_gdp_growth_when_starting_from_best,
  use_prelim_issuance, prelim_issuance_file, prelim_issuance_fallback_file,
  start_from_best_model, started_from_best_model, best_model_file,
  refresh_prelim_issuance_when_starting_from_best,
  save_as_best_model, best_model_updated,
  refresh_selected_parameter_table,
  best_model_state_sanity_bounds, best_model_fitted_sanity_bounds,
  candidate_sanity,
  best_model_previous_objective, best_model_stored_objective,
  government_nominal_knots, government_tips_knots,
  gamma_start,
  good_deal_bound, good_deal_penalty_weight, good_deal_penalty_hat,
  anchor_macro_bars_to_sample, inflation_anchor_name,
  inflation_target_ann, short_rate_target_ann,
  dollar_yield_maturities, pi_yield_maturities,
  use_yield_mean_penalty, yield_mean_penalty_weight,
  yield_mean_penalty_target_sd_pp, yield_mean_penalty_dollar_maturities,
  yield_mean_penalty_pi_maturities, yield_mean_penalty_config,
  yield_mean_penalty_hat,
  use_yield_sd_penalty, yield_sd_penalty_weight,
  yield_sd_penalty_target_sd_pp, yield_sd_penalty_dollar_maturities,
  yield_sd_penalty_pi_maturities, yield_sd_penalty_config,
  yield_sd_penalty_hat,
  use_gdp_sd_penalty, gdp_sd_penalty_weight,
  gdp_sd_penalty_target_sd_pp, gdp_sd_penalty_config,
  gdp_sd_penalty_hat,
  use_ilb_share_penalty, ilb_share_penalty_weight,
  ilb_share_penalty_target_sd_fraction, ilb_share_penalty_config,
  ilb_share_penalty_hat,
  use_short_rate_sd_penalty, short_rate_sd_penalty_weight,
  short_rate_sd_penalty_target_sd_pp, short_rate_sd_penalty_config,
  short_rate_sd_penalty_hat,
  nb_estimated_parameters, maxit_per_parameter, maxit,
  sd_inflation, sd_short_rate, sd_gdp_growth,
  sd_yields_dollar, sd_yields_pi,
  sd_surveys_inflation, sd_surveys_dollar_yields, sd_surveys_gdp_growth,
  gdp_growth_survey_horizons,
  dy_exclude_dates,
  total_debt_sd, tips_debt_sd,
  private_PH_holdings_relative_sd, private_PH_holdings_min_sd,
  include_private_PH_pi_backcast, private_PH_pi_backcast_sd,
  issuance_tips_ma_window,
  issuance_dollar_groups, issuance_pi_groups,
  ph_tol, ph_max_iter, ph_damping, est, StateSpace,
  KF_out, fit_plot_file, good_deal_plot_file, term_premia_plot_file,
  debt_stock_fit_plot_file, debt_private_PH_fit_plot_file,
  gov_issuance_fit_main_plot_file,
  nominal_issuance_fit_supp_plot_file, tips_issuance_fit_supp_plot_file,
  yield_fit_plot_file,
  macro_survey_fit_plot_file, short_rate_survey_fit_plot_file,
  private_PH_fit_plot_file, filtered_states_plot_file,
  yield_factor_loadings_plot_file, PH_loading_curves_plot_file,
  good_deal_path_hat, term_premia_hat,
  file = output_file
)
cat("\nSaved complete-model estimate to: ", output_file, "\n", sep = "")
cat("Saved fit diagnostics to: ", fit_plot_file, "\n", sep = "")
cat("Saved good-deal diagnostics to: ", good_deal_plot_file, "\n", sep = "")
cat("Saved term-premia figure to: ", term_premia_plot_file, "\n", sep = "")
cat("Saved debt-stock fit figure to: ", debt_stock_fit_plot_file, "\n", sep = "")
cat("Saved debt/private-PH fit figure to: ",
    debt_private_PH_fit_plot_file, "\n", sep = "")
cat("Saved government issuance fit figure to: ",
    gov_issuance_fit_main_plot_file, "\n", sep = "")
cat("Saved supplemental nominal issuance fit figure to: ",
    nominal_issuance_fit_supp_plot_file, "\n", sep = "")
cat("Saved supplemental TIPS issuance fit figure to: ",
    tips_issuance_fit_supp_plot_file, "\n", sep = "")
cat("Saved yield fit figure to: ",
    yield_fit_plot_file, "\n", sep = "")
cat("Saved macro/survey fit figure to: ",
    macro_survey_fit_plot_file, "\n", sep = "")
cat("Saved short-rate/survey fit figure to: ",
    short_rate_survey_fit_plot_file, "\n", sep = "")
cat("Saved private PH fit figure to: ",
    private_PH_fit_plot_file, "\n", sep = "")
cat("Saved filtered-states figure to: ",
    filtered_states_plot_file, "\n", sep = "")
cat("Saved yield-factor loading figure to: ",
    yield_factor_loadings_plot_file, "\n", sep = "")
cat("Saved PH loading-curve figure to: ",
    PH_loading_curves_plot_file, "\n", sep = "")
