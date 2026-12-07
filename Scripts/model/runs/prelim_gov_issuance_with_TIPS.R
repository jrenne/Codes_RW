# Run the preliminary government-issuance state-space model.
#
# This file is intentionally short: all reusable machinery lives in
# Scripts/model/functions/SS_issuance_only_with_TIPS_functions.R.
#
# Role in the complete-model workflow:
#   This is a preliminary government-debt block. Its purpose is to estimate
#   the parsimonious nominal debt-level profile and one monotone maturity-tilt
#   curvature parameter, and construct the remaining
#   government debt-schedule loadings:
#     - decreasing nominal and TIPS debt-level profiles;
#     - a monotone, zero-sum nominal maturity tilt;
#     - benchmark-share TIPS debt loadings based on the decreasing isotonic
#       projection of its average distribution;
#     - a zero-mean indexation tilt based on that same TIPS distribution.
#
#   These objects provide starting/calibration values for the complete PH
#   model's government loading matrices and debt-only lambda specification.
#   They are not the final issuance measurement equation: in the complete model,
#   issuance is linked to the debt schedule through the article's price-adjusted
#   iota equations, and government-factor dynamics are handled in the complete
#   state-space estimation.
#
# Output:
#   Results/model/prelim_gov_issuance_with_TIPS.Rda
#   Results/figures/model/prelim_gov_issuance_with_TIPS_fit.pdf
#   Results/figures/model/prelim_gov_issuance_with_TIPS_lambdas.pdf
#
# Source from Codes_RW:
#   source("Scripts/model/functions/SS_issuance_only_with_TIPS_functions.R")
#   result <- run_SS_issuance_with_TIPS()

source("Scripts/model/functions/SS_issuance_only_with_TIPS_functions.R")

output_file <- "Results/model/prelim_gov_issuance_with_TIPS.Rda"
time_series_plot_file <- "Results/figures/model/prelim_gov_issuance_with_TIPS_fit.pdf"
lambda_plot_file <- "Results/figures/model/prelim_gov_issuance_with_TIPS_lambdas.pdf"

# Debt-profile knots. Only the nominal debt-level profile is estimated at these
# maturities; successive knot heights are restricted to decrease and values
# between knots are linearly interpolated. The maturity tilt
# has one curvature parameter, starts from the nested linear case kappa_M = 1,
# and remains monotone and zero-sum. The total-debt factor scales nominal debt
# and TIPS in their average shares. The zero-mean indexation tilt swaps nominal debt
# for TIPS maturity by maturity using the decreasing isotonic projection of the
# observed average TIPS profile.
# The current knots correspond to the relevant issuance buckets at the default
# relevance threshold, with h and h+1 included around each issuance maturity.
nominal_knots <- c(
  1, 2, 3, 4, 5, 8, 9, 12, 13, 20, 21, 28, 29, 40, 41,
  79, 80, 81, 119, 120
)
tips_knots <- c(
  1, 17, 18, 19, 20, 21, 22, 23, 38, 39, 40, 41,
  78, 79, 80, 81, 117, 118, 119, 120
)

result <- run_SS_issuance_with_TIPS(
  H = 120L,                                    # 30 years of quarterly buckets
  estimate = TRUE,                            # FALSE only rebuilds diagnostics
  nb_loops = 2,                               # optimizer loops
  methods = c("nlminb", "BFGS"),             # optimizers, in this order
  maxit = c("BFGS" = 10,
            "nlminb" = 50),                  # max iterations by optimizer
  finite_diff_step = 1e-8,                    # finite-difference step for optim
  nlminb_diff_step = 1e-8,                    # finite-difference step for nlminb
  lambda_mode = "debt_only",                  # nominal debt profile + M curvature are free
  knot_relevance_share = 0.025,               # relevant h adds knots h and h+1
  nominal_knots = nominal_knots,              # maturity buckets estimated directly
  tips_knots = tips_knots,                    # metadata/compatibility; TIPS profile is fixed
  maturity_curvature_start = 1,              # kappa_M = 1 is the linear tilt
  maturity_curvature_bounds = c(0.25, 4),    # bounded through a logistic transform
  nominal_issuance_ma = 1,                    # 1 means no smoothing
  tips_issuance_ma = 4,                       # trailing moving average over quarters
  dollar_issuance_groups =
    make_issuance_measurement_groups(
      120L, "iota_dollar", detailed_through = 8L,
      annual_through = 40L, long_group_years = 5L, freq = 4L
    ),
  pi_issuance_groups =
    make_issuance_measurement_groups(
      120L, "iota_pi", detailed_through = 8L,
      annual_through = 40L, long_group_years = 5L, freq = 4L
    ),
  issuance_relevance_share = 0.025,           # bucket is relevant above this share of max issuance
  issuance_relative_sd = 0.20,                # error band for relevant issuance buckets
  nominal_min_sd = 5e-5,                      # lower bound for relevant nominal buckets
  tips_min_sd = 1e-4,                         # lower bound for relevant TIPS buckets
  nominal_zero_sd = 2.5e-4,                   # error band for near-zero nominal buckets
  tips_zero_sd = 1e-4,                        # error band for near-zero TIPS buckets
  total_debt_sd = 0.005,                      # strong fit to total debt
  tips_debt_sd = 0.002,                       # strong fit to TIPS debt
  theta_start = NULL,                         # optional vector of starting values
  start_from = NULL,                          # optional saved .Rda with theta_hat
  reuse_start_settings = TRUE,                # reuse saved smoothing and measurement errors
  theta_jitter_sd = 0,                         # >0 shakes a restart point
  theta_jitter_seed = NULL,                    # set for reproducible jitter
  issuance_schedule_file = "Data/Issuances_and_Schedules_with_TIPS.Rda",
  output_file = output_file,
  time_series_plot_file = time_series_plot_file,
  lambda_plot_file = lambda_plot_file
)

# Continue from an existing estimate. Smoothing and measurement-error settings
# are reused from `start_from` by default.
# result <- run_SS_issuance_with_TIPS(
#   H = 40,
#   estimate = TRUE,
#   nb_loops = 2,
#   methods = c("nlminb", "BFGS"),
#   maxit = c("BFGS" = 10, "nlminb" = 200),
#   start_from = output_file,
#   reuse_start_settings = TRUE,
#   output_file = output_file
# )

# Jittered restart. This slightly shakes the saved theta_hat before restarting.
# result <- run_SS_issuance_with_TIPS(
#   H = 40,
#   estimate = TRUE,
#   nb_loops = 5,
#   methods = c("nlminb", "BFGS"),
#   maxit = c("BFGS" = 1000, "nlminb" = 200),
#   start_from = output_file,
#   reuse_start_settings = TRUE,
#   theta_jitter_sd = 1e-5,
#   theta_jitter_seed = 1,
#   output_file = output_file
# )

# Longer run from scratch. This is often more effective than several short
# restarts because the optimizer keeps its internal path during the long run.
# result <- run_SS_issuance_with_TIPS(
#   H = 40,
#   estimate = TRUE,
#   nb_loops = 1,
#   methods = c("BFGS", "nlminb"),
#   maxit = c("BFGS" = 10000, "nlminb" = 1000),
#   finite_diff_step = 1e-8,
#   nlminb_diff_step = 1e-8,
#   lambda_mode = "piecewise",
#   knot_relevance_share = 0.025,
#   nominal_knots = NULL,
#   tips_knots = NULL,
#   nominal_issuance_ma = 1,
#   tips_issuance_ma = 2,
#   issuance_relevance_share = 0.025,
#   issuance_relative_sd = 0.20,
#   nominal_min_sd = 5e-5,
#   tips_min_sd = 1e-4,
#   nominal_zero_sd = 2.5e-4,
#   tips_zero_sd = 1e-4,
#   total_debt_sd = 0.003,
#   tips_debt_sd = 0.0015,
#   theta_start = NULL,
#   start_from = NULL,
#   reuse_start_settings = TRUE,
#   theta_jitter_sd = 0,
#   theta_jitter_seed = NULL,
#   issuance_schedule_file = "Data/Issuances_and_Schedules_with_TIPS.Rda",
#   output_file = output_file,
#   time_series_plot_file = time_series_plot_file,
#   lambda_plot_file = lambda_plot_file
# )
