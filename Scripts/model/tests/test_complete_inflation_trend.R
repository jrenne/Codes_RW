source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")

set.seed(721)
n <- 140L
dates <- seq(as.Date("1990-01-01"), by = "quarter", length.out = n)
phi_L <- 0.95
rho_z <- 0.4
lambda <- 0.24
pi_bar <- 0.006
level <- as.numeric(arima.sim(model = list(ar = phi_L), n = n, sd = 0.0015))
level <- level - mean(level)
slope <- unname(residuals(lm(rnorm(n, sd = 0.001) ~ level)))
gap <- as.numeric(arima.sim(model = list(ar = rho_z), n = n, sd = 0.004))
inflation <- pi_bar + lambda * level + gap
survey <- pi_bar + lambda * mean(phi_L^(1:40)) * level +
  mean(rho_z^(1:40)) * gap + rnorm(n, sd = 0.00015)
Y <- cbind(
  r_short = 0.007 + level + slope,
  y_dollar_h4 = 0.009 + level + slope,
  y_dollar_h40 = 0.011 + level - slope,
  inflation = inflation,
  CPI10_quarterly = survey
)
config <- list(short_rate = "r_short", inflation = "inflation",
               yields_dollar = c(y_dollar_h4 = 4L, y_dollar_h40 = 40L),
               surveys_inflation = c(CPI10_quarterly = 40L))
inputs <- list(Y = Y, measurement_config = config,
               obs = list(dates = dates,
                          units = setNames(rep("quarterly_decimal", ncol(Y)), colnames(Y))))
fit <- fit_complete_inflation_trend(inputs, phi_L = phi_L, pi_bar = pi_bar)
stopifnot(abs(fit$transition$lambda - lambda) < 0.025,
          abs(fit$transition$rho_z - rho_z) < 0.16,
          abs(fit$innovation_sd - 0.004) < 0.001,
          length(fit$inflation_dates) == n - 1L,
          length(fit$survey_dates) == n)

legacy <- make_complete_model_default_spec(H = 12L)
legacy$macro$phi_L <- phi_L
legacy$pi_bar_ann <- 4 * pi_bar
old <- make_complete_model_from_spec(legacy)
stopifnot(length(pack_theta_complete(legacy, "macro")) == 12L,
          old$Phi["pi", "L"] == legacy$macro$gamma_L, old$Sigma["pi", "L"] == 0)
spec <- update_complete_spec_from_inflation_trend(legacy, fit)
trend <- spec$inflation_trend
macro_theta <- pack_theta_complete(spec, "macro")
trend_theta <- pack_theta_complete(spec, "inflation_trend")
stopifnot(length(macro_theta) == 8L,
          identical(update_complete_spec(macro_theta, spec, "macro")$inflation_trend, trend),
          length(trend_theta) == 2L)
trend_theta["inflation_lambda"] <- 0.3
free <- update_complete_spec(trend_theta, spec, "inflation_trend")
stopifnot(free$inflation_trend$lambda == 0.3,
          abs(free$inflation_trend$rho_z - trend$rho_z) < 1e-13)

# The identities hold in the state coordinates and with a permuted state order.
for (state_order in list(spec$state_names, c("pi", setdiff(spec$state_names, "pi")))) {
  spec$state_names <- state_order
  model <- make_complete_model_from_spec(spec)
  shock_impact <- complete_shock_impact(model)
  gap_loading <- setNames(numeric(length(state_order)), state_order)
  gap_loading[c("L", "pi")] <- c(-trend$lambda, 1)
  stopifnot(max(abs(drop(gap_loading %*% model$Phi) - trend$rho_z * gap_loading)) < 1e-13,
            abs(sum(gap_loading * model$mu) - (1 - trend$rho_z) * pi_bar) < 1e-13,
            abs(shock_impact["pi", "L"] - trend$lambda * spec$state_sd[["L"]]) < 1e-13,
            abs(shock_impact["pi", "pi"] - spec$state_sd[["pi"]]) < 1e-13,
            max(abs(tcrossprod(shock_impact) - model$Sigma)) < 1e-13)
}
solved <- solve_complete_model(model, use_eh_only = FALSE, tol = 1e-10)
solved_r <- solve_ph_bonds(model, tol = 1e-10, verbose = FALSE)
stopifnot(solved$converged, solved_r$converged,
          max(abs(solved$A_dollar - solved_r$A_dollar)) < 1e-8,
          max(abs(solved$A_pi - solved_r$A_pi)) < 1e-8)

survey_measurement <- make_survey_measurement(
  solved, inflation = config$surveys_inflation, dollar_yields = NULL, gdp_growth = NULL
)
state <- setNames(as.numeric(solved$Ew), state_order)
state["L"] <- 0.012
state["pi"] <- pi_bar + trend$lambda * state["L"] + 0.005
expected_survey <- pi_bar + trend$lambda * mean(phi_L^(1:40)) * state["L"] +
  mean(trend$rho_z^(1:40)) * 0.005
implied_survey <- survey_measurement$mu + drop(survey_measurement$G %*% c(state, state))
stopifnot(abs(implied_survey - expected_survey) < 1e-13)
cat("Inflation trend estimation, gap dynamics, structural shocks and SPF measurement checks passed.\n")
