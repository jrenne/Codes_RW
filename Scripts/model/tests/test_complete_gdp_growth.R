source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")

set.seed(105)
n <- 60L
dates <- seq(as.Date("2000-01-01"), by = "quarter", length.out = n)
angle <- 2 * pi * seq_len(n) / n
L <- 0.004 * sin(angle)
S <- 0.001 * cos(angle)
inflation <- 0.005 + rnorm(n, sd = 0.002)
g <- numeric(n)
g[1] <- 0.006
for (t in 2:n) {
  g[t] <- 0.004 + 0.3 * g[t - 1L] + 0.1 * L[t - 1L] -
    0.2 * S[t - 1L] + 0.2 * inflation[t - 1L] + rnorm(1L, sd = 0.002)
}
Y <- cbind(r_short = 0.006 + L + S, y_dollar_h4 = 0.007 + L + S,
           y_dollar_h40 = 0.01 + L - S, inflation = inflation, dy = g)
Y[20, "dy"] <- NA_real_
config <- list(short_rate = "r_short", inflation = "inflation", gdp_growth = "dy",
               yields_dollar = c(y_dollar_h4 = 4L, y_dollar_h40 = 40L))
units <- stats::setNames(rep("quarterly_decimal", ncol(Y)), colnames(Y))
inputs <- list(Y = Y, measurement_config = config,
               obs = list(dates = dates, units = units))

lag_one <- function(x) c(NA_real_, head(x, -1L))
fit <- fit_complete_gdp_growth(inputs)
direct <- lm(Y[, "dy"] ~ lag_one(Y[, "dy"]) + lag_one(L) + lag_one(S) + lag_one(inflation))
stopifnot(isTRUE(all.equal(unname(unlist(fit$transition)), unname(coef(direct)),
                           tolerance = 1e-10)),
          abs(fit$innovation_sd - sigma(direct)) < 1e-13,
          fit$short_rate_rmse < 1e-14,
          identical(fit$dates, dates[-c(1, 20, 21)]))

# A missing quarter in the data cannot become the preceding quarter's lag.
with_gap <- inputs
with_gap$Y <- Y[-30, , drop = FALSE]
with_gap$obs$dates <- dates[-30]
stopifnot(!dates[31] %in% fit_complete_gdp_growth(with_gap)$dates)

legacy <- make_complete_model_default_spec(H = 12L)
spec <- update_complete_spec_from_growth_ols(legacy, fit)
theta <- pack_theta_complete(spec, "gdp_growth")
round_trip <- update_complete_spec(theta, spec, "gdp_growth")
stopifnot(length(theta) == 6L,
          isTRUE(all.equal(round_trip$gdp_growth, spec$gdp_growth, tolerance = 1e-13)),
          abs(round_trip$state_sd[["g"]] - fit$innovation_sd) < 1e-13)

model <- make_complete_model_from_spec(spec)
stopifnot(!"g" %in% colnames(make_complete_model_from_spec(legacy)$Phi),
          identical(names(model$Phi["g", ])[model$Phi["g", ] != 0], c("L", "S", "pi", "g")),
          model$Phi["g", "g"] == fit$transition$rho,
          model$Sigma["g", "g"] == fit$innovation_sd^2)
solved <- solve_complete_model(model, use_eh_only = FALSE, tol = 1e-10)
stopifnot(solved$converged)
measurement <- make_gdp_growth_measurement(solved)
growth_index <- match("g", colnames(model$Phi))
stopifnot(measurement$mu == 0, measurement$G[1, growth_index] == 1,
          sum(abs(measurement$G)) == 1)

survey <- make_survey_measurement(solved, inflation = NULL, dollar_yields = NULL,
                                   gdp_growth = c(RGDP1_quarterly = 4L))
state <- as.numeric(solved$Ew)
state[growth_index] <- state[growth_index] + 0.01
survey_projection <- survey$mu + drop(survey$G %*% c(state, state))
forecast <- numeric(4)
for (j in seq_along(forecast)) {
  state <- drop(model$mu + model$Phi %*% state)
  forecast[j] <- state[growth_index]
}
stopifnot(abs(survey_projection - mean(forecast)) < 1e-13)

surplus <- compute_complete_budget_surplus_moments(solved)
stopifnot(all(surplus$coefficients$B[1:2, growth_index] == -1),
          any(solved$iota_specs$nominal$C_iota_dollar_G[, growth_index] > 0),
          any(solved$iota_specs$ilb$C_iota_pi_G[, growth_index] > 0))
cat("GDP growth regression, transitions, survey units and fiscal accounting checks passed.\n")
