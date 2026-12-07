source("Scripts/model/functions/complete_estimation_functions.R")

inputs <- make_complete_estimation_inputs(first_date = as.Date("1997-01-01"))
proxies <- fit_complete_yield_proxies(inputs)
fit <- fit_complete_debt_transition(inputs, 120L, proxies)
growth <- fit_complete_gdp_growth(inputs, proxies)
spec <- update_complete_spec_from_growth_ols(make_complete_model_default_spec(), growth)
trend <- fit_complete_inflation_trend(inputs, proxies = proxies)
spec <- update_complete_spec_from_inflation_trend(spec, trend)
spec <- update_complete_spec_from_debt_transition(spec, fit)
model <- make_complete_model_from_spec(spec)

blocks <- c("macro", "government_dynamics")
theta <- pack_theta_complete(spec, blocks)
stopifnot(!any(c("log_sd_C", "log_sd_d_G", "logit_rho_G_d", "psi_G_r_d", "psi_G_pi_d") %in%
                names(theta)))
restored <- update_complete_spec(theta, spec, blocks)
stopifnot(identical(restored$debt_transition, fit),
          identical(restored$state_sd[["d_G"]], fit$innovation_sd),
          abs(sum(unlist(fit$reference_stock)) - fit$debt_mean) < 1e-12)

free_curvature <- c(blocks, "curvature_shock")
theta <- pack_theta_complete(spec, free_curvature)
stopifnot(sum(names(theta) == "log_sd_C") == 1L)
theta[["log_sd_C"]] <- log(2 * fit$curvature_sd)
adjusted <- update_complete_spec(theta, spec, free_curvature)
adjusted_model <- make_complete_model_from_spec(adjusted)
stopifnot(abs(sqrt(adjusted_model$Sigma["C", "C"]) - 2 * fit$curvature_sd) < 1e-12,
          identical(adjusted$debt_transition$innovation_sd, fit$innovation_sd))

Phi <- model$Phi
mu <- drop(model$mu)
names(mu) <- rownames(Phi)
state_mean <- drop(solve(diag(nrow(Phi)) - Phi, mu))
names(state_mean) <- names(mu)
impact <- complete_shock_impact(model)
stopifnot(abs(state_mean[["d_G"]] - fit$debt_mean) < 1e-12,
          abs(Phi["d_G", "d_G"]) < 1,
          max(abs(tcrossprod(impact) - model$Sigma)) < 1e-12,
          abs(impact["d_G", "g"] + fit$growth_weight * growth$innovation_sd) < 1e-12,
          abs(impact["d_G", "d_G"] - fit$innovation_sd) < 1e-12,
          all(impact[setdiff(names(mu), "d_G"), "d_G"] == 0))

lag <- state_mean + seq_along(mu) / 5000
shock <- seq_along(mu) / 10
now <- mu + drop(Phi %*% lag + impact %*% shock)
lag_gap <- lag - state_mean
now_gap <- now - state_mean
nominal_gap <- drop(model$mathcalA_dollar_G %*% lag_gap)
tips_gap <- drop(model$mathcalA_pi_G %*% lag_gap)
reference_value <- fit$rho0 * lag_gap[["d_G"]] +
  sum(fit$carry$nominal * nominal_gap) + sum(fit$carry$tips * tips_gap) +
  sum(fit$current * now_gap[names(fit$current)]) +
  sum(fit$lagged * lag_gap[names(fit$lagged)]) -
  fit$growth_weight * now_gap[["g"]] + fit$innovation_sd * shock[match("d_G", names(mu))]
stopifnot(abs(sum(nominal_gap) + sum(tips_gap) - lag_gap[["d_G"]]) < 1e-12,
          abs(now_gap[["d_G"]] - reference_value) < 1e-12)
cat("The calibrated transition, aggregate stock, and macro and debt shocks agree.\n")
