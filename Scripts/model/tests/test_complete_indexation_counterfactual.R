source("Scripts/model/functions/complete_estimation_functions.R")

spec <- make_complete_model_default_spec(H = 40L)
nominal_profile <- normalize_complete_positive(exp(-seq_len(spec$H) / 4))
tips_profile <- normalize_complete_positive(rep(1, spec$H))
loadings <- make_debt_only_lambdas_with_TIPS(nominal_profile, tips_profile, tips_share = 0.08)
spec$gov$lambda_nom <- loadings$lambda_nom
spec$gov$lambda_tips <- loadings$lambda_tips

baseline <- make_complete_average_schedule(spec)
baseline_total <- baseline$nominal + baseline$ilb
baseline_maturity <- sum(seq_len(spec$H) / spec$freq * baseline_total) /
  sum(baseline_total)

# A small swap can use the estimated indexation factor's mean.
small <- make_complete_indexation_counterfactual(spec, baseline, 0.080001)
stopifnot(small$method == "indexation_factor_mean",
          is.null(small$spec$gov$indexation_offset))

# The same factor profile cannot deliver 20% without exhausting long nominal
# maturities. The reallocation must hit the target with the same total schedule.
scenarios <- make_complete_supply_mean_counterfactuals(spec, 0.5, 0.20)
policy <- scenarios$ilb_heavy
after <- make_complete_average_schedule(policy)
stopifnot(
  attr(scenarios, "counterfactual_settings")$ilb_method == "capacity_constrained_swap",
  identical(policy$gov$lambda_nom, spec$gov$lambda_nom),
  identical(policy$gov$lambda_tips, spec$gov$lambda_tips),
  min(c(after$nominal, after$ilb)) >= 0,
  max(abs(after$nominal + after$ilb - baseline_total)) < 1e-12,
  abs(sum(after$ilb) / sum(baseline_total) - 0.2) < 1e-12
)

model <- make_complete_model_from_spec(policy)
w_mean <- solve(diag(nrow(model$Phi)) - model$Phi, model$mu)
stopifnot(
  max(abs(model$mathcalB_dollar_G + model$mathcalA_dollar_G %*% w_mean -
          after$nominal)) < 1e-12,
  max(abs(model$mathcalB_pi_G + model$mathcalA_pi_G %*% w_mean -
          after$ilb)) < 1e-12
)

base_model <- make_complete_model_from_spec(spec)
for (scenario in c("short_term", "long_term")) {
  counterfactual <- scenarios[[scenario]]
  supply <- make_complete_average_schedule(counterfactual)
  maturity <- weighted.mean(seq_len(spec$H) / spec$freq, supply$nominal + supply$ilb)
  requested <- baseline_maturity + if (scenario == "short_term") -0.5 else 0.5
  repriced_model <- make_complete_model_from_spec(counterfactual)
  stopifnot(
    abs(maturity - requested) < 1e-10,
    abs(sum(supply$nominal) - sum(baseline$nominal)) < 1e-12,
    abs(sum(supply$ilb) - sum(baseline$ilb)) < 1e-12,
    identical(repriced_model$mathcalA_dollar_G, base_model$mathcalA_dollar_G),
    identical(repriced_model$mathcalA_pi_G, base_model$mathcalA_pi_G),
    identical(repriced_model$mathcalA_dollar_P, base_model$mathcalA_dollar_P),
    identical(repriced_model$mathcalA_pi_P, base_model$mathcalA_pi_P),
    identical(repriced_model$Phi, base_model$Phi),
    identical(repriced_model$Sigma, base_model$Sigma),
    max(abs(repriced_model$mu - base_model$mu)) < 1e-12
  )
}

strategy <- make_complete_debt_management_strategy_spec(spec, baseline_maturity + 0.5, 0.2)
settings <- attr(strategy, "debt_management_strategy")
combined <- make_complete_average_schedule(strategy)
stopifnot(
  abs(settings$achieved_mean_maturity_years - baseline_maturity - 0.5) < 1e-10,
  abs(settings$achieved_ilb_share - 0.2) < 1e-12,
  abs(settings$total_debt_gdp - sum(baseline_total)) < 1e-12,
  abs(sum(combined$ilb) / sum(combined$nominal + combined$ilb) - 0.2) < 1e-12,
  identical(strategy$gov$lambda_nom, spec$gov$lambda_nom),
  identical(strategy$gov$lambda_tips, spec$gov$lambda_tips)
)

long_spec <- make_complete_model_default_spec(H = 120L)
long_years <- seq_len(long_spec$H) / long_spec$freq
long_loadings <- make_debt_only_lambdas_with_TIPS(
  exp(-long_years / 5), exp(-long_years / 6), tips_share = 0.08
)
long_spec$gov$lambda_nom <- long_loadings$lambda_nom
long_spec$gov$lambda_tips <- long_loadings$lambda_tips
old_supply <- make_complete_average_schedule(long_spec)
long_scenarios <- make_complete_supply_mean_counterfactuals(
  long_spec, maturity_offset_years = 0.5, ilb_share = 0.20,
  long_maturity_method = "short_and_long"
)
new_supply <- make_complete_average_schedule(long_scenarios$long_term)
change <- new_supply$nominal - old_supply$nominal
short <- long_years <= 2
middle <- long_years >= 5 & long_years <= 20
long <- long_years >= 25 & long_years <= 30
stopifnot(
  abs(sum(change)) < 1e-12,
  abs(sum(long_years * change) / sum(old_supply$nominal + old_supply$ilb) - 0.5) < 1e-12,
  max(abs(new_supply$ilb - old_supply$ilb)) < 1e-12,
  max(abs(change[middle] + 0.4 * old_supply$nominal[middle])) < 1e-12,
  all(change[short | long] > 0),
  all(change[!(short | middle | long)] == 0),
  identical(long_scenarios$long_term$gov$lambda_nom, long_spec$gov$lambda_nom),
  identical(long_scenarios$long_term$gov$lambda_tips, long_spec$gov$lambda_tips),
  identical(long_scenarios$long_term$gov$bar, long_spec$gov$bar)
)
combined_long <- make_complete_indexation_counterfactual(
  long_scenarios$long_term, new_supply, 0.20
)
combined_supply <- make_complete_average_schedule(combined_long$spec)
stopifnot(
  max(abs(combined_supply$nominal + combined_supply$ilb -
            new_supply$nominal - new_supply$ilb)) < 1e-12,
  abs(sum(combined_supply$ilb) / sum(new_supply$nominal + new_supply$ilb) -
        0.20) < 1e-12
)
cat("Maturity-matched indexation and debt-management checks passed.\n")
