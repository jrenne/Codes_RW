# ==============================================================================
# Unconditional moments of the required primary surplus
#
# For each issuance strategy, this script computes the exact unconditional mean
# and variance of the quarterly required-surplus-to-GDP ratio. The calculation
# stacks nominal repayment, ILB repayment, and total issuance in the vector
# Gaussian affine-times-exponential-affine moment formula. Consequently, the reported
# surplus variance includes all repayment/issuance cross-covariances.
#
# Inputs:
#   Results/model/complete_model_issuance_counterfactual_yield_curves.Rda
#
# Outputs:
#   Results/model/complete_model_budget_surplus_moments.Rda
#   Results/tables/model/complete_model_budget_surplus_moments.csv
#   Results/tables/model/complete_model_budget_surplus_autocorrelations.csv
# ==============================================================================

rm(list = ls())

source("Scripts/model/functions/complete_model_functions.R")

counterfactual_file <-
  "Results/model/complete_model_issuance_counterfactual_yield_curves.Rda"
output_file <- "Results/model/complete_model_budget_surplus_moments.Rda"
csv_file <- "Results/tables/model/complete_model_budget_surplus_moments.csv"
acf_csv_file <-
  "Results/tables/model/complete_model_budget_surplus_autocorrelations.csv"
max_acf_lag <- 20L

if (!file.exists(counterfactual_file)) {
  stop("Could not find ", counterfactual_file, ". Run the issuance-strategy ",
       "counterfactual script first.", call. = FALSE)
}

env <- new.env(parent = emptyenv())
load(counterfactual_file, envir = env)
if (!exists("counterfactual_out", envir = env, inherits = FALSE)) {
  stop("No counterfactual_out object found in ", counterfactual_file,
       call. = FALSE)
}
counterfactual_out <- get("counterfactual_out", envir = env)

solved_models <- c(
  list(baseline = counterfactual_out$baseline_solved),
  counterfactual_out$counterfactual_solved
)
solved_models <- Filter(function(solved) isTRUE(solved$converged), solved_models)

budget_surplus_moments <- lapply(
  solved_models,
  compute_complete_budget_surplus_moments
)
budget_surplus_autocorrelations <- lapply(
  solved_models,
  compute_complete_budget_surplus_autocorrelation,
  max_lag = max_acf_lag
)
budget_surplus_four_quarter_moments <- lapply(
  budget_surplus_autocorrelations,
  aggregate_complete_budget_surplus_moments,
  periods = 4L
)

budget_surplus_summary <- do.call(
  rbind,
  lapply(names(budget_surplus_moments), function(scenario) {
    moments <- budget_surplus_moments[[scenario]]
    data.frame(
      scenario = scenario,
      mean_percent_gdp = moments$mean_percent_gdp,
      variance_percent_gdp_squared = 100^2 * moments$variance,
      sd_percent_gdp = moments$sd_percent_gdp,
      autocorrelation_lag_1 =
        budget_surplus_autocorrelations[[scenario]]$
          autocorrelation_table$autocorrelation[2],
      four_quarter_sum_sd_percent_gdp =
        budget_surplus_four_quarter_moments[[scenario]]$sd_percent_gdp,
      nominal_repayment_mean_percent_gdp =
        100 * moments$component_mean[["nominal_repayment"]],
      ilb_repayment_mean_percent_gdp =
        100 * moments$component_mean[["ilb_repayment"]],
      total_issuance_mean_percent_gdp =
        100 * moments$component_mean[["total_issuance"]],
      row.names = NULL,
      check.names = FALSE
    )
  })
)

budget_surplus_autocorrelation_table <- do.call(
  rbind,
  lapply(names(budget_surplus_autocorrelations), function(scenario) {
    data.frame(
      scenario = scenario,
      budget_surplus_autocorrelations[[scenario]]$autocorrelation_table,
      row.names = NULL,
      check.names = FALSE
    )
  })
)

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(
  budget_surplus_moments,
  budget_surplus_autocorrelations,
  budget_surplus_four_quarter_moments,
  budget_surplus_summary,
  budget_surplus_autocorrelation_table,
  counterfactual_file,
  file = output_file
)

dir.create(dirname(csv_file), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(budget_surplus_summary, csv_file, row.names = FALSE)
utils::write.csv(
  budget_surplus_autocorrelation_table,
  acf_csv_file,
  row.names = FALSE
)

cat("Exact quarterly required-primary-surplus moments (% of GDP):\n")
print(budget_surplus_summary, row.names = FALSE)
cat("Saved full moments to: ", output_file, "\n", sep = "")
cat("Saved summary table to: ", csv_file, "\n", sep = "")
cat("Saved autocorrelation table to: ", acf_csv_file, "\n", sep = "")
