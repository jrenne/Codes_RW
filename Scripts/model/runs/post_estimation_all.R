# Rebuild the post-estimation outputs from the accepted complete model.
# Run from the Codes_RW root after complete_model_estimation.R has produced
# Results/model/complete_best_model.Rda.

post_estimation_scripts <- c(
  "Scripts/model/runs/post_estimation_fit_statistics.R",
  "Scripts/model/runs/post_estimation_fit_charts.R",
  "Scripts/model/runs/post_estimation_selected_parameter_table.R",
  "Scripts/model/runs/post_estimation_yield_fevd.R",
  "Scripts/model/runs/post_estimation_yield_irfs.R",
  "Scripts/model/runs/post_estimation_term_premia.R",
  "Scripts/model/runs/post_estimation_issuance_counterfactual_yield_curves.R",
  "Scripts/model/runs/post_estimation_debt_management_surplus_analysis.R",
  "Scripts/model/runs/post_estimation_debt_management_cost_risk.R"
)

for (script in post_estimation_scripts) {
  cat("\nRunning ", script, "\n", sep = "")
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    args = shQuote(script),
    stdout = "",
    stderr = ""
  )
  if (!identical(status, 0L)) {
    stop("Post-estimation script failed: ", script, call. = FALSE)
  }
}

cat("\nComplete-model post-estimation outputs rebuilt successfully.\n")
