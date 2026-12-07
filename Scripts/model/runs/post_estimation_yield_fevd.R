# ==============================================================================
# Post-estimation yield and risk-premium FEVDs for the complete PH model
#
# Output:
#   Results/model/complete_model_yield_fevd.Rda
#   Results/tables/model/complete_model_yield_fevd_aggregated.csv
#   Results/tables/model/complete_model_yield_fevd_detailed.csv
#   Results/tables/model/complete_model_yield_fevd_aggregated.tex
#   Results/tables/model/complete_model_yield_fevd_detailed.tex
# ==============================================================================

rm(list = ls())

source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")

model_file <- "Results/model/complete_best_model.Rda"
fallback_model_file <- "Results/model/complete_model_estimation.Rda"

output_file <- "Results/model/complete_model_yield_fevd.Rda"
csv_aggregated_file <- "Results/tables/model/complete_model_yield_fevd_aggregated.csv"
csv_detailed_file <- "Results/tables/model/complete_model_yield_fevd_detailed.csv"
tex_aggregated_file <- "Results/tables/model/complete_model_yield_fevd_aggregated.tex"
tex_detailed_file <- "Results/tables/model/complete_model_yield_fevd_detailed.tex"

maturities_main <- c(`2y` = 8L, `10y` = 40L)
maturities_detailed <- c(`2y` = 8L, `5y` = 20L, `10y` = 40L)
horizons <- c(`1q` = 1L, `1y` = 4L, `5y` = 20L)

model_result <- load_complete_model_result(model_file, fallback_model_file)
model_file <- model_result$model_file
spec <- model_result$spec
objective <- model_result$objective

model <- make_complete_model_from_spec(spec)
solved <- solve_complete_model(
  model = model,
  use_eh_only = FALSE,
  tol = 1e-7,
  max_iter = 4000,
  damping = 1
)
if (!isTRUE(solved$converged)) {
  stop("The estimated baseline equilibrium failed to converge.", call. = FALSE)
}

fevd_aggregated <- compute_complete_yield_fevd(
  model_solved = solved,
  maturities = maturities_main,
  horizons = horizons,
  detailed = FALSE
)
fevd_detailed <- compute_complete_yield_fevd(
  model_solved = solved,
  maturities = maturities_detailed,
  horizons = horizons,
  detailed = TRUE
)
detailed_shocks <- colnames(model$Phi)

fevd_aggregated_wide <- format_complete_yield_fevd_wide(
  fevd_aggregated,
  group_order = c("Macro", "Government", "Private PH")
)
fevd_detailed_wide <- format_complete_yield_fevd_wide(
  fevd_detailed,
  group_order = detailed_shocks
)

dir.create(dirname(csv_aggregated_file), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(fevd_aggregated_wide, file = csv_aggregated_file,
                 row.names = FALSE)
utils::write.csv(fevd_detailed_wide, file = csv_detailed_file,
                 row.names = FALSE)

write_complete_yield_fevd_latex(
  fevd_wide = fevd_aggregated_wide,
  output_file = tex_aggregated_file,
  caption = "Forecast-error variance decompositions of yields and risk premia",
  label = "tab:yield_fevd_aggregated",
  group_cols = c("Macro", "Government", "Private PH"),
  font_size = "\\small"
)
write_complete_yield_fevd_latex(
  fevd_wide = fevd_detailed_wide,
  output_file = tex_detailed_file,
  caption = "Detailed forecast-error variance decompositions of yields and risk premia",
  label = "tab:yield_fevd_detailed",
  group_cols = detailed_shocks,
  font_size = "\\scriptsize",
  array_stretch = 0.92
)

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(
  model_file, objective, spec, solved, maturities_main, maturities_detailed,
  horizons,
  fevd_aggregated, fevd_detailed, fevd_aggregated_wide, fevd_detailed_wide,
  csv_aggregated_file, csv_detailed_file, tex_aggregated_file,
  tex_detailed_file,
  file = output_file
)

cat("Loaded complete model from: ", model_file, "\n", sep = "")
cat("Saved FEVD data to: ", output_file, "\n", sep = "")
cat("Saved aggregated FEVD CSV to: ", csv_aggregated_file, "\n", sep = "")
cat("Saved detailed FEVD CSV to: ", csv_detailed_file, "\n", sep = "")
cat("Saved aggregated FEVD TeX to: ", tex_aggregated_file, "\n", sep = "")
cat("Saved detailed FEVD TeX to: ", tex_detailed_file, "\n", sep = "")
