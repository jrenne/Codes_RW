# ==============================================================================
# Public debt-management cost-risk maps
#
# Each stationary strategy is indexed by average present-value maturity and
# the ILB share, with total debt held fixed. The preferred-habitat equilibrium
# is re-solved at every grid point. Exact Gaussian formulas give four-quarter
# cost and risk for two fiscal objects: required primary surplus and zero-coupon
# financing interest recognized at maturity.
# ==============================================================================

rm(list = ls())

source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")

model_file <- "Results/model/complete_best_model.Rda"
fallback_model_file <- "Results/model/complete_model_estimation.Rda"
output_file <- "Results/model/complete_model_debt_management_cost_risk.Rda"
csv_file <- "Results/tables/model/complete_model_debt_management_cost_risk.csv"
decomposition_csv_file <-
  "Results/tables/model/complete_model_debt_management_interest_decomposition.csv"
decomposition_tex_file <-
  "Results/tables/model/complete_model_debt_management_interest_decomposition.tex"
interest_scalars_tex_file <-
  "Results/tables/model/complete_model_debt_management_interest_scalars.tex"
plot_file <-
  "Results/figures/model/complete_model_debt_management_surplus_interest.pdf"
sync_overleaf <- identical(Sys.getenv("RW_SYNC_OVERLEAF", "0"), "1")
overleaf_dir <- Sys.getenv("RW_OVERLEAF_DIR", "../../Overleaf/RW")

model_result <- load_complete_model_result(model_file, fallback_model_file)
model_file <- model_result$model_file
spec <- model_result$spec

grid <- make_complete_debt_management_grid(spec)
strategy_grid <- grid$strategies
baseline_maturity <- grid$baseline_maturity
baseline_ilb_share <- grid$baseline_ilb_share
maturity_grid <- grid$maturity_grid
ilb_share_grid <- grid$ilb_share_grid

solve_strategy <- function(mean_maturity_years, ilb_share) {
  strategy_spec <- make_complete_debt_management_strategy_spec(
    spec,
    mean_maturity_years = mean_maturity_years,
    ilb_share = ilb_share
  )
  solved <- solve_complete_model(
    make_complete_model_from_spec(strategy_spec),
    use_eh_only = FALSE,
    tol = 1e-7,
    max_iter = 4000,
    damping = 1
  )
  if (!isTRUE(solved$converged)) {
    return(list(settings = attr(strategy_spec, "debt_management_strategy"),
                surplus_annual = list(mean_percent_gdp = NA_real_, sd_percent_gdp = NA_real_),
                interest_annual = list(mean_percent_gdp = NA_real_, sd_percent_gdp = NA_real_),
                surplus_rho1 = NA_real_, interest_rho1 = NA_real_,
                converged = FALSE, iterations = solved$iter, residual = solved$error))
  }

  surplus_acf <- compute_complete_budget_surplus_autocorrelation(
    solved,
    max_lag = 3L
  )
  interest_acf <- compute_complete_budget_interest_expense_autocorrelation(
    solved,
    max_lag = 3L
  )
  interest_decomposition <-
    decompose_complete_budget_interest_expense_moments(
      interest_acf,
      periods = 4L
    )
  list(
    settings = attr(strategy_spec, "debt_management_strategy"),
    surplus_annual = aggregate_complete_budget_surplus_moments(
      surplus_acf,
      periods = 4L
    ),
    surplus_rho1 = surplus_acf$autocorrelation_table$autocorrelation[2],
    interest_annual = aggregate_complete_budget_cashflow_moments(
      interest_acf,
      periods = 4L
    ),
    interest_decomposition = list(
      instrument_table = interest_decomposition$instrument_table,
      covariance_nominal_ilb =
        interest_decomposition$covariance_nominal_ilb,
      correlation_nominal_ilb =
        interest_decomposition$correlation_nominal_ilb
    ),
    interest_rho1 = interest_acf$autocorrelation_table$autocorrelation[2],
    converged = solved$converged,
    residual = solved$error,
    iterations = solved$iter
  )
}

strategy_results <- vector("list", nrow(strategy_grid))
for (i in seq_len(nrow(strategy_grid))) {
  cat(
    "Solving strategy ", i, "/", nrow(strategy_grid), ": maturity ",
    sprintf("%.3f", strategy_grid$mean_maturity_years[i]),
    " years, ILB share ", sprintf("%.3f", strategy_grid$ilb_share[i]),
    "\n", sep = ""
  )
  strategy_results[[i]] <- solve_strategy(
    strategy_grid$mean_maturity_years[i],
    strategy_grid$ilb_share[i]
  )
}

cost_risk <- do.call(rbind, lapply(seq_along(strategy_results), function(i) {
  result <- strategy_results[[i]]
  data.frame(
    strategy_id = i,
    mean_maturity_years = result$settings$achieved_mean_maturity_years,
    ilb_share = result$settings$achieved_ilb_share,
    expected_required_surplus_percent_gdp =
      result$surplus_annual$mean_percent_gdp,
    surplus_risk_percent_gdp = result$surplus_annual$sd_percent_gdp,
    quarterly_surplus_autocorrelation = result$surplus_rho1,
    expected_interest_expense_percent_gdp =
      result$interest_annual$mean_percent_gdp,
    interest_expense_risk_percent_gdp =
      result$interest_annual$sd_percent_gdp,
    quarterly_interest_expense_autocorrelation = result$interest_rho1,
    converged = result$converged,
    residual = result$residual,
    iterations = result$iterations,
    row.names = NULL
  )
}))

cost_risk$is_baseline <-
  abs(cost_risk$mean_maturity_years - baseline_maturity) < 1e-10 &
  abs(cost_risk$ilb_share - baseline_ilb_share) < 1e-10

cost_risk$is_surplus_efficient <- complete_nondominated(
  cost_risk$expected_required_surplus_percent_gdp,
  cost_risk$surplus_risk_percent_gdp
)
cost_risk$is_interest_expense_efficient <- complete_nondominated(
  cost_risk$expected_interest_expense_percent_gdp,
  cost_risk$interest_expense_risk_percent_gdp
)

interest_decomposition <- do.call(
  rbind,
  lapply(which(cost_risk$converged), function(i) {
    result <- strategy_results[[i]]
    decomposition <- result$interest_decomposition
    table <- decomposition$instrument_table
    nominal <- table[table$instrument == "nominal", ]
    ilb <- table[table$instrument == "ilb", ]
    total <- table[table$instrument == "total", ]
    data.frame(
      strategy_id = i,
      mean_maturity_years = result$settings$achieved_mean_maturity_years,
      ilb_share = result$settings$achieved_ilb_share,
      nominal_mean_percent_gdp = nominal$mean_percent_gdp,
      ilb_mean_percent_gdp = ilb$mean_percent_gdp,
      total_mean_percent_gdp = total$mean_percent_gdp,
      nominal_sd_percent_gdp = nominal$sd_percent_gdp,
      ilb_sd_percent_gdp = ilb$sd_percent_gdp,
      total_sd_percent_gdp = total$sd_percent_gdp,
      nominal_ilb_covariance_percent_gdp_squared =
        10000 * decomposition$covariance_nominal_ilb,
      nominal_ilb_correlation = decomposition$correlation_nominal_ilb,
      nominal_variance_contribution_share =
        nominal$variance_contribution_share,
      ilb_variance_contribution_share = ilb$variance_contribution_share,
      row.names = NULL
    )
  })
)
interest_decomposition$is_baseline <- cost_risk$is_baseline[interest_decomposition$strategy_id]
interest_decomposition_at_baseline_maturity <- interest_decomposition[
  abs(interest_decomposition$mean_maturity_years - baseline_maturity) < 1e-10,
]
baseline_interest <- interest_decomposition_at_baseline_maturity[
  interest_decomposition_at_baseline_maturity$is_baseline,
]
high_indexation_interest <- interest_decomposition_at_baseline_maturity[
  which.min(abs(interest_decomposition_at_baseline_maturity$ilb_share - 0.20)),
]
if (nrow(baseline_interest) != 1L || nrow(high_indexation_interest) != 1L) {
  stop("Could not identify unique baseline and 20-percent-ILB rows.",
       call. = FALSE)
}

dir.create(dirname(csv_file), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(cost_risk, csv_file, row.names = FALSE)
utils::write.csv(
  interest_decomposition_at_baseline_maturity,
  decomposition_csv_file,
  row.names = FALSE
)
decomposition_rows <- vapply(
  seq_len(nrow(interest_decomposition_at_baseline_maturity)),
  function(i) {
    row <- interest_decomposition_at_baseline_maturity[i, ]
    sprintf(
      "%.2f\\%% & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.2f \\\\",
      100 * row$ilb_share,
      row$nominal_mean_percent_gdp,
      row$ilb_mean_percent_gdp,
      row$total_mean_percent_gdp,
      row$nominal_sd_percent_gdp,
      row$ilb_sd_percent_gdp,
      row$total_sd_percent_gdp,
      row$nominal_ilb_correlation
    )
  },
  character(1)
)
writeLines(
  c(
    "% Generated by post_estimation_debt_management_cost_risk.R; do not edit.",
    "\\begin{table}[H]",
    "\\centering",
    "\\small",
    "\\setlength{\\tabcolsep}{4pt}",
    "\\caption{Decomposition of four-quarter interest expense at the estimated average maturity}",
    "\\label{tab:interest_expense_decomposition}",
    "\\begin{threeparttable}",
    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lrrrrrrr@{}}",
    "\\toprule",
    "& \\multicolumn{3}{c}{Mean} & \\multicolumn{3}{c}{Standard deviation} & \\\\",
    "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
    "ILB share & Nominal & ILB & Total & Nominal & ILB & Total & Corr. \\\\",
    "\\midrule",
    decomposition_rows,
    "\\bottomrule",
    "\\end{tabular*}",
    "\\begin{tablenotes}",
    "\\footnotesize",
    paste(
      "\\item \\textit{Note.} All moments refer to four-quarter sums and",
      "are expressed as percent of GDP. Average maturity is held at its",
      sprintf("estimated value of %.2f years. The last column is the correlation",
              baseline_maturity),
      "between nominal and ILB interest expense; component standard",
      "deviations do not add to the total because their covariance is included."
    ),
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}"
  ),
  decomposition_tex_file
)
fmt_three <- function(x) formatC(x, digits = 3L, format = "f")
writeLines(
  c(
    "% Generated by post_estimation_debt_management_cost_risk.R; do not edit.",
    paste0("\\newcommand{\\InterestIlbSdBaseline}{",
           fmt_three(baseline_interest$ilb_sd_percent_gdp), "}"),
    paste0("\\newcommand{\\InterestIlbSdTwenty}{",
           fmt_three(high_indexation_interest$ilb_sd_percent_gdp), "}"),
    paste0("\\newcommand{\\InterestNominalSdBaseline}{",
           fmt_three(baseline_interest$nominal_sd_percent_gdp), "}"),
    paste0("\\newcommand{\\InterestNominalSdTwenty}{",
           fmt_three(high_indexation_interest$nominal_sd_percent_gdp), "}"),
    paste0("\\newcommand{\\InterestTotalSdBaseline}{",
           fmt_three(baseline_interest$total_sd_percent_gdp), "}"),
    paste0("\\newcommand{\\InterestTotalSdTwenty}{",
           fmt_three(high_indexation_interest$total_sd_percent_gdp), "}")
  ),
  interest_scalars_tex_file
)
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(
  cost_risk, interest_decomposition,
  interest_decomposition_at_baseline_maturity,
  strategy_grid, strategy_results,
  baseline_maturity, baseline_ilb_share,
  maturity_grid, ilb_share_grid,
  file = output_file
)

# Plot setup shared by both panels.
cost_risk$ilb_share_plot <- round(cost_risk$ilb_share, 8)
share_values <- sort(unique(cost_risk$ilb_share_plot))
share_colors <- grDevices::hcl.colors(length(share_values), "BluYl")
share_colors[length(share_colors)] <- "#D9A900"
baseline_share <- round(baseline_ilb_share, 8)

plot_cost_risk_panel <- function(data, risk_name, cost_name, efficient_name,
                                 panel_title, show_legend = FALSE) {
  graphics::plot(
    data[[risk_name]], data[[cost_name]],
    type = "n",
    xlab = "Risk: four-quarter SD (% of GDP)",
    ylab = "Cost: four-quarter mean (% of GDP)",
    main = panel_title
  )
  graphics::grid(col = "grey90", lty = 1)
  for (j in seq_along(share_values)) {
    curve <- data[data$ilb_share_plot == share_values[j], ]
    curve <- curve[order(curve$mean_maturity_years), ]
    graphics::lines(curve[[risk_name]], curve[[cost_name]],
                    col = share_colors[j], lwd = 2)
    graphics::points(curve[[risk_name]], curve[[cost_name]],
                     col = share_colors[j], bg = share_colors[j],
                     pch = 21, cex = 0.9)
  }

  efficient <- data[data[[efficient_name]], ]
  efficient <- efficient[order(efficient[[risk_name]]), ]
  graphics::lines(efficient[[risk_name]], efficient[[cost_name]],
                  col = "black", lwd = 1.6, lty = 3)
  graphics::points(efficient[[risk_name]], efficient[[cost_name]],
                   pch = 5, col = "black", lwd = 1.2, cex = 1.22)

  baseline <- data[data$is_baseline, ]
  graphics::points(baseline[[risk_name]], baseline[[cost_name]],
                   pch = 8, col = "red3", cex = 1.55, lwd = 2)
  graphics::text(baseline[[risk_name]], baseline[[cost_name]],
                 labels = "Estimated strategy", pos = 4, offset = 0.55,
                 col = "red3", cex = 0.82)

  baseline_curve <- data[data$ilb_share_plot == baseline_share, ]
  baseline_curve <- baseline_curve[order(baseline_curve$mean_maturity_years), ]
  segment_from <- which.min(abs(
    baseline_curve$mean_maturity_years - (baseline_maturity - 0.50)
  ))
  segment_to <- which.min(abs(
    baseline_curve$mean_maturity_years - (baseline_maturity - 0.25)
  ))
  x_segment <- baseline_curve[[risk_name]][c(segment_from, segment_to)]
  y_segment <- baseline_curve[[cost_name]][c(segment_from, segment_to)]
  arrow_x <- x_segment[1] + c(0.18, 0.82) * diff(x_segment)
  arrow_y <- y_segment[1] + c(0.18, 0.82) * diff(y_segment)
  graphics::arrows(
    arrow_x[1], arrow_y[1], arrow_x[2], arrow_y[2],
    length = 0.08, angle = 22, col = share_colors[1], lwd = 1.8
  )
  graphics::text(
    mean(arrow_x), mean(arrow_y),
    labels = "Longer maturity", pos = 2, offset = 0.55,
    col = share_colors[1], cex = 0.78
  )

  if (isTRUE(show_legend)) {
    graphics::legend(
      "topright",
      legend = c(
        paste0(formatC(100 * share_values, format = "fg", digits = 3),
               "% ILBs"),
        "Efficient frontier"
      ),
      col = c(share_colors, "black"),
      pch = c(rep(21, length(share_values)), 5),
      pt.bg = c(share_colors, NA),
      lty = c(rep(1, length(share_values)), 3),
      lwd = c(rep(2, length(share_values)), 1.6),
      bty = "n", cex = 0.95, title = "Strategy curves"
    )
  }
}

dir.create(dirname(plot_file), recursive = TRUE, showWarnings = FALSE)
grDevices::pdf(plot_file, width = 13.2, height = 5.8, family = "Helvetica")
op <- graphics::par(
  mfrow = c(1, 2),
  mar = c(5.0, 5.0, 2.3, 0.8),
  oma = c(0.2, 0.4, 0.2, 0.2),
  mgp = c(3.1, 0.85, 0),
  las = 1
)
on.exit({graphics::par(op); grDevices::dev.off()}, add = TRUE)
plot_cost_risk_panel(
  cost_risk,
  risk_name = "interest_expense_risk_percent_gdp",
  cost_name = "expected_interest_expense_percent_gdp",
  efficient_name = "is_interest_expense_efficient",
  panel_title = "A. Interest expense at maturity",
  show_legend = TRUE
)
plot_cost_risk_panel(
  cost_risk,
  risk_name = "surplus_risk_percent_gdp",
  cost_name = "expected_required_surplus_percent_gdp",
  efficient_name = "is_surplus_efficient",
  panel_title = "B. Required primary surplus"
)
graphics::par(op)
grDevices::dev.off()
on.exit(NULL, add = FALSE)

if (sync_overleaf && dir.exists(file.path(overleaf_dir, "Tables"))) {
  file.copy(
    decomposition_tex_file,
    file.path(overleaf_dir, "Tables", basename(decomposition_tex_file)),
    overwrite = TRUE
  )
  file.copy(
    interest_scalars_tex_file,
    file.path(overleaf_dir, "Tables", basename(interest_scalars_tex_file)),
    overwrite = TRUE
  )
  file.copy(
    plot_file,
    file.path(overleaf_dir, "Figures", basename(plot_file)),
    overwrite = TRUE
  )
}

cat("Saved cost-risk results to: ", output_file, "\n", sep = "")
cat("Saved cost-risk CSV to: ", csv_file, "\n", sep = "")
cat("Saved interest-expense decomposition CSV to: ",
    decomposition_csv_file, "\n", sep = "")
cat("Saved interest-expense decomposition table to: ",
    decomposition_tex_file, "\n", sep = "")
cat("Saved interest-expense TeX scalars to: ",
    interest_scalars_tex_file, "\n", sep = "")
cat("Saved cost-risk chart to: ", plot_file, "\n", sep = "")
