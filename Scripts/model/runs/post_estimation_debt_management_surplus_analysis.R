# ==============================================================================
# Debt management: equilibrium fiscal cost, risk, and macroeconomic exposure
#
# The script compares two implementations of each stationary debt strategy:
#   1. a price-taking benchmark that retains the estimated bond-price rules;
#   2. the full counterfactual equilibrium with bond prices re-solved.
#
# Exact Gaussian formulas deliver required-primary-surplus moments, exposure to
# adverse real-GDP growth, the horizon profile of cumulative fiscal risk, and
# gross redemptions. Interest-expense accounting is kept in the separate
# post_estimation_debt_management_cost_risk.R script.
# ==============================================================================

rm(list = ls())

source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")

model_file <- "Results/model/complete_best_model.Rda"
fallback_model_file <- "Results/model/complete_model_estimation.Rda"
output_file <-
  "Results/model/complete_model_debt_management_surplus_analysis.Rda"
analysis_csv_file <-
  "Results/tables/model/complete_model_debt_management_surplus_analysis.csv"
horizon_csv_file <-
  "Results/tables/model/complete_model_debt_management_surplus_horizons.csv"
summary_tex_file <-
  "Results/tables/model/complete_model_debt_management_surplus_summary.tex"
comparison_plot_file <- paste0(
  "Results/figures/model/",
  "complete_model_debt_management_surplus_equilibrium.pdf"
)
diagnostics_plot_file <- paste0(
  "Results/figures/model/",
  "complete_model_debt_management_fiscal_risk_diagnostics.pdf"
)

model_result <- load_complete_model_result(model_file, fallback_model_file)
model_file <- model_result$model_file
spec <- model_result$spec

grid <- make_complete_debt_management_grid(spec)
strategy_grid <- grid$strategies
baseline_maturity <- grid$baseline_maturity
baseline_ilb_share <- grid$baseline_ilb_share
maturity_grid <- grid$maturity_grid
ilb_share_grid <- grid$ilb_share_grid

# One, five, and ten years. A single autocovariance calculation through the
# longest horizon supplies every cumulative-risk measure.
risk_horizons_quarters <- c(4L, 20L, 40L)
max_surplus_lag <- max(risk_horizons_quarters) - 1L

baseline_solved <- solve_complete_model(
  make_complete_model_from_spec(spec),
  use_eh_only = FALSE,
  tol = 1e-7,
  max_iter = 4000,
  damping = 1
)
if (!isTRUE(baseline_solved$converged)) {
  stop("The estimated baseline equilibrium failed to converge.", call. = FALSE)
}

summarize_surplus_risk <- function(model_solved) {
  surplus_acf <- compute_complete_budget_surplus_autocorrelation(
    model_solved,
    max_lag = max_surplus_lag
  )
  horizon_moments <- lapply(risk_horizons_quarters, function(periods) {
    aggregate_complete_budget_surplus_moments(
      surplus_acf,
      periods = periods
    )
  })
  names(horizon_moments) <- paste0(risk_horizons_quarters, "q")
  growth_exposure <- compute_complete_budget_surplus_growth_exposure(
    model_solved,
    periods = 4L
  )
  redemption_acf <- compute_complete_budget_redemption_autocorrelation(
    model_solved,
    max_lag = 3L
  )
  list(
    surplus_acf = surplus_acf,
    horizon_moments = horizon_moments,
    growth_exposure = growth_exposure,
    annual_redemptions = aggregate_complete_budget_cashflow_moments(
      redemption_acf,
      periods = 4L
    )
  )
}

solve_strategy <- function(mean_maturity_years, ilb_share) {
  strategy_spec <- make_complete_debt_management_strategy_spec(
    spec,
    mean_maturity_years = mean_maturity_years,
    ilb_share = ilb_share
  )
  is_baseline <-
    abs(mean_maturity_years - baseline_maturity) < 1e-10 &&
    abs(ilb_share - baseline_ilb_share) < 1e-10
  equilibrium_solved <- if (is_baseline) {
    baseline_solved
  } else {
    solve_complete_model(
      make_complete_model_from_spec(strategy_spec),
      use_eh_only = FALSE,
      tol = 1e-7,
      max_iter = 4000,
      damping = 1
    )
  }
  price_taking_solved <- make_complete_price_taking_solution(
    baseline_solved,
    strategy_spec
  )
  price_taking <- summarize_surplus_risk(price_taking_solved)
  equilibrium <- if (isTRUE(equilibrium_solved$converged)) {
    summarize_surplus_risk(equilibrium_solved)
  } else {
    # Carry missing moments through the common strategy grid for auditing.
    missing_values <- function(x) {
      if (is.list(x)) return(lapply(x, missing_values))
      if (is.numeric(x)) x[] <- NA_real_
      x
    }
    missing_values(price_taking)
  }
  list(
    settings = attr(strategy_spec, "debt_management_strategy"),
    equilibrium = equilibrium,
    price_taking = price_taking,
    residual = equilibrium_solved$error,
    converged = equilibrium_solved$converged,
    iterations = equilibrium_solved$iter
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

extract_annual <- function(result, benchmark) {
  result[[benchmark]]$horizon_moments[["4q"]]
}

surplus_analysis <- do.call(
  rbind,
  lapply(seq_along(strategy_results), function(i) {
    result <- strategy_results[[i]]
    equilibrium <- extract_annual(result, "equilibrium")
    price_taking <- extract_annual(result, "price_taking")
    equilibrium_growth <- result$equilibrium$growth_exposure
    price_taking_growth <- result$price_taking$growth_exposure
    equilibrium_redemptions <- result$equilibrium$annual_redemptions
    price_taking_redemptions <- result$price_taking$annual_redemptions
    data.frame(
      strategy_id = i,
      residual = result$residual,
      mean_maturity_years = result$settings$achieved_mean_maturity_years,
      ilb_share = result$settings$achieved_ilb_share,
      equilibrium_surplus_mean_percent_gdp = equilibrium$mean_percent_gdp,
      equilibrium_surplus_sd_percent_gdp = equilibrium$sd_percent_gdp,
      price_taking_surplus_mean_percent_gdp = price_taking$mean_percent_gdp,
      price_taking_surplus_sd_percent_gdp = price_taking$sd_percent_gdp,
      equilibrium_adverse_growth_shift_percent_gdp =
        equilibrium_growth$adverse_growth_surplus_shift_percent_gdp,
      price_taking_adverse_growth_shift_percent_gdp =
        price_taking_growth$adverse_growth_surplus_shift_percent_gdp,
      equilibrium_surplus_growth_correlation =
        equilibrium_growth$surplus_growth_correlation,
      price_taking_surplus_growth_correlation =
        price_taking_growth$surplus_growth_correlation,
      equilibrium_redemption_mean_percent_gdp =
        equilibrium_redemptions$mean_percent_gdp,
      equilibrium_redemption_sd_percent_gdp =
        equilibrium_redemptions$sd_percent_gdp,
      price_taking_redemption_mean_percent_gdp =
        price_taking_redemptions$mean_percent_gdp,
      price_taking_redemption_sd_percent_gdp =
        price_taking_redemptions$sd_percent_gdp,
      converged = result$converged,
      iterations = result$iterations,
      row.names = NULL
    )
  })
)

surplus_analysis$is_baseline <-
  abs(surplus_analysis$mean_maturity_years - baseline_maturity) < 1e-10 &
  abs(surplus_analysis$ilb_share - baseline_ilb_share) < 1e-10

surplus_analysis$is_equilibrium_efficient <- complete_nondominated(
  surplus_analysis$equilibrium_surplus_mean_percent_gdp,
  surplus_analysis$equilibrium_surplus_sd_percent_gdp
)
surplus_analysis$is_price_taking_efficient <- complete_nondominated(
  surplus_analysis$price_taking_surplus_mean_percent_gdp,
  surplus_analysis$price_taking_surplus_sd_percent_gdp
)
surplus_analysis$is_bad_times_efficient <- complete_nondominated(
  surplus_analysis$equilibrium_surplus_mean_percent_gdp,
  surplus_analysis$equilibrium_adverse_growth_shift_percent_gdp
)

horizon_risk <- do.call(
  rbind,
  lapply(seq_along(strategy_results), function(i) {
    result <- strategy_results[[i]]
    do.call(rbind, lapply(c("price_taking", "equilibrium"), function(benchmark) {
      do.call(rbind, lapply(seq_along(risk_horizons_quarters), function(j) {
        moments <- result[[benchmark]]$horizon_moments[[j]]
        data.frame(
          strategy_id = i,
          mean_maturity_years = result$settings$achieved_mean_maturity_years,
          ilb_share = result$settings$achieved_ilb_share,
          benchmark = benchmark,
          horizon_quarters = risk_horizons_quarters[j],
          horizon_years = risk_horizons_quarters[j] / spec$freq,
          cumulative_surplus_mean_percent_gdp = moments$mean_percent_gdp,
          cumulative_surplus_sd_percent_gdp = moments$sd_percent_gdp,
          row.names = NULL
        )
      }))
    }))
  })
)

# Internal validation: the price-taking and equilibrium calculations must
# coincide at the estimated strategy.
baseline_row <- surplus_analysis[surplus_analysis$is_baseline, ]
baseline_gap <- max(abs(c(
  baseline_row$equilibrium_surplus_mean_percent_gdp -
    baseline_row$price_taking_surplus_mean_percent_gdp,
  baseline_row$equilibrium_surplus_sd_percent_gdp -
    baseline_row$price_taking_surplus_sd_percent_gdp,
  baseline_row$equilibrium_adverse_growth_shift_percent_gdp -
    baseline_row$price_taking_adverse_growth_shift_percent_gdp
)))
if (!is.finite(baseline_gap) || baseline_gap > 1e-8) {
  stop("Price-taking and equilibrium baseline moments do not coincide.",
       call. = FALSE)
}

dir.create(dirname(analysis_csv_file), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(surplus_analysis, analysis_csv_file, row.names = FALSE)
utils::write.csv(horizon_risk, horizon_csv_file, row.names = FALSE)

summary_at_baseline_maturity <- surplus_analysis[
  abs(surplus_analysis$mean_maturity_years - baseline_maturity) < 1e-10,
]
summary_at_baseline_maturity <- summary_at_baseline_maturity[
  order(summary_at_baseline_maturity$ilb_share),
]
summary_rows <- vapply(
  seq_len(nrow(summary_at_baseline_maturity)),
  function(i) {
    row <- summary_at_baseline_maturity[i, ]
    sprintf(
      paste0(
        "%.2f\\%% & %.3f & %.3f & %.3f & %.3f & %.3f \\\\"
      ),
      100 * row$ilb_share,
      row$price_taking_surplus_mean_percent_gdp,
      row$price_taking_surplus_sd_percent_gdp,
      row$equilibrium_surplus_mean_percent_gdp,
      row$equilibrium_surplus_sd_percent_gdp,
      row$equilibrium_adverse_growth_shift_percent_gdp
    )
  },
  character(1)
)
writeLines(
  c(
    "% Generated by post_estimation_debt_management_surplus_analysis.R; do not edit.",
    "\\begin{table}[htbp]",
    "\\centering",
    "\\small",
    "\\setlength{\\tabcolsep}{5pt}",
    "\\caption{Required-primary-surplus moments at the estimated average maturity}",
    "\\label{tab:surplus_strategy_summary}",
    "\\begin{threeparttable}",
    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lrrrrr@{}}",
    "\\toprule",
    "& \\multicolumn{2}{c}{Price-taking} & \\multicolumn{3}{c}{Equilibrium} \\\\",
    "\\cmidrule(lr){2-3} \\cmidrule(lr){4-6}",
    "ILB share & Mean & SD & Mean & SD & Adverse-growth exposure \\\\",
    "\\midrule",
    summary_rows,
    "\\bottomrule",
    "\\end{tabular*}",
    "\\begin{tablenotes}",
    "\\footnotesize",
    paste(
      "\\item \\textit{Note.} Mean and SD refer to four-quarter sums of",
      "the required primary surplus and are expressed as percent of GDP.",
      "Average maturity is held at its estimated value of",
      sprintf("%.2f years.", baseline_maturity),
      "Adverse-growth exposure is the linear-projection increase in the",
      "four-quarter required surplus associated with a one-standard-deviation",
      "decline in four-quarter real GDP growth."
    ),
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}"
  ),
  summary_tex_file
)

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(
  surplus_analysis, horizon_risk, summary_at_baseline_maturity,
  strategy_grid, strategy_results, baseline_maturity, baseline_ilb_share,
  maturity_grid, ilb_share_grid, risk_horizons_quarters, model_file,
  file = output_file
)

# ------------------------------------------------------------------------------
# Figures
# ------------------------------------------------------------------------------

surplus_analysis$ilb_share_plot <- round(surplus_analysis$ilb_share, 8)
share_values <- sort(unique(surplus_analysis$ilb_share_plot))
share_colors <- grDevices::hcl.colors(length(share_values), "BluYl")
share_colors[length(share_colors)] <- "#D9A900"
baseline_share <- round(baseline_ilb_share, 8)

plot_strategy_panel <- function(data,
                                risk_name,
                                cost_name,
                                efficient_name,
                                panel_title,
                                xlab,
                                xlim = NULL,
                                ylim = NULL,
                                legend_position = NULL) {
  graphics::plot(
    data[[risk_name]], data[[cost_name]],
    type = "n", xlab = xlab,
    ylab = "Cost: four-quarter mean required surplus (% of GDP)",
    main = panel_title, xlim = xlim, ylim = ylim
  )
  graphics::grid(col = "grey90", lty = 1)
  for (j in seq_along(share_values)) {
    curve <- data[data$ilb_share_plot == share_values[j], ]
    curve <- curve[order(curve$mean_maturity_years), ]
    graphics::lines(
      curve[[risk_name]], curve[[cost_name]],
      col = share_colors[j], lwd = 2
    )
    graphics::points(
      curve[[risk_name]], curve[[cost_name]],
      col = share_colors[j], bg = share_colors[j], pch = 21, cex = 0.9
    )
  }

  efficient <- data[data[[efficient_name]], ]
  efficient <- efficient[order(efficient[[risk_name]]), ]
  graphics::lines(
    efficient[[risk_name]], efficient[[cost_name]],
    col = "black", lwd = 1.6, lty = 3
  )
  graphics::points(
    efficient[[risk_name]], efficient[[cost_name]],
    pch = 5, col = "black", lwd = 1.2, cex = 1.22
  )

  baseline <- data[data$is_baseline, ]
  graphics::points(
    baseline[[risk_name]], baseline[[cost_name]],
    pch = 8, col = "red3", cex = 1.55, lwd = 2
  )
  graphics::text(
    baseline[[risk_name]], baseline[[cost_name]],
    labels = "Estimated strategy", pos = 4, offset = 0.55,
    col = "red3", cex = 0.82
  )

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
    mean(arrow_x), mean(arrow_y), labels = "Longer maturity",
    pos = 2, offset = 0.55, col = share_colors[1], cex = 0.78
  )

  if (!is.null(legend_position)) {
    graphics::legend(
      legend_position,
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
      bty = "n", cex = 0.92, title = "Strategy curves"
    )
  }
}

common_risk_range <- range(c(
  surplus_analysis$price_taking_surplus_sd_percent_gdp,
  surplus_analysis$equilibrium_surplus_sd_percent_gdp
), na.rm = TRUE)
common_cost_range <- range(c(
  surplus_analysis$price_taking_surplus_mean_percent_gdp,
  surplus_analysis$equilibrium_surplus_mean_percent_gdp
), na.rm = TRUE)
pad_range <- function(x, fraction = 0.06) {
  width <- diff(x)
  if (!is.finite(width) || width <= 0) {
    width <- max(abs(x), 1) * 0.1
  }
  x + c(-1, 1) * fraction * width
}
common_risk_range <- pad_range(common_risk_range)
common_cost_range <- pad_range(common_cost_range)

dir.create(dirname(comparison_plot_file), recursive = TRUE,
           showWarnings = FALSE)
grDevices::pdf(
  comparison_plot_file,
  width = 13.2, height = 5.8, family = "Helvetica"
)
op <- graphics::par(
  mfrow = c(1, 2), mar = c(5.0, 5.0, 2.3, 0.8),
  oma = c(0.2, 0.4, 0.2, 0.2), mgp = c(3.1, 0.85, 0), las = 1
)
plot_strategy_panel(
  surplus_analysis,
  risk_name = "price_taking_surplus_sd_percent_gdp",
  cost_name = "price_taking_surplus_mean_percent_gdp",
  efficient_name = "is_price_taking_efficient",
  panel_title = "A. Prices held fixed",
  xlab = "Risk: four-quarter SD (% of GDP)",
  xlim = common_risk_range,
  ylim = common_cost_range
)
plot_strategy_panel(
  surplus_analysis,
  risk_name = "equilibrium_surplus_sd_percent_gdp",
  cost_name = "equilibrium_surplus_mean_percent_gdp",
  efficient_name = "is_equilibrium_efficient",
  panel_title = "B. Equilibrium prices re-solved",
  xlab = "Risk: four-quarter SD (% of GDP)",
  xlim = common_risk_range,
  ylim = common_cost_range,
  legend_position = "bottomright"
)
graphics::par(op)
grDevices::dev.off()

# Fiscal-risk diagnostics: bad-times exposure and the horizon profile for four
# representative strategies.
longest_resolved <- max(surplus_analysis$mean_maturity_years[
  surplus_analysis$converged & abs(surplus_analysis$ilb_share - baseline_ilb_share) < 1e-10
])
selected_strategy_ids <- c(
  surplus_analysis$strategy_id[surplus_analysis$is_baseline],
  surplus_analysis$strategy_id[
    abs(surplus_analysis$mean_maturity_years - min(maturity_grid)) < 1e-10 &
      abs(surplus_analysis$ilb_share - baseline_ilb_share) < 1e-10
  ],
  surplus_analysis$strategy_id[
    abs(surplus_analysis$mean_maturity_years - longest_resolved) < 1e-10 &
      abs(surplus_analysis$ilb_share - baseline_ilb_share) < 1e-10
  ],
  surplus_analysis$strategy_id[
    abs(surplus_analysis$mean_maturity_years - baseline_maturity) < 1e-10 &
      abs(surplus_analysis$ilb_share - max(ilb_share_grid)) < 1e-10
  ]
)

selected_labels <- c(
  "Estimated strategy",
  sprintf("Short maturity (%.2f y)", min(maturity_grid)),
  sprintf("Long maturity (%.2f y)", longest_resolved),
  sprintf("20%% ILBs (%.2f y)", baseline_maturity)
)
keep_strategy <- !duplicated(selected_strategy_ids)
selected_strategy_ids <- selected_strategy_ids[keep_strategy]
selected_labels <- selected_labels[keep_strategy]
selected_colors <- c("black", "#2C7FB8", "#7FCDBB", "#D9A900")[keep_strategy]
selected_pch <- c(8, 21, 22, 24)[keep_strategy]

grDevices::pdf(
  diagnostics_plot_file,
  width = 13.2, height = 5.8, family = "Helvetica"
)
op <- graphics::par(
  mfrow = c(1, 2), mar = c(5.0, 5.0, 2.3, 0.8),
  oma = c(0.2, 0.4, 0.2, 0.2), mgp = c(3.1, 0.85, 0), las = 1
)
plot_strategy_panel(
  surplus_analysis,
  risk_name = "equilibrium_adverse_growth_shift_percent_gdp",
  cost_name = "equilibrium_surplus_mean_percent_gdp",
  efficient_name = "is_bad_times_efficient",
  panel_title = "A. Bad-times fiscal exposure",
  xlab = "Required-surplus increase after adverse growth (% of GDP)",
  legend_position = "topright"
)

selected_horizons <- horizon_risk[
  horizon_risk$benchmark == "equilibrium" &
    horizon_risk$strategy_id %in% selected_strategy_ids,
]
graphics::plot(
  range(selected_horizons$horizon_years),
  range(selected_horizons$cumulative_surplus_sd_percent_gdp),
  type = "n", xlab = "Aggregation horizon (years)",
  ylab = "SD of cumulative required surplus (% of GDP)",
  main = "B. Fiscal risk across horizons",
  xaxt = "n"
)
graphics::axis(1, at = risk_horizons_quarters / spec$freq)
graphics::grid(col = "grey90", lty = 1)
for (j in seq_along(selected_strategy_ids)) {
  curve <- selected_horizons[
    selected_horizons$strategy_id == selected_strategy_ids[j],
  ]
  curve <- curve[order(curve$horizon_years), ]
  graphics::lines(
    curve$horizon_years, curve$cumulative_surplus_sd_percent_gdp,
    col = selected_colors[j], lwd = 2
  )
  graphics::points(
    curve$horizon_years, curve$cumulative_surplus_sd_percent_gdp,
    col = selected_colors[j], bg = selected_colors[j],
    pch = selected_pch[j], cex = 1.0, lwd = 1.5
  )
}
graphics::legend(
  "topleft", legend = selected_labels,
  col = selected_colors, pch = selected_pch, pt.bg = selected_colors,
  lty = 1, lwd = 2, bty = "n", cex = 0.90
)
graphics::par(op)
grDevices::dev.off()

cat("Saved surplus analysis to: ", output_file, "\n", sep = "")
cat("Saved strategy CSV to: ", analysis_csv_file, "\n", sep = "")
cat("Saved horizon CSV to: ", horizon_csv_file, "\n", sep = "")
source("Scripts/model/runs/post_estimation_debt_management_fiscal_risk_table.R")
cat("Saved surplus summary table to: ", summary_tex_file, "\n", sep = "")
cat("Saved equilibrium-comparison figure to: ", comparison_plot_file,
    "\n", sep = "")
cat("Saved fiscal-risk diagnostics to: ", diagnostics_plot_file,
    "\n", sep = "")
