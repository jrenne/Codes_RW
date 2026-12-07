# ==============================================================================
# Selected parameter estimates table
#
# Output:
#   Results/tables/model/complete_model_selected_parameter_estimates.tex
#
# This script reads the current complete-model result and writes the TeX table
# fragment included in the paper. Run it after updating complete_best_model.Rda.
# ==============================================================================

source("Scripts/model/functions/complete_model_functions.R")

model_file <- "Results/model/complete_best_model.Rda"
fallback_model_file <- "Results/model/complete_model_estimation.Rda"
output_file <- "Results/tables/model/complete_model_selected_parameter_estimates.tex"
sync_overleaf <- identical(Sys.getenv("RW_SYNC_OVERLEAF", "0"), "1")
overleaf_dir <- Sys.getenv("RW_OVERLEAF_DIR", "../../Overleaf/RW")
overleaf_output_file <- file.path(
  overleaf_dir, "Tables", "complete_model_selected_parameter_estimates.tex"
)

model_result <- load_complete_model_result(model_file, fallback_model_file)
model_file <- model_result$model_file
spec <- model_result$spec

fmt <- function(x, digits = 3) {
  if (!is.finite(x)) return("--")
  if (x != 0 && abs(x) < 1e-3) {
    scientific <- formatC(x, digits = digits - 1L, format = "e")
    parts <- strsplit(scientific, "e", fixed = TRUE)[[1L]]
    return(sprintf("$%s \\times 10^{%d}$", parts[[1L]], as.integer(parts[[2L]])))
  }
  formatC(x, digits = digits, format = "fg", flag = "#")
}

fmt_fixed <- function(x, digits = 2) {
  formatC(x, digits = digits, format = "f")
}

add_row <- function(block, parameter, estimate, defined_in) {
  paste0(block, " & ", parameter, " & ", estimate, " & ", defined_in, " \\\\")
}

pi_bar_percent <- 100 * spec$pi_bar_ann
delta_0_percent <- 100 * (spec$pi_bar_ann + spec$real_rate_bar_ann)
bar_d_G <- spec$gov$bar[["d"]]
gov_bar <- spec$gov$bar[c("d", "M", "pi")]
bar_s_G_dollar <- sum(spec$gov$lambda_nom[, c("d", "M", "pi")] %*% gov_bar)
bar_s_G_pi <- sum(spec$gov$lambda_tips[, c("d", "M", "pi")] %*% gov_bar)
bar_d_P_dollar <- spec$private$share * bar_s_G_dollar
bar_d_P_pi <- spec$private$share * bar_s_G_pi

trend <- spec$inflation_trend
inflation_rows <- if (is.null(trend)) {
  c(
    add_row("Macro persistence", "$\\phi_\\pi$",
            fmt(spec$macro$phi_pi, 4), "\\eqref{eq:macro_LSCpi}"),
    add_row("Macro inflation loadings", "$\\gamma_L$",
            fmt(spec$macro$gamma_L, 4), "\\eqref{eq:macro_LSCpi}"),
    add_row("Macro inflation loadings", "$\\gamma_S$",
            fmt(spec$macro$gamma_S, 4), "\\eqref{eq:macro_LSCpi}"),
    add_row("Macro inflation loadings", "$\\gamma_C$",
            fmt(spec$macro$gamma_C, 4), "\\eqref{eq:macro_LSCpi}")
  )
} else {
  c(
    add_row("Inflation trend", "$\\lambda$", fmt(trend$lambda, 4), "Trend loading"),
    add_row("Inflation gap", "$\\rho_z$", fmt(trend$rho_z, 4), "Gap persistence")
  )
}
inflation_shock_row <- if (is.null(trend)) {
  add_row("Macro shock s.d.", "$\\sigma_\\pi$",
          fmt(spec$state_sd[["pi"]], 3), "\\eqref{eq:macro_LSCpi}")
} else {
  add_row("Inflation gap shock s.d.", "$\\sigma_z$",
          fmt(spec$state_sd[["pi"]], 3), "Gap innovation")
}
debt <- spec$debt_transition
debt_persistence_rows <- if (is.null(debt)) {
  add_row("Government persistence", "$\\rho_{G,d}$",
          fmt(spec$gov$rho[["d"]], 4), "\\eqref{eq:gov_factor_dyn}")
} else {
  model <- make_complete_model_from_spec(spec)
  c(add_row("Debt persistence before carry", "$\\rho_0$", fmt(debt$rho0, 4), "Preliminary calibration"),
    add_row("Debt persistence including carry", "$\\rho_{G,d}$",
            fmt(model$Phi["d_G", "d_G"], 4), "Implied by the debt transition"))
}
debt_macro_rows <- if (is.null(debt)) {
  c(add_row("Government macro loadings", "$\\psi_{G,d}^{r}$",
            fmt(spec$gov$macro_r[["d"]], 4), "\\eqref{eq:gov_factor_dyn}"),
    add_row("Government macro loadings", "$\\psi_{G,d}^{\\pi}$",
            fmt(spec$gov$macro_pi[["d"]], 4), "\\eqref{eq:gov_factor_dyn}"))
}

rows <- c(
  add_row("Long-run macro means", "$\\bar\\pi$",
          fmt_fixed(pi_bar_percent, 2), "\\eqref{eq:macro_uncond_means}"),
  add_row("Long-run macro means", "$\\delta_0$",
          fmt_fixed(delta_0_percent, 3),
          "\\eqref{eq:short_rate_LSC}, \\eqref{eq:macro_uncond_means}"),
  add_row("Arbitrageurs", "$\\gamma$",
          fmt(spec$gamma, 4),
          "\\eqref{eq:objVVarbitrageurs}, \\eqref{eq:generalRecursa}"),
  add_row("Arbitrageurs", "$\\vartheta$",
          fmt(inflation_deflation_weight(spec), 4),
          "\\eqref{eq:partial_gross_returns}"),
  add_row("Private preferred habitat", "$\\chi_P$",
          fmt(spec$private$share, 4), "\\eqref{eq:private_ph_share}"),
  add_row("Government mean (sample)", "$\\bar d_G$",
          fmt(bar_d_G, 4), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Government supply mean", "$\\bar s_G^\\pi$",
          fmt(bar_s_G_pi, 4), "\\eqref{eq:gov_supply_means}"),
  add_row("Private mean (implied)", "$\\bar d_P^\\$$",
          fmt(bar_d_P_dollar, 4), "\\eqref{eq:private_ph_share}"),
  add_row("Private mean (implied)", "$\\bar d_P^\\pi$",
          fmt(bar_d_P_pi, 4), "\\eqref{eq:private_ph_share}"),
  "\\midrule",
  add_row("Macro persistence", "$\\phi_L$",
          fmt(spec$macro$phi_L, 4), "\\eqref{eq:macro_LSCpi}"),
  add_row("Macro persistence", "$\\phi_S$",
          fmt(spec$macro$phi_S, 4), "\\eqref{eq:macro_LSCpi}"),
  add_row("Macro persistence", "$\\phi_{SC}$",
          fmt(spec$macro$phi_SC, 4), "\\eqref{eq:macro_LSCpi}"),
  add_row("Macro persistence", "$\\phi_C$",
          fmt(spec$macro$phi_C, 4), "\\eqref{eq:macro_LSCpi}"),
  inflation_rows,
  debt_persistence_rows,
  add_row("Government persistence", "$\\rho_{G,M}$",
          fmt(spec$gov$rho[["M"]], 4), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Government persistence", "$\\rho_{G,\\pi}$",
          fmt(spec$gov$rho[["pi"]], 4), "\\eqref{eq:gov_factor_dyn}"),
  debt_macro_rows,
  add_row("Government macro loadings", "$\\psi_{G,M}^{r}$",
          fmt(spec$gov$macro_r[["M"]], 4), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Government macro loadings", "$\\psi_{G,\\pi}^{r}$",
          fmt(spec$gov$macro_r[["pi"]], 4), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Government macro loadings", "$\\psi_{G,M}^{\\pi}$",
          fmt(spec$gov$macro_pi[["M"]], 4), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Government macro loadings", "$\\psi_{G,\\pi}^{\\pi}$",
          fmt(spec$gov$macro_pi[["pi"]], 4), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Government maturity loading", "$\\kappa_M$",
          fmt(spec$gov$lambda_spec$maturity_curvature, 4),
          "\\eqref{eq:gov_maturity_tilt}"),
  add_row("Private persistence", "$\\rho_{P,\\$}$",
          fmt(spec$private$rho[["dollar"]], 4), "\\eqref{eq:private_ph_dyn}"),
  add_row("Private persistence", "$\\rho_{P,\\pi}$",
          fmt(spec$private$rho[["pi"]], 4), "\\eqref{eq:private_ph_dyn}"),
  "\\midrule",
  add_row("Private loadings", "$\\theta_{1,\\$}$",
          fmt(spec$private$lambda_P_dollar_beta[["theta1"]], 4),
          "\\eqref{eq:private_ph_beta_loadings}"),
  add_row("Private loadings", "$\\theta_{2,\\$}$",
          fmt(spec$private$lambda_P_dollar_beta[["theta2"]], 4),
          "\\eqref{eq:private_ph_beta_loadings}"),
  "\\midrule",
  add_row("Macro shock s.d.", "$\\sigma_L$",
          fmt(spec$state_sd[["L"]], 3), "\\eqref{eq:macro_LSCpi}"),
  add_row("Macro shock s.d.", "$\\sigma_S$",
          fmt(spec$state_sd[["S"]], 3), "\\eqref{eq:macro_LSCpi}"),
  add_row("Macro shock s.d.", "$\\sigma_C$",
          fmt(spec$state_sd[["C"]], 3), "\\eqref{eq:macro_LSCpi}"),
  inflation_shock_row,
  add_row("Government shock s.d.", "$\\sigma_{G,d}$",
          fmt(spec$state_sd[["d_G"]], 3),
          if (is.null(debt)) "\\eqref{eq:gov_factor_dyn}" else "Preliminary residual innovation"),
  add_row("Government shock s.d.", "$\\sigma_{G,M}$",
          fmt(spec$state_sd[["ell_G_M"]], 3), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Government shock s.d.", "$\\sigma_{G,\\pi}$",
          fmt(spec$state_sd[["ell_G_pi"]], 3), "\\eqref{eq:gov_factor_dyn}"),
  add_row("Private shock s.d.", "$\\sigma_{P,\\$}$",
          fmt(spec$state_sd[["d_P_dollar"]], 3), "\\eqref{eq:private_ph_dyn}"),
  add_row("Private shock s.d.", "$\\sigma_{P,\\pi}$",
          fmt(spec$state_sd[["d_P_pi"]], 3), "\\eqref{eq:private_ph_dyn}")
)

paper_lines <- c(
  "\\begin{table}[p]",
  "\\centering",
  "\\small",
  "\\renewcommand{\\arraystretch}{0.91}",
  "\\caption{Selected Parameters and Long-Run Means}",
  "\\label{tab:parameter_estimates}",
  "\\begin{threeparttable}",
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}llrl@{}}",
  "\\toprule",
  "Block & Parameter & Value & Defined in \\\\",
  "\\midrule",
  rows,
  "\\bottomrule",
  "\\end{tabular*}",
  "\\begin{tablenotes}",
  "\\footnotesize",
  "\\item \\textit{Note.} The table reports selected parameters and long-run means for the U.S. baseline specification. The entries for $\\bar\\pi$ and $\\delta_0$ are annualized and expressed in percent; $\\bar\\pi$ is anchored to the sample mean of the ten-year inflation survey and $\\delta_0$ to the sample mean of the short nominal rate. The means of $L_t$, $S_t$, and $C_t$ are normalized to zero. The government scale mean $\\bar d_G$ and the benchmark TIPS share are calibrated to their sample counterparts, while $\\bar\\ell_G^M=\\bar\\ell_G^\\pi=0$ are normalizations. The reported $\\bar s_G^\\pi$ is the resulting average TIPS supply. Private means satisfy $\\bar d_P^j=\\chi_P\\bar s_G^j$ and are not additional free parameters. Debt and demand quantities are fractions of GDP. Shock standard deviations are in model units. Government debt-level loading parameters are omitted and reported in the loading figures and appendix.",
  "\\end{tablenotes}",
  "\\end{threeparttable}",
  "\\end{table}"
)

make_slide_table <- function(label, title, font_size, arraystretch,
                             slide_rows, note = NULL) {
  c(
    paste0("\\begin{frame}[label=", label, "]{",
           "\\appendixtitle{Appendix -- Parameters: ", title,
           "}{estimation_results}}"),
    "\\centering",
    font_size,
    paste0("\\renewcommand{\\arraystretch}{", arraystretch, "}"),
    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}llrl@{}}",
    "\\toprule",
    "Block & Parameter & Value & Defined in \\\\",
    "\\midrule",
    slide_rows,
    "\\bottomrule",
    "\\end{tabular*}",
    if (!is.null(note)) c("", "\\medskip", note),
    "\\end{frame}"
  )
}

means_slide_rows <- rows[1:8]
macro_slide_rows <- c(grep("^(Macro persistence|Macro inflation|Inflation trend|Inflation gap &)", rows, value = TRUE),
                     "\\midrule", grep("^(Macro shock|Inflation gap shock)", rows, value = TRUE))
government_slide_rows <- c(
  grep("^(Government persistence|Debt persistence)", rows, value = TRUE), "\\midrule",
  grep("^Government (macro|maturity) loading", rows, value = TRUE), "\\midrule",
  grep("^Government shock", rows, value = TRUE)
)
private_slide_rows <- c(
  grep("^Private persistence", rows, value = TRUE), "\\midrule",
  grep("^Private loadings", rows, value = TRUE), "\\midrule",
  grep("^Private shock", rows, value = TRUE)
)

slide_lines <- c(
  make_slide_table(
    "parameter_estimates_macro", "long-run means", "\\footnotesize", "1.18",
    means_slide_rows,
    paste0(
      "Government factor means are sample-calibrated or normalized; $\\bar s_G^\\pi$ ",
      "is an implied supply mean. Private means are implied by $\\chi_P$."
    )
  ),
  "",
  make_slide_table(
    "parameter_estimates_macro_dynamics", "macro dynamics",
    "\\footnotesize", "1.18",
    macro_slide_rows
  ),
  "",
  make_slide_table(
    "parameter_estimates_gov", "government debt", "\\footnotesize", "1.10",
    government_slide_rows
  ),
  "",
  make_slide_table(
    "parameter_estimates_private", "private PH",
    "\\footnotesize", "1.24", private_slide_rows,
    paste0(
      "The $\\theta$ parameters control the nominal maturity profile in ",
      "\\eqref{eq:private_ph_beta_loadings}; the private ILB profile is fixed ",
      "to the average observed TIPS maturity distribution."
    )
  )
)

# A single generated file serves both documents. The paper includes the full
# table by default; beamer.tex defines \selectedParameterSlides before input to
# request the four presentation-sized tables built from the same estimates.
lines <- c(
  "% Generated by post_estimation_selected_parameter_table.R; do not edit.",
  "\\ifdefined\\selectedParameterSlides",
  slide_lines,
  "\\else",
  paper_lines,
  "\\fi"
)

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
writeLines(lines, output_file)

synced_to_overleaf <- FALSE
if (sync_overleaf && dir.exists(dirname(overleaf_output_file))) {
  synced_to_overleaf <- isTRUE(
    file.copy(output_file, overleaf_output_file, overwrite = TRUE)
  )
}

cat("Loaded complete model from: ", model_file, "\n", sep = "")
cat("Saved selected-parameter table/slides to: ", output_file, "\n", sep = "")
if (synced_to_overleaf) {
  cat("Synced selected-parameter table/slides to: ", overleaf_output_file, "\n",
      sep = "")
}
