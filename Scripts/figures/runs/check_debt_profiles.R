# Inspect issuance and repayment profiles for one quarter ----------------------
#
# This script uses cached `Data/auctions.Rda` and the chart helper functions to
# inspect the cash-flow profile of:
#   1. securities issued during a quarter;
#   2. the repayment schedule of securities outstanding at the start of a quarter.
#
# Source from the Codes_RW project root:
#   source("Scripts/figures/runs/check_debt_profiles.R")
#   profiles <- check_debt_profiles(2024, 2)

source("Scripts/figures/functions/functions_charts.R")

check_debt_profiles <- function(year,
                                quarter,
                                indic_yearly = FALSE,
                                discount_payoffs = TRUE,
                                plot_profiles = interactive(),
                                output_file = NULL,
                                auctions_file = "Data/auctions.Rda") {
  if (!quarter %in% 1:4) {
    stop("`quarter` must be an integer between 1 and 4.", call. = FALSE)
  }
  if (!file.exists(auctions_file)) {
    stop("Missing ", auctions_file, ". Run the data pipeline first.", call. = FALSE)
  }
  
  load(auctions_file)
  
  opened_pdf <- FALSE
  if (!is.null(output_file)) {
    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    pdf(output_file, width = 10, height = 8)
    opened_pdf <- TRUE
    plot_profiles <- TRUE
  }
  
  old_par <- par(no.readonly = TRUE)
  on.exit({
    par(old_par)
    if (opened_pdf) {
      dev.off()
    }
  }, add = TRUE)
  if (isTRUE(plot_profiles)) {
    par(mfrow = c(2, 2))
  }
  
  profile_one <- function(label, tips_flag, kind) {
    title <- paste0(label, " ", kind, ", ", year, " Q", quarter)
    if (kind == "issuance") {
      make_chart_issuances_data(
        auctions, GDP,
        first_year = year,
        first_quarter = quarter,
        last_year = year,
        last_quarter = quarter,
        indic_TIPS = tips_flag,
        indic_yearly = indic_yearly,
        discount_payoffs = discount_payoffs,
        main.t = title
      )
    } else {
      make_chart_schedule_data(
        auctions, GDP,
        first_year = year,
        first_quarter = quarter,
        last_year = year,
        last_quarter = quarter,
        indic_TIPS = tips_flag,
        indic_yearly = indic_yearly,
        discount_payoffs = discount_payoffs,
        main.t = title
      )
    }
  }
  
  out <- list(
    nominal_issuance = profile_one("Nominal", "No", "issuance"),
    tips_issuance = profile_one("TIPS", "Yes", "issuance"),
    nominal_schedule = profile_one("Nominal", "No", "schedule"),
    tips_schedule = profile_one("TIPS", "Yes", "schedule")
  )
  
  out$summary <- data.frame(
    profile = names(out),
    total_share_gdp = c(
      sum(out$nominal_issuance$avg_Issuances_GDP, na.rm = TRUE),
      sum(out$tips_issuance$avg_Issuances_GDP, na.rm = TRUE),
      sum(out$nominal_schedule$avg_redemptions, na.rm = TRUE),
      sum(out$tips_schedule$avg_redemptions, na.rm = TRUE)
    )
  )
  
  print(out$summary, row.names = FALSE)
  if (!is.null(output_file)) {
    message("Saved figure to: ", output_file)
  }
  invisible(out)
}
