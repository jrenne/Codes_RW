# Build issuance and debt repayment schedule matrices --------------------------

source("Scripts/config.R")

build_issuance_schedule <- function(auctions_file = file.path(DATA_DIR, "auctions.Rda"),
                                    macro_data_file = file.path(DATA_DIR, "macro_data.Rda"),
                                    first_year = 2000,
                                    first_quarter = 1,
                                    last_year = 2024,
                                    last_quarter = 4,
                                    output_file = file.path(DATA_DIR, "Issuances_and_Schedules.Rda")) {
  source("Scripts/figures/functions/functions_charts.R")
  load(auctions_file)
  macro_env <- new.env(parent = emptyenv())
  load(macro_data_file, envir = macro_env)
  nominal_discount <- make_gsw_discount_function(macro_env$DATA, "nominal")
  
  matrix_Issuances_promised <- NULL
  matrix_Issuances_market_value <- NULL
  matrix_Schedule_promised <- NULL
  matrix_Schedule_market_value <- NULL
  
  quarter_grid <- expand.grid(Year = first_year:last_year, Quarter = 1:4)
  quarter_grid <- quarter_grid[
    (quarter_grid$Year > first_year |
       quarter_grid$Quarter >= first_quarter) &
      (quarter_grid$Year < last_year |
         quarter_grid$Quarter <= last_quarter),
  ]
  quarter_grid <- quarter_grid[order(quarter_grid$Year, quarter_grid$Quarter), ]
  
  for (i in seq_len(nrow(quarter_grid))) {
    Year <- quarter_grid$Year[i]
    Quarter <- quarter_grid$Quarter[i]
      res_issuances_promised <- make_chart_issuances_data(
        auctions, GDP,
        first_year = Year,
        first_quarter = Quarter,
        last_year = Year,
        last_quarter = Quarter,
        indic_TIPS = "No",
        indic_yearly = FALSE,
        discount_payoffs = FALSE,
        min_maturity = 1,
        plot_chart = FALSE
      )
      res_issuances_market_value <- make_chart_issuances_data(
        auctions, GDP,
        first_year = Year,
        first_quarter = Quarter,
        last_year = Year,
        last_quarter = Quarter,
        indic_TIPS = "No",
        indic_yearly = FALSE,
        discount_payoffs = TRUE,
        discount_function = nominal_discount,
        min_maturity = 1,
        plot_chart = FALSE
      )
      matrix_Issuances_promised <- rbind(
        matrix_Issuances_promised,
        res_issuances_promised$avg_Issuances_GDP
      )
      matrix_Issuances_market_value <- rbind(
        matrix_Issuances_market_value,
        res_issuances_market_value$avg_Issuances_GDP
      )

      res_schedule_promised <- make_chart_schedule_data(
        auctions, GDP,
        first_year = Year,
        first_quarter = Quarter,
        last_year = Year,
        last_quarter = Quarter,
        indic_TIPS = "No",
        indic_yearly = FALSE,
        discount_payoffs = FALSE,
        plot_chart = FALSE
      )
      res_schedule_market_value <- make_chart_schedule_data(
        auctions, GDP,
        first_year = Year,
        first_quarter = Quarter,
        last_year = Year,
        last_quarter = Quarter,
        indic_TIPS = "No",
        indic_yearly = FALSE,
        discount_payoffs = TRUE,
        discount_function = nominal_discount,
        plot_chart = FALSE
      )
      matrix_Schedule_promised <- rbind(
        matrix_Schedule_promised,
        res_schedule_promised$avg_redemptions
      )
      matrix_Schedule_market_value <- rbind(
        matrix_Schedule_market_value,
        res_schedule_market_value$avg_redemptions
      )
  }

  # Backward-compatible aliases now have the theoretically correct meaning:
  # discounted issuance and debt schedules at contemporaneous zero-coupon rates.
  matrix_Issuances <- matrix_Issuances_market_value
  matrix_Schedule <- matrix_Schedule_market_value
  save(matrix_Issuances, matrix_Schedule,
       matrix_Issuances_promised, matrix_Issuances_market_value,
       matrix_Schedule_promised, matrix_Schedule_market_value,
       file = output_file)
  
  invisible(list(
    matrix_Issuances = matrix_Issuances,
    matrix_Schedule = matrix_Schedule,
    matrix_Issuances_promised = matrix_Issuances_promised,
    matrix_Issuances_market_value = matrix_Issuances_market_value,
    matrix_Schedule_promised = matrix_Schedule_promised,
    matrix_Schedule_market_value = matrix_Schedule_market_value
  ))
}

build_issuance_schedule_with_TIPS <- function(auctions_file = file.path(DATA_DIR, "auctions.Rda"),
                                              macro_data_file = file.path(DATA_DIR, "macro_data.Rda"),
                                              first_year = 1997,
                                              first_quarter = 1,
                                              last_year = 2026,
                                              last_quarter = 1,
                                              H = 120L,
                                              output_file = file.path(DATA_DIR, "Issuances_and_Schedules_with_TIPS.Rda")) {
  H <- as.integer(H)
  if (length(H) != 1L || !is.finite(H) || H < 1L) {
    stop("H must be one positive integer number of quarterly buckets.",
         call. = FALSE)
  }
  source("Scripts/figures/functions/functions_charts.R")
  load(auctions_file)
  macro_env <- new.env(parent = emptyenv())
  load(macro_data_file, envir = macro_env)
  nominal_discount <- make_gsw_discount_function(macro_env$DATA, "nominal")
  tips_discount <- make_gsw_discount_function(macro_env$DATA, "real")
  tips_index_ratio <- make_tips_index_ratio_function(macro_env$DATA, auctions)
  
  keep_h <- function(x) {
    out <- rep(0, H)
    n <- min(length(x), H)
    out[seq_len(n)] <- x[seq_len(n)]
    out
  }
  
  dates <- as.Date(character())
  matrix_Issuances_nominal_promised <- NULL
  matrix_Issuances_TIPS_promised <- NULL
  matrix_Schedule_nominal_promised <- NULL
  matrix_Schedule_TIPS_promised <- NULL
  matrix_Issuances_nominal_market_value <- NULL
  matrix_Issuances_TIPS_market_value <- NULL
  matrix_Schedule_nominal_market_value <- NULL
  matrix_Schedule_TIPS_market_value <- NULL

  make_profiles <- function(year, quarter, tips, discount_function) {
    common <- list(
      auctions = auctions, GDP = GDP,
      first_year = year, first_quarter = quarter,
      last_year = year, last_quarter = quarter,
      indic_TIPS = tips, indic_yearly = FALSE,
      tips_index_function = if (identical(tips, "Yes")) tips_index_ratio else NULL,
      include_frn = FALSE,
      plot_chart = FALSE
    )
    list(
      issuance_promised = do.call(
        make_chart_issuances_data,
        c(common, list(discount_payoffs = FALSE, min_maturity = 1))
      )$avg_Issuances_GDP,
      issuance_market_value = do.call(
        make_chart_issuances_data,
        c(common, list(discount_payoffs = TRUE,
                       discount_function = discount_function,
                       min_maturity = 1))
      )$avg_Issuances_GDP,
      schedule_promised = do.call(
        make_chart_schedule_data,
        c(common, list(discount_payoffs = FALSE))
      )$avg_redemptions,
      schedule_market_value = do.call(
        make_chart_schedule_data,
        c(common, list(discount_payoffs = TRUE,
                       discount_function = discount_function))
      )$avg_redemptions
    )
  }
  
  quarter_grid <- expand.grid(Year = first_year:last_year, Quarter = 1:4)
  quarter_grid <- quarter_grid[
    (quarter_grid$Year > first_year |
       quarter_grid$Quarter >= first_quarter) &
      (quarter_grid$Year < last_year |
         quarter_grid$Quarter <= last_quarter),
  ]
  quarter_grid <- quarter_grid[order(quarter_grid$Year, quarter_grid$Quarter), ]
  
  for (i in seq_len(nrow(quarter_grid))) {
    Year <- quarter_grid$Year[i]
    Quarter <- quarter_grid$Quarter[i]
      dates <- c(dates, as.Date(sprintf("%d-%02d-01", Year, 3 * Quarter - 2)))
      
      nominal <- make_profiles(Year, Quarter, "No", nominal_discount)
      tips <- make_profiles(Year, Quarter, "Yes", tips_discount)

      matrix_Issuances_nominal_promised <- rbind(
        matrix_Issuances_nominal_promised, keep_h(nominal$issuance_promised))
      matrix_Issuances_TIPS_promised <- rbind(
        matrix_Issuances_TIPS_promised, keep_h(tips$issuance_promised))
      matrix_Schedule_nominal_promised <- rbind(
        matrix_Schedule_nominal_promised, keep_h(nominal$schedule_promised))
      matrix_Schedule_TIPS_promised <- rbind(
        matrix_Schedule_TIPS_promised, keep_h(tips$schedule_promised))
      matrix_Issuances_nominal_market_value <- rbind(
        matrix_Issuances_nominal_market_value, keep_h(nominal$issuance_market_value))
      matrix_Issuances_TIPS_market_value <- rbind(
        matrix_Issuances_TIPS_market_value, keep_h(tips$issuance_market_value))
      matrix_Schedule_nominal_market_value <- rbind(
        matrix_Schedule_nominal_market_value, keep_h(nominal$schedule_market_value))
      matrix_Schedule_TIPS_market_value <- rbind(
        matrix_Schedule_TIPS_market_value, keep_h(tips$schedule_market_value))
  }

  # The GSW real zero-coupon curve starts after the first TIPS auctions.  For
  # those early observations, valuation is unavailable even though the cash
  # flows are observed.  Use the undiscounted cash-flow amount only where the
  # corresponding market value is missing.  This affects 1997--98, when TIPS
  # were still a very small part of total Treasury debt, and avoids treating a
  # missing discount rate as zero issuance or zero outstanding debt.
  fill_missing_market_values <- function(market_value, promised) {
    use_promised <- !is.finite(market_value) & is.finite(promised)
    market_value[use_promised] <- promised[use_promised]
    market_value
  }
  matrix_Issuances_TIPS_market_value <- fill_missing_market_values(
    matrix_Issuances_TIPS_market_value,
    matrix_Issuances_TIPS_promised
  )
  matrix_Schedule_TIPS_market_value <- fill_missing_market_values(
    matrix_Schedule_TIPS_market_value,
    matrix_Schedule_TIPS_promised
  )

  matrices <- c(
    "matrix_Issuances_nominal_promised", "matrix_Issuances_TIPS_promised",
    "matrix_Schedule_nominal_promised", "matrix_Schedule_TIPS_promised",
    "matrix_Issuances_nominal_market_value", "matrix_Issuances_TIPS_market_value",
    "matrix_Schedule_nominal_market_value", "matrix_Schedule_TIPS_market_value"
  )
  for (matrix_name in matrices) {
    value <- get(matrix_name)
    colnames(value) <- paste0("h", seq_len(H))
    assign(matrix_name, value)
  }

  # Existing model code reads these four names. They now refer explicitly to
  # contemporaneous market values, consistent with s_G and iota_G in the paper.
  matrix_Issuances_nominal <- matrix_Issuances_nominal_market_value
  matrix_Issuances_TIPS <- matrix_Issuances_TIPS_market_value
  matrix_Schedule_nominal <- matrix_Schedule_nominal_market_value
  matrix_Schedule_TIPS <- matrix_Schedule_TIPS_market_value
  quantity_definitions <- list(
    promised = paste(
      "Undiscounted zero-coupon-equivalent principal and actual semiannual",
      "coupon cash flows constructed from auction face amounts. TIPS cash flows",
      "include accrued inflation through the observation date."
    ),
    market_value = paste(
      "The same cash flows discounted with quarterly GSW nominal or real",
      "zero-coupon yields, interpolated by maturity with flat endpoint",
      "extrapolation. Before the GSW real curve is available, missing TIPS",
      "valuations are replaced by their undiscounted cash-flow amounts."
    ),
    legacy_aliases = paste(
      "matrix_Issuances_nominal, matrix_Issuances_TIPS,",
      "matrix_Schedule_nominal, and matrix_Schedule_TIPS point to the",
      "market_value matrices."
    )
  )
  construction_metadata <- list(
    horizon_quarters = H,
    horizon_years = H / 4,
    frequency = 4L,
    date_labels = "quarter-start observation dates",
    issuance_timing = paste(
      "Securities settling after the preceding observation date and on or",
      "before the current observation date; aligned with the stock transition."
    ),
    coupon_timing = "Actual semiannual coupon dates inferred backward from maturity.",
    frn_treatment = "FRNs excluded from both issuance flows and debt stocks.",
    tips_indexation = paste(
      "Approximate accrued CPI ratio using quarterly CPIAUCSL lagged one quarter",
      "and the earliest observed issue date for each CUSIP; not the Treasury",
      "daily reference-index series."
    ),
    sample_first_date = min(dates),
    sample_last_date = max(dates),
    source = basename(auctions_file)
  )
  
  save(
    dates,
    matrix_Issuances_nominal,
    matrix_Issuances_TIPS,
    matrix_Schedule_nominal,
    matrix_Schedule_TIPS,
    matrix_Issuances_nominal_promised,
    matrix_Issuances_TIPS_promised,
    matrix_Schedule_nominal_promised,
    matrix_Schedule_TIPS_promised,
    matrix_Issuances_nominal_market_value,
    matrix_Issuances_TIPS_market_value,
    matrix_Schedule_nominal_market_value,
    matrix_Schedule_TIPS_market_value,
    quantity_definitions,
    construction_metadata,
    file = output_file
  )
  
  invisible(list(
    dates = dates,
    matrix_Issuances_nominal = matrix_Issuances_nominal,
    matrix_Issuances_TIPS = matrix_Issuances_TIPS,
    matrix_Schedule_nominal = matrix_Schedule_nominal,
    matrix_Schedule_TIPS = matrix_Schedule_TIPS,
    matrix_Issuances_nominal_promised = matrix_Issuances_nominal_promised,
    matrix_Issuances_TIPS_promised = matrix_Issuances_TIPS_promised,
    matrix_Schedule_nominal_promised = matrix_Schedule_nominal_promised,
    matrix_Schedule_TIPS_promised = matrix_Schedule_TIPS_promised,
    matrix_Issuances_nominal_market_value = matrix_Issuances_nominal_market_value,
    matrix_Issuances_TIPS_market_value = matrix_Issuances_TIPS_market_value,
    matrix_Schedule_nominal_market_value = matrix_Schedule_nominal_market_value,
    matrix_Schedule_TIPS_market_value = matrix_Schedule_TIPS_market_value,
    quantity_definitions = quantity_definitions,
    construction_metadata = construction_metadata
  ))
}
