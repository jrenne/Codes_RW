# Validate the maturity horizon and basic coverage of the Treasury schedule.

source("Scripts/config.R")

validate_issuance_schedule <- function(
    schedule_file = file.path(DATA_DIR, "Issuances_and_Schedules_with_TIPS.Rda"),
    auctions_file = file.path(DATA_DIR, "auctions.Rda"),
    mspd_file = file.path(DATA_DIR, "debt_mspd.Rda"),
    macro_file = file.path(DATA_DIR, "macro_data.Rda"),
    expected_H = MODEL_H_QUARTERS,
    output_file = file.path(
      PROJECT_DIR,
      "Results/tables/data/debt_schedule_horizon_validation.csv"
    )) {
  schedule_env <- new.env(parent = emptyenv())
  load(schedule_file, envir = schedule_env)

  matrix_names <- c(
    "matrix_Issuances_nominal_promised",
    "matrix_Issuances_TIPS_promised",
    "matrix_Schedule_nominal_promised",
    "matrix_Schedule_TIPS_promised",
    "matrix_Issuances_nominal_market_value",
    "matrix_Issuances_TIPS_market_value",
    "matrix_Schedule_nominal_market_value",
    "matrix_Schedule_TIPS_market_value"
  )
  required <- c("dates", "construction_metadata", matrix_names)
  missing <- required[!vapply(
    required,
    exists,
    logical(1),
    envir = schedule_env,
    inherits = FALSE
  )]
  if (length(missing) > 0L) {
    stop("Missing schedule object(s): ", paste(missing, collapse = ", "),
         call. = FALSE)
  }

  metadata <- schedule_env$construction_metadata
  if (!identical(as.integer(metadata$horizon_quarters), as.integer(expected_H))) {
    stop(
      "Schedule metadata report H = ", metadata$horizon_quarters,
      ", expected H = ", expected_H, ".",
      call. = FALSE
    )
  }

  matrices <- lapply(matrix_names, get, envir = schedule_env)
  names(matrices) <- matrix_names
  dimensions <- vapply(matrices, function(x) paste(dim(x), collapse = "x"),
                       character(1))
  expected_dimension <- paste(length(schedule_env$dates), expected_H, sep = "x")
  if (any(dimensions != expected_dimension)) {
    stop("Unexpected schedule dimensions: ",
         paste(unique(dimensions), collapse = ", "), call. = FALSE)
  }
  if (any(vapply(matrices, function(x) any(!is.finite(x)), logical(1)))) {
    stop("The schedule contains non-finite cells.", call. = FALSE)
  }
  if (any(vapply(matrices, function(x) any(x < 0), logical(1)))) {
    stop("The schedule contains negative cells.", call. = FALSE)
  }

  alias_pairs <- list(
    c("matrix_Issuances_nominal", "matrix_Issuances_nominal_market_value"),
    c("matrix_Issuances_TIPS", "matrix_Issuances_TIPS_market_value"),
    c("matrix_Schedule_nominal", "matrix_Schedule_nominal_market_value"),
    c("matrix_Schedule_TIPS", "matrix_Schedule_TIPS_market_value")
  )
  for (pair in alias_pairs) {
    if (!identical(get(pair[1L], schedule_env), get(pair[2L], schedule_env))) {
      stop("Legacy alias does not match its market-value matrix: ", pair[1L],
           call. = FALSE)
    }
  }

  dates <- as.Date(schedule_env$dates)
  quarter_index <- as.integer(format(dates, "%Y")) * 4L +
    (as.integer(format(dates, "%m")) - 1L) %/% 3L
  if (any(diff(quarter_index) != 1L)) {
    stop("Schedule dates are not a contiguous quarterly sequence.", call. = FALSE)
  }

  market_total <- rowSums(
    schedule_env$matrix_Schedule_nominal_market_value +
      schedule_env$matrix_Schedule_TIPS_market_value
  )
  promised_total <- rowSums(
    schedule_env$matrix_Schedule_nominal_promised +
      schedule_env$matrix_Schedule_TIPS_promised
  )
  if (any(market_total <= 0) || any(promised_total <= 0)) {
    stop("The reconstructed total debt schedule contains a zero row.",
         call. = FALSE)
  }

  first_ten_years <- seq_len(min(40L, expected_H))
  market_ten_year <- rowSums(
    schedule_env$matrix_Schedule_nominal_market_value[, first_ten_years,
                                                       drop = FALSE] +
      schedule_env$matrix_Schedule_TIPS_market_value[, first_ten_years,
                                                      drop = FALSE]
  )
  long_share <- (market_total - market_ten_year) / market_total

  auction_env <- new.env(parent = emptyenv())
  load(auctions_file, envir = auction_env)
  auctions <- auction_env$auctions
  GDP <- auction_env$GDP
  GDP$DATE <- as.Date(GDP$DATE)
  fixed_rate_auctions <- auctions[
    is.na(auctions$floating_rate) | auctions$floating_rate != "Yes", , drop = FALSE
  ]
  maturity_months <-
    (as.integer(format(fixed_rate_auctions$maturity_date, "%Y")) -
       as.integer(format(fixed_rate_auctions$issue_date, "%Y"))) * 12 +
    (as.integer(format(fixed_rate_auctions$maturity_date, "%m")) -
       as.integer(format(fixed_rate_auctions$issue_date, "%m"))) +
    (as.integer(format(fixed_rate_auctions$maturity_date, "%d")) -
       as.integer(format(fixed_rate_auctions$issue_date, "%d"))) / 30
  original_maturity_quarters <- round(maturity_months / 3)

  mspd_env <- new.env(parent = emptyenv())
  load(mspd_file, envir = mspd_env)
  mspd <- mspd_env$debt_mspd
  fixed_rate_classes <- c(
    "Bills", "Notes", "Bonds", "Inflation-Indexed Notes",
    "Inflation-Indexed Bonds", "Treasury Inflation-Protected Securities"
  )
  mspd <- mspd[
    mspd$security_type_desc == "Marketable" &
      mspd$security_class_desc %in% fixed_rate_classes, , drop = FALSE
  ]
  mspd$record_date <- as.Date(mspd$record_date)
  mspd <- stats::aggregate(
    debt_held_public_mil_amt ~ record_date,
    data = mspd,
    FUN = sum,
    na.rm = TRUE
  )
  # A quarter-start reconstructed stock is compared with the latest official
  # month-end strictly before that observation date.
  official_rows <- lapply(dates, function(date) {
    eligible <- which(mspd$record_date < date)
    if (length(eligible) == 0L) return(NULL)
    row <- mspd[max(eligible), , drop = FALSE]
    data.frame(qdate = date,
               official_record_date = row$record_date,
               debt_held_public_mil_amt = row$debt_held_public_mil_amt)
  })
  official <- do.call(rbind, official_rows)

  comparison <- merge(
    data.frame(
      qdate = dates,
      market_value = market_total,
      promised_cash_flows = promised_total
    ),
    official[, c("qdate", "official_record_date", "debt_held_public_mil_amt")],
    by = "qdate"
  )
  comparison <- merge(
    comparison,
    GDP[, c("DATE", "GDP")],
    by.x = "qdate",
    by.y = "DATE"
  )
  comparison$official_marketable <-
    comparison$debt_held_public_mil_amt / 1000 / comparison$GDP
  comparison$market_coverage <-
    comparison$market_value / comparison$official_marketable
  comparison$promised_coverage <-
    comparison$promised_cash_flows / comparison$official_marketable

  official_correlation <- stats::cor(
    comparison$promised_cash_flows,
    comparison$official_marketable,
    use = "complete.obs"
  )
  if (!is.finite(official_correlation) || official_correlation < 0.95) {
    stop("The reconstructed and official marketable-debt series do not track closely.",
         call. = FALSE)
  }

  # The undiscounted nominal ledger must obey the exact quarterly aging
  # identity. TIPS are checked separately because accrued CPI revalues the stock.
  nominal_aging_error <- schedule_env$matrix_Schedule_nominal_promised[-1, ] -
    schedule_env$matrix_Issuances_nominal_promised[-1, ]
  nominal_aged_lag <- cbind(
    schedule_env$matrix_Schedule_nominal_promised[-nrow(
      schedule_env$matrix_Schedule_nominal_promised
    ), -1, drop = FALSE],
    0
  )
  gdp_index <- match(dates, GDP$DATE)
  if (anyNA(gdp_index)) {
    stop("GDP is unavailable for at least one schedule date.", call. = FALSE)
  }
  gdp_scale <- GDP$GDP[gdp_index[-length(gdp_index)]] /
    GDP$GDP[gdp_index[-1L]]
  nominal_aged_lag <- nominal_aged_lag * gdp_scale
  nominal_aging_error <- nominal_aging_error - nominal_aged_lag
  # At the final stored bucket, cash flows can enter from H+1 as they age into
  # the 30-year window. The exact identity therefore applies to buckets 1:H-1.
  max_nominal_boundary_inflow <- max(abs(nominal_aging_error[, expected_H]))
  max_nominal_aging_error <- max(abs(
    nominal_aging_error[, seq_len(expected_H - 1L), drop = FALSE]
  ))
  if (!is.finite(max_nominal_aging_error) || max_nominal_aging_error > 1e-10) {
    stop("Nominal promised cash flows fail the quarterly aging identity; max error = ",
         signif(max_nominal_aging_error, 5), call. = FALSE)
  }

  macro_env <- new.env(parent = emptyenv())
  load(macro_file, envir = macro_env)
  macro_data <- macro_env$DATA
  reference_dates <- zoo::as.Date.yearqtr(zoo::as.yearqtr(dates) - 0.25)
  cpi_reference <- macro_data$CPIAUCSL[match(reference_dates, macro_data$date)]
  if (any(!is.finite(cpi_reference))) {
    stop("CPI reference series is unavailable for the TIPS aging check.",
         call. = FALSE)
  }
  tips_aged_lag <- cbind(
    schedule_env$matrix_Schedule_TIPS_promised[-nrow(
      schedule_env$matrix_Schedule_TIPS_promised
    ), -1, drop = FALSE],
    0
  )
  tips_revaluation_scale <- gdp_scale *
    cpi_reference[-1L] / cpi_reference[-length(cpi_reference)]
  tips_aged_lag <- tips_aged_lag * tips_revaluation_scale
  tips_aging_error <- schedule_env$matrix_Schedule_TIPS_promised[-1, ] -
    schedule_env$matrix_Issuances_TIPS_promised[-1, ] - tips_aged_lag
  max_tips_boundary_inflow <- max(abs(tips_aging_error[, expected_H]))
  max_tips_aging_error <- max(abs(
    tips_aging_error[, seq_len(expected_H - 1L), drop = FALSE]
  ))
  if (!is.finite(max_tips_aging_error) || max_tips_aging_error > 1e-10) {
    stop("TIPS promised cash flows fail the CPI-adjusted aging identity; max error = ",
         signif(max_tips_aging_error, 5), call. = FALSE)
  }

  report <- data.frame(
    statistic = c(
      "horizon_quarters", "horizon_years", "observations",
      "first_date", "last_date", "minimum_market_value_debt_gdp",
      "minimum_pre_2000_market_value_debt_gdp",
      "mean_share_beyond_ten_years", "maximum_share_beyond_ten_years",
      "official_comparison_observations", "official_promised_correlation",
      "mean_market_value_coverage", "mean_promised_coverage",
      "maximum_nominal_aging_identity_error",
      "maximum_nominal_horizon_boundary_inflow",
      "maximum_tips_cpi_adjusted_aging_identity_error",
      "maximum_tips_horizon_boundary_inflow",
      "auction_rows_beyond_horizon", "maximum_original_maturity_quarters"
    ),
    value = c(
      expected_H, expected_H / 4, length(dates),
      as.character(min(dates)), as.character(max(dates)), min(market_total),
      min(market_total[dates < as.Date("2000-01-01")]),
      mean(long_share), max(long_share), nrow(comparison),
      official_correlation, mean(comparison$market_coverage),
      mean(comparison$promised_coverage), max_nominal_aging_error,
      max_nominal_boundary_inflow,
      max_tips_aging_error, max_tips_boundary_inflow,
      sum(original_maturity_quarters > expected_H, na.rm = TRUE),
      max(original_maturity_quarters, na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(report, output_file, row.names = FALSE)

  message("Validated ", length(dates), " quarterly observations at H = ",
          expected_H, "; report saved to ", output_file, ".")
  invisible(list(report = report, official_comparison = comparison))
}

if (sys.nframe() == 0L) {
  validate_issuance_schedule()
}
