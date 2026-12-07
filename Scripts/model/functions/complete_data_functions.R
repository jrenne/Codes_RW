# ==============================================================================
# Empirical data matrix for the complete preferred-habitat model
#
# The Kalman filter receives observations in the same units as the model:
#   - inflation, short rates, yields, and survey expectations: quarterly decimals;
#   - government issuance: shares of GDP, by quarterly maturity bucket.
#   - private-PH holding proxies: shares of GDP, from Z.1/TIC proxy data.
#
# Missing observations are stored as NaN. This lets us keep the same measurement
# equations over the whole sample while using only the series available at each
# date.
# ==============================================================================

make_complete_measurement_config <- function(H = 120L,
                                             dollar_yield_maturities =
                                               c(4L, 8L, 20L, 40L, 80L, 120L),
                                             pi_yield_maturities = c(20L, 40L, 80L),
                                             inflation_survey_horizons =
                                               c(CPI1_quarterly = 4L,
                                                 CPI10_quarterly = 40L),
                                             dollar_yield_survey_horizons =
                                               c(BILL1_quarterly = 4L,
                                                 BILL10_quarterly = 40L),
                                             gdp_growth_survey_horizons =
                                               c(RGDP1_quarterly = 4L,
                                                 RGDP10_quarterly = 40L),
                                             include_surveys = TRUE,
                                             include_issuance = TRUE,
                                             include_private_PH_holdings = TRUE,
                                             include_private_PH_pi_backcast = FALSE,
                                             issuance_dollar_groups = NULL,
                                             issuance_pi_groups = NULL) {
  make_default_issuance_groups <- function(prefix, H) {
    detailed_through <- min(8L, H)
    groups <- stats::setNames(
      as.list(seq_len(detailed_through)),
      paste0(prefix, "_h", seq_len(detailed_through))
    )
    annual_through <- min(40L, H)
    if (detailed_through < annual_through) {
      starts <- seq.int(detailed_through + 1L, annual_through, by = 4L)
      annual_groups <- lapply(starts, function(first_h) {
        first_h:min(first_h + 3L, annual_through)
      })
      names(annual_groups) <- vapply(annual_groups, function(h) {
        paste0(prefix, "_h", min(h), "_", max(h))
      }, character(1))
      groups <- c(groups, annual_groups)
    }
    if (annual_through < H) {
      starts <- seq.int(annual_through + 1L, H, by = 20L)
      long_groups <- lapply(starts, function(first_h) {
        first_h:min(first_h + 19L, H)
      })
      names(long_groups) <- vapply(long_groups, function(h) {
        paste0(prefix, "_h", min(h), "_", max(h))
      }, character(1))
      groups <- c(groups, long_groups)
    }
    groups
  }
  normalize_issuance_groups <- function(groups, prefix, H) {
    if (is.null(groups)) {
      groups <- make_default_issuance_groups(prefix, H)
    } else if (is.atomic(groups)) {
      groups <- as.list(groups)
    }
    groups <- lapply(groups, function(h) {
      h <- sort(unique(as.integer(h)))
      h[h >= 1L & h <= H]
    })
    groups <- groups[lengths(groups) > 0]
    if (is.null(names(groups)) || any(names(groups) == "")) {
      names(groups) <- vapply(groups, function(h) {
        if (length(h) == 1L) {
          paste0(prefix, "_h", h)
        } else {
          paste0(prefix, "_h", min(h), "_", max(h))
        }
      }, character(1))
    }
    groups
  }
  segment_range <- function(first_h, last_h) {
    if (first_h > H) integer(0) else first_h:min(last_h, H)
  }
  private_PH_buckets <- list(
    S = segment_range(1L, 4L),
    L = segment_range(5L, H)
  )
  private_PH_buckets <- private_PH_buckets[
    lengths(private_PH_buckets) > 0 &
      vapply(private_PH_buckets, function(x) min(x) <= H, logical(1))
  ]
  
  config <- list(
    inflation = "inflation",
    short_rate = "r_short",
    gdp_growth = "dy",
    yields_dollar = stats::setNames(
      as.integer(dollar_yield_maturities),
      paste0("y_dollar_h", as.integer(dollar_yield_maturities))
    ),
    yields_pi = stats::setNames(
      as.integer(pi_yield_maturities),
      paste0("y_pi_h", as.integer(pi_yield_maturities))
    ),
    surveys_inflation = NULL,
    surveys_dollar_yields = NULL,
    surveys_gdp_growth = NULL,
    debt_total = "d_total_obs",
    debt_pi = "d_tips_obs",
    issuance_dollar = NULL,
    issuance_pi = NULL,
    private_PH_holdings = NULL,
    private_PH_buckets = private_PH_buckets
  )
  
  if (include_surveys) {
    config$surveys_inflation <- inflation_survey_horizons
    config$surveys_dollar_yields <- dollar_yield_survey_horizons
    config$surveys_gdp_growth <- gdp_growth_survey_horizons
  }
  
  if (include_issuance) {
    config$issuance_dollar <- normalize_issuance_groups(
      issuance_dollar_groups,
      prefix = "iota_dollar",
      H = H
    )
    config$issuance_pi <- normalize_issuance_groups(
      issuance_pi_groups,
      prefix = "iota_pi",
      H = H
    )
  }
  if (include_private_PH_holdings) {
    config$private_PH_holdings <- c(
      Y_PH_S = "S",
      Y_PH_L = "L",
      Y_PH_dollar = "dollar",
      Y_PH_pi = "pi"
    )
    if (isTRUE(include_private_PH_pi_backcast)) {
      config$private_PH_holdings <- c(
        config$private_PH_holdings,
        Y_PH_pi_backcast = "pi"
      )
    }
  }
  
  config
}

complete_measurement_names <- function(measurement_config) {
  c(
    measurement_config$inflation,
    measurement_config$short_rate,
    measurement_config$gdp_growth,
    names(measurement_config$yields_dollar),
    names(measurement_config$yields_pi),
    names(measurement_config$surveys_inflation),
    names(measurement_config$surveys_dollar_yields),
    names(measurement_config$surveys_gdp_growth),
    measurement_config$debt_total,
    measurement_config$debt_pi,
    names(measurement_config$issuance_dollar),
    names(measurement_config$issuance_pi),
    names(measurement_config$private_PH_holdings)
  )
}

make_complete_meas_sd <- function(measurement_config,
                                  obs = NULL,
                                  sd_inflation = 0.001,
                                  sd_short_rate = 0.001,
                                  sd_gdp_growth = 0.002,
                                  sd_yields_dollar = 0.001,
                                  sd_yields_pi = 0.0015,
                                  sd_surveys_inflation = 0.001,
                                  sd_surveys_dollar_yields = 0.001,
                                  sd_surveys_gdp_growth = 0.002,
                                  sd_issuance_dollar = 0.003,
                                  sd_issuance_pi = 0.001,
                                  issuance_relevance_share = 0.025,
                                  issuance_relative_sd = 0.20,
                                  nominal_min_sd = 5e-5,
                                  tips_min_sd = 1e-4,
                                  nominal_zero_sd = 2.5e-4,
                                  tips_zero_sd = 1e-4,
                                  total_debt_sd = 0.005,
                                  tips_debt_sd = 0.002,
                                  private_PH_holdings_relative_sd = 0.30,
                                  private_PH_holdings_min_sd = 0.005,
                                  private_PH_pi_backcast_sd = 0.015) {
  issuance_sd <- make_complete_issuance_meas_sd(
    measurement_config = measurement_config,
    obs = obs,
    sd_issuance_dollar = sd_issuance_dollar,
    sd_issuance_pi = sd_issuance_pi,
    issuance_relevance_share = issuance_relevance_share,
    issuance_relative_sd = issuance_relative_sd,
    nominal_min_sd = nominal_min_sd,
    tips_min_sd = tips_min_sd,
    nominal_zero_sd = nominal_zero_sd,
    tips_zero_sd = tips_zero_sd
  )
  
  out <- c(
    stats::setNames(sd_inflation, measurement_config$inflation),
    stats::setNames(sd_short_rate, measurement_config$short_rate),
    stats::setNames(sd_gdp_growth, measurement_config$gdp_growth),
    stats::setNames(rep(sd_yields_dollar, length(measurement_config$yields_dollar)),
                    names(measurement_config$yields_dollar)),
    stats::setNames(rep(sd_yields_pi, length(measurement_config$yields_pi)),
                    names(measurement_config$yields_pi)),
    stats::setNames(rep(sd_surveys_inflation, length(measurement_config$surveys_inflation)),
                    names(measurement_config$surveys_inflation)),
    stats::setNames(rep(sd_surveys_dollar_yields, length(measurement_config$surveys_dollar_yields)),
                    names(measurement_config$surveys_dollar_yields)),
    stats::setNames(rep(sd_surveys_gdp_growth, length(measurement_config$surveys_gdp_growth)),
                    names(measurement_config$surveys_gdp_growth)),
    stats::setNames(total_debt_sd, measurement_config$debt_total),
    stats::setNames(tips_debt_sd, measurement_config$debt_pi),
    issuance_sd,
    make_complete_private_PH_holdings_meas_sd(
      measurement_config = measurement_config,
      obs = obs,
      private_PH_holdings_relative_sd = private_PH_holdings_relative_sd,
      private_PH_holdings_min_sd = private_PH_holdings_min_sd,
      private_PH_pi_backcast_sd = private_PH_pi_backcast_sd
    )
  )
  attr(out, "issuance_calibration") <- attr(issuance_sd, "calibration")
  out
}

make_complete_private_PH_holdings_meas_sd <- function(measurement_config,
                                                      obs = NULL,
                                                      private_PH_holdings_relative_sd = 0.30,
                                                      private_PH_holdings_min_sd = 0.005,
                                                      private_PH_pi_backcast_sd = 0.015) {
  holdings_names <- names(measurement_config$private_PH_holdings)
  if (length(holdings_names) == 0) {
    return(numeric(0))
  }
  if (is.null(obs)) {
    sd <- stats::setNames(rep(private_PH_holdings_min_sd, length(holdings_names)),
                          holdings_names)
    if ("Y_PH_pi_backcast" %in% names(sd)) {
      sd[["Y_PH_pi_backcast"]] <- private_PH_pi_backcast_sd
    }
    return(sd)
  }
  
  Y <- if (is.list(obs) && !is.null(obs$Y)) obs$Y else obs
  level <- colMeans(abs(Y[, holdings_names, drop = FALSE]), na.rm = TRUE)
  level[!is.finite(level)] <- 0
  sd <- pmax(private_PH_holdings_relative_sd * level, private_PH_holdings_min_sd)
  if ("Y_PH_pi_backcast" %in% names(sd)) {
    sd[["Y_PH_pi_backcast"]] <- private_PH_pi_backcast_sd
  }
  names(sd) <- holdings_names
  sd
}

make_complete_issuance_meas_sd <- function(measurement_config,
                                           obs = NULL,
                                           sd_issuance_dollar = 0.003,
                                           sd_issuance_pi = 0.001,
                                           issuance_relevance_share = 0.025,
                                           issuance_relative_sd = 0.20,
                                           nominal_min_sd = 5e-5,
                                           tips_min_sd = 1e-4,
                                           nominal_zero_sd = 2.5e-4,
                                           tips_zero_sd = 1e-4) {
  dollar_names <- names(measurement_config$issuance_dollar)
  pi_names <- names(measurement_config$issuance_pi)
  
  if (is.null(obs)) {
    out <- c(
      stats::setNames(rep(sd_issuance_dollar, length(dollar_names)), dollar_names),
      stats::setNames(rep(sd_issuance_pi, length(pi_names)), pi_names)
    )
    attr(out, "calibration") <- list(mode = "uniform")
    return(out)
  }
  
  Y <- if (is.list(obs) && !is.null(obs$Y)) obs$Y else obs
  if (length(dollar_names) == 0 && length(pi_names) == 0) {
    out <- numeric(0)
    attr(out, "calibration") <- list(mode = "none")
    return(out)
  }
  missing_names <- setdiff(c(dollar_names, pi_names), colnames(Y))
  if (length(missing_names) > 0) {
    stop("Cannot calibrate issuance measurement errors. Missing Y column(s): ",
         paste(missing_names, collapse = ", "), call. = FALSE)
  }
  
  level_or_empty <- function(names_vec) {
    if (length(names_vec) == 0) {
      return(numeric(0))
    }
    colMeans(abs(Y[, names_vec, drop = FALSE]), na.rm = TRUE)
  }
  dollar_level <- level_or_empty(dollar_names)
  pi_level <- level_or_empty(pi_names)
  
  dollar_cutoff <- if (length(dollar_level) > 0) {
    issuance_relevance_share * max(dollar_level, na.rm = TRUE)
  } else {
    numeric(0)
  }
  pi_cutoff <- if (length(pi_level) > 0) {
    issuance_relevance_share * max(pi_level, na.rm = TRUE)
  } else {
    numeric(0)
  }
  
  dollar_relevant <- dollar_level >= dollar_cutoff
  pi_relevant <- pi_level >= pi_cutoff
  
  dollar_sd <- ifelse(
    dollar_relevant,
    pmax(issuance_relative_sd * dollar_level, nominal_min_sd),
    nominal_zero_sd
  )
  pi_sd <- ifelse(
    pi_relevant,
    pmax(issuance_relative_sd * pi_level, tips_min_sd),
    tips_zero_sd
  )
  
  out <- c(dollar_sd, pi_sd)
  names(out) <- c(dollar_names, pi_names)
  attr(out, "calibration") <- list(
    mode = "relevance_based",
    dollar_relevant = dollar_relevant,
    pi_relevant = pi_relevant,
    dollar_cutoff = dollar_cutoff,
    pi_cutoff = pi_cutoff,
    issuance_relevance_share = issuance_relevance_share,
    issuance_relative_sd = issuance_relative_sd,
    nominal_min_sd = nominal_min_sd,
    tips_min_sd = tips_min_sd,
    nominal_zero_sd = nominal_zero_sd,
    tips_zero_sd = tips_zero_sd
  )
  out
}

load_complete_macro_data <- function(file = "Data/macro_data.Rda") {
  env <- new.env(parent = emptyenv())
  load(file, envir = env)
  if (!exists("DATA", envir = env, inherits = FALSE)) {
    stop("Expected object DATA in ", file, call. = FALSE)
  }
  DATA <- env$DATA
  DATA$date <- as.Date(DATA$date)
  DATA
}

load_complete_issuance_data <- function(file = "Data/Issuances_and_Schedules_with_TIPS.Rda") {
  env <- new.env(parent = emptyenv())
  load(file, envir = env)
  
  required <- c("dates", "matrix_Issuances_nominal", "matrix_Issuances_TIPS",
                "matrix_Schedule_nominal", "matrix_Schedule_TIPS")
  missing <- required[!vapply(required, exists, logical(1), envir = env, inherits = FALSE)]
  if (length(missing) > 0) {
    stop("Missing object(s) in ", file, ": ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  
  list(
    dates = as.Date(env$dates),
    dollar = as.matrix(env$matrix_Issuances_nominal),
    pi = as.matrix(env$matrix_Issuances_TIPS),
    schedule_dollar = as.matrix(env$matrix_Schedule_nominal),
    schedule_pi = as.matrix(env$matrix_Schedule_TIPS),
    construction_metadata = if (exists(
      "construction_metadata", envir = env, inherits = FALSE
    )) env$construction_metadata else NULL
  )
}

# Sum every observed maturity cell while preserving a genuinely all-missing
# row.  In particular, do not add nominal and TIPS matrices element by element:
# an unavailable TIPS valuation must not erase an observed nominal position.
row_sums_available <- function(...) {
  blocks <- lapply(list(...), as.matrix)
  if (length(unique(vapply(blocks, nrow, integer(1)))) != 1L) {
    stop("All blocks must have the same number of rows.", call. = FALSE)
  }
  combined <- do.call(cbind, blocks)
  out <- rowSums(combined, na.rm = TRUE)
  out[rowSums(is.finite(combined)) == 0L] <- NaN
  out
}

load_complete_private_PH_holdings_data <- function(file = "Data/processed/ph_holding_proxies.Rda") {
  env <- new.env(parent = emptyenv())
  load(file, envir = env)
  if (!exists("ph_holding_proxies", envir = env, inherits = FALSE)) {
    stop("Expected object ph_holding_proxies in ", file, call. = FALSE)
  }
  ph <- env$ph_holding_proxies
  required <- c("date", "Y_PH_S", "Y_PH_L", "Y_PH_dollar", "Y_PH_pi")
  missing <- setdiff(required, colnames(ph))
  if (length(missing) > 0) {
    stop("Missing private PH proxy column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  if (inherits(ph$date, "Date")) {
    ph$date <- as.Date(ph$date)
  } else if (is.numeric(ph$date)) {
    year <- floor(ph$date)
    quarter <- round((ph$date - year) * 4) + 1L
    month <- 1L + 3L * pmax(0L, pmin(3L, quarter - 1L))
    ph$date <- as.Date(sprintf("%04d-%02d-01", year, month))
  } else {
    ph$date <- as.Date(zoo::as.yearqtr(ph$date))
  }
  ph[, required, drop = FALSE]
}

smooth_rows_trailing_ma <- function(x, window = 4) {
  if (window <= 1) {
    return(x)
  }
  out <- x
  for (j in seq_len(ncol(x))) {
    out[, j] <- stats::filter(x[, j], rep(1 / window, window), sides = 1)
  }
  out
}

extract_rate_column <- function(DATA, obs_name, data_name, divisor, units) {
  if (data_name %in% colnames(DATA)) {
    values <- DATA[[data_name]] / divisor
  } else {
    message("No data column ", data_name, " for ", obs_name, "; keeping NaN.")
    values <- rep(NaN, nrow(DATA))
  }
  units[obs_name] <- "quarterly_decimal"
  list(values = values, units = units)
}

yield_column_from_quarters <- function(prefix, h, freq = 4) {
  if (h %% freq != 0) {
    stop("Yield data columns are annual maturities; requested h = ", h,
         " quarters is not an integer number of years.", call. = FALSE)
  }
  sprintf("%s%02d", prefix, h / freq)
}

make_complete_observation_matrix <- function(measurement_config,
                                             macro_file = "Data/macro_data.Rda",
                                             issuance_file = "Data/Issuances_and_Schedules_with_TIPS.Rda",
                                             private_PH_holdings_file =
                                               "Data/processed/ph_holding_proxies.Rda",
                                             first_date = NULL,
                                             last_date = NULL,
                                             freq = 4,
                                             issuance_tips_ma_window = 4,
                                             dy_exclude_dates = NULL) {
  DATA <- load_complete_macro_data(macro_file)
  issuance <- load_complete_issuance_data(issuance_file)
  requested_issuance_h <- c(
    unlist(measurement_config$issuance_dollar, use.names = FALSE),
    unlist(measurement_config$issuance_pi, use.names = FALSE)
  )
  required_H <- if (length(requested_issuance_h) > 0L) {
    max(requested_issuance_h)
  } else {
    0L
  }
  issuance_widths <- vapply(
    issuance[c("dollar", "pi", "schedule_dollar", "schedule_pi")],
    ncol,
    integer(1)
  )
  if (any(issuance_widths < required_H)) {
    stop(
      "The cached issuance/debt file has fewer than ", required_H,
      " maturity buckets. Rebuild it at the active model horizon.",
      call. = FALSE
    )
  }
  private_PH_holdings <- load_complete_private_PH_holdings_data(private_PH_holdings_file)
  issuance_pi_smoothed <- smooth_rows_trailing_ma(
    issuance$pi,
    window = issuance_tips_ma_window
  )
  
  dates <- sort(unique(c(DATA$date, issuance$dates, private_PH_holdings$date)))
  if (!is.null(first_date)) {
    dates <- dates[dates >= as.Date(first_date)]
  }
  if (!is.null(last_date)) {
    dates <- dates[dates <= as.Date(last_date)]
  }
  
  measurement_names <- complete_measurement_names(measurement_config)
  Y <- matrix(NaN, nrow = length(dates), ncol = length(measurement_names))
  colnames(Y) <- measurement_names
  rownames(Y) <- as.character(dates)
  
  units <- stats::setNames(rep(NA_character_, length(measurement_names)),
                           measurement_names)
  
  macro_idx <- match(dates, DATA$date)
  has_macro <- !is.na(macro_idx)
  
  Y[has_macro, measurement_config$inflation] <- DATA$pi[macro_idx[has_macro]]
  units[measurement_config$inflation] <- "quarterly_decimal"
  
  Y[has_macro, measurement_config$short_rate] <- DATA$DTB3[macro_idx[has_macro]] / freq / 100
  units[measurement_config$short_rate] <- "quarterly_decimal"
  if ("dy" %in% colnames(DATA)) {
    Y[has_macro, measurement_config$gdp_growth] <- DATA$dy[macro_idx[has_macro]]
  } else {
    message("No data column dy; keeping realized GDP growth as NaN.")
  }
  if (!is.null(dy_exclude_dates)) {
    dy_exclude_dates <- as.Date(dy_exclude_dates)
    Y[dates %in% dy_exclude_dates, measurement_config$gdp_growth] <- NaN
  }
  units[measurement_config$gdp_growth] <- "quarterly_decimal"
  
  for (obs_name in names(measurement_config$yields_dollar)) {
    h <- measurement_config$yields_dollar[[obs_name]]
    data_name <- yield_column_from_quarters("SVENY", h, freq)
    out <- extract_rate_column(DATA[macro_idx[has_macro], , drop = FALSE],
                               obs_name, data_name, freq * 100, units)
    Y[has_macro, obs_name] <- out$values
    units <- out$units
  }
  
  for (obs_name in names(measurement_config$yields_pi)) {
    h <- measurement_config$yields_pi[[obs_name]]
    data_name <- yield_column_from_quarters("TIPSY", h, freq)
    out <- extract_rate_column(DATA[macro_idx[has_macro], , drop = FALSE],
                               obs_name, data_name, freq * 100, units)
    Y[has_macro, obs_name] <- out$values
    units <- out$units
  }
  
  survey_map <- c(
    CPI1_quarterly = "CPI1",
    CPI10_quarterly = "CPI10",
    BILL1_quarterly = "BILL1",
    BILL10_quarterly = "BILL10",
    RGDP1_quarterly = "RGDP1",
    RGDP10_quarterly = "RGDP10"
  )
  survey_names <- c(names(measurement_config$surveys_inflation),
                    names(measurement_config$surveys_dollar_yields),
                    names(measurement_config$surveys_gdp_growth))
  for (obs_name in survey_names) {
    data_name <- if (obs_name %in% names(survey_map)) survey_map[[obs_name]] else NULL
    if (!is.null(data_name) && data_name %in% colnames(DATA)) {
      Y[has_macro, obs_name] <- DATA[[data_name]][macro_idx[has_macro]] / freq / 100
    } else {
      message("No data column for survey ", obs_name, "; keeping NaN.")
    }
    units[obs_name] <- "quarterly_decimal"
  }
  
  issuance_idx <- match(dates, issuance$dates)
  has_issuance <- !is.na(issuance_idx)
  schedule_dollar <- issuance$schedule_dollar[
    issuance_idx[has_issuance], , drop = FALSE
  ]
  schedule_pi <- issuance$schedule_pi[
    issuance_idx[has_issuance], , drop = FALSE
  ]
  Y[has_issuance, measurement_config$debt_total] <-
    row_sums_available(schedule_dollar, schedule_pi)
  Y[has_issuance, measurement_config$debt_pi] <-
    row_sums_available(schedule_pi)
  units[measurement_config$debt_total] <- "gdp_share"
  units[measurement_config$debt_pi] <- "gdp_share"
  
  for (obs_name in names(measurement_config$issuance_dollar)) {
    h <- as.integer(measurement_config$issuance_dollar[[obs_name]])
    h <- h[h <= ncol(issuance$dollar)]
    if (length(h) > 0) {
      Y[has_issuance, obs_name] <- row_sums_available(
        issuance$dollar[issuance_idx[has_issuance], h, drop = FALSE]
      )
    }
    units[obs_name] <- "gdp_share"
  }
  
  for (obs_name in names(measurement_config$issuance_pi)) {
    h <- as.integer(measurement_config$issuance_pi[[obs_name]])
    h <- h[h <= ncol(issuance_pi_smoothed)]
    if (length(h) > 0) {
      Y[has_issuance, obs_name] <- row_sums_available(
        issuance_pi_smoothed[issuance_idx[has_issuance], h, drop = FALSE]
      )
    }
    units[obs_name] <- "gdp_share"
  }
  
  private_PH_idx <- match(dates, private_PH_holdings$date)
  has_private_PH <- !is.na(private_PH_idx)
  for (obs_name in names(measurement_config$private_PH_holdings)) {
    if (obs_name %in% colnames(private_PH_holdings)) {
      Y[has_private_PH, obs_name] <-
        private_PH_holdings[[obs_name]][private_PH_idx[has_private_PH]]
    }
    units[obs_name] <- "gdp_share_proxy"
  }
  if ("Y_PH_pi_backcast" %in% colnames(Y)) {
    observed_pi <- which(is.finite(private_PH_holdings$Y_PH_pi))
    if (length(observed_pi) > 0L) {
      first_pi_date <- private_PH_holdings$date[min(observed_pi)]
      first_pi_value <- private_PH_holdings$Y_PH_pi[min(observed_pi)]
      Y[dates < first_pi_date, "Y_PH_pi_backcast"] <- first_pi_value
      # The backcast is a deliberately weak pseudo-observation only before the
      # first genuine TIC-based TIPS share; never duplicate actual observations.
      Y[dates >= first_pi_date, "Y_PH_pi_backcast"] <- NaN
    }
  }
  
  Y[is.na(Y)] <- NaN
  
  list(
    Y = Y,
    dates = dates,
    measurement_config = measurement_config,
    units = units,
    source_files = c(macro = macro_file,
                     issuance = issuance_file,
                     private_PH_holdings = private_PH_holdings_file),
    issuance_tips_ma_window = issuance_tips_ma_window
  )
}

summarize_complete_observations <- function(obs) {
  Y <- obs$Y
  data.frame(
    variable = colnames(Y),
    unit = unname(obs$units[colnames(Y)]),
    first_date = vapply(seq_len(ncol(Y)), function(j) {
      ii <- which(!is.nan(Y[, j]))
      if (length(ii) == 0) NA_character_ else as.character(obs$dates[min(ii)])
    }, character(1)),
    last_date = vapply(seq_len(ncol(Y)), function(j) {
      ii <- which(!is.nan(Y[, j]))
      if (length(ii) == 0) NA_character_ else as.character(obs$dates[max(ii)])
    }, character(1)),
    n_obs = colSums(!is.nan(Y)),
    row.names = NULL
  )
}
