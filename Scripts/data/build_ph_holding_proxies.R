# Build preferred-habitat holdings proxy series --------------------------------
#
# Outputs:
#   Data/processed/ph_holding_proxies.Rda
#   Data/processed/ph_holding_proxies.csv
#
# The script constructs the four data proxies described in the appendix:
#   Y_PH_S      short-maturity PH holdings / GDP
#   Y_PH_L      long-maturity PH holdings / GDP
#   Y_PH_dollar nominal, broadly non-TIPS, PH holdings / GDP
#   Y_PH_pi     TIPS PH holdings / GDP
#
# Z.1 source:
#   Data/l210_fred.Rda
# This uses the FRED-built L.210 object already used in the project. Z.1 gives
# the PH share of total Treasury holdings.
#
# Treasury debt source:
#   Data/Issuances_and_Schedules_with_TIPS.Rda
# The PH share from Z.1 is applied to the same observed government debt stock
# used in the model's government measurement equations.
#
# We do not introduce an alpha_ROW parameter here; the PH sector definition is
# implemented directly through the columns listed below.
#
# TIC source:
#   Data/foreign_holdings.Rda
# TIC annual foreign TIPS shares are applied to the total PH level proxy.

source("Scripts/config.R")

library(dplyr)
library(readr)
library(tidyr)
library(zoo)

build_ph_holding_proxies <- function(
    z1_file = file.path(DATA_DIR, "l210_fred.Rda"),
    tic_file = file.path(DATA_DIR, "foreign_holdings.Rda"),
    issuance_schedule_file = file.path(DATA_DIR, "Issuances_and_Schedules_with_TIPS.Rda"),
    output_file = file.path(PROCESSED_DIR, "ph_holding_proxies.Rda"),
    output_csv = file.path(PROCESSED_DIR, "ph_holding_proxies.csv")) {

  if (!file.exists(z1_file)) {
    stop("Missing Z.1 FRED file: ", z1_file, call. = FALSE)
  }
  if (!file.exists(tic_file)) {
    stop("Missing TIC file: ", tic_file, call. = FALSE)
  }
  if (!file.exists(issuance_schedule_file)) {
    stop("Missing issuance schedule file: ", issuance_schedule_file, call. = FALSE)
  }

  z1_env <- new.env(parent = emptyenv())
  load(z1_file, envir = z1_env)
  if (!exists("l210_gdp", envir = z1_env, inherits = FALSE)) {
    stop("Expected object l210_gdp in ", z1_file, call. = FALSE)
  }
  l210_gdp <- z1_env$l210_gdp

  tic_env <- new.env(parent = emptyenv())
  load(tic_file, envir = tic_env)
  if (!exists("foreign_holdings_security", envir = tic_env, inherits = FALSE)) {
    stop("Expected object foreign_holdings_security in ", tic_file, call. = FALSE)
  }
  foreign_holdings_security <- tic_env$foreign_holdings_security
  
  issuance_env <- new.env(parent = emptyenv())
  load(issuance_schedule_file, envir = issuance_env)
  required_issuance <- c("dates", "matrix_Schedule_nominal", "matrix_Schedule_TIPS")
  missing_issuance <- setdiff(required_issuance, ls(issuance_env))
  if (length(missing_issuance) > 0) {
    stop("Missing object(s) in ", issuance_schedule_file, ": ",
         paste(missing_issuance, collapse = ", "), call. = FALSE)
  }
  gov_debt_obs <- tibble(
    date = as.yearqtr(issuance_env$dates),
    # Bind the two blocks before summing: an unavailable TIPS valuation must
    # not erase the observed nominal amount at the same maturity.
    d_G_obs = rowSums(
      cbind(
        issuance_env$matrix_Schedule_nominal,
        issuance_env$matrix_Schedule_TIPS
      ),
      na.rm = TRUE
    )
  )

  ph_level_cols <- c(
    # Real-sector holders
    "households_and_nonprofit_organizations_treasury_se",
    "nonfinancial_corporate_business_treasury_securitie",
    "nonfinancial_noncorporate_business_total_u_s_gover",
    "state_and_local_governments_treasury_securities_ex",
    # Covered PH sectors with short/long split
    "monetary_authority_treasury_st",
    "monetary_authority_treasury_lt",
    "insurance_companies_treasury_securities_st",
    "insurance_companies_treasury_securities_lt",
    "money_market_funds_treasury_st",
    "money_market_funds_treasury_lt",
    "mutual_funds_treasury_st",
    "mutual_funds_treasury_lt",
    "rest_of_the_world_treasury_st",
    "rest_of_the_world_treasury_lt",
    # PH sectors observed only in total
    "pension_funds"
  )

  covered_st_cols <- c(
    "monetary_authority_treasury_st",
    "insurance_companies_treasury_securities_st",
    "money_market_funds_treasury_st",
    "mutual_funds_treasury_st",
    "rest_of_the_world_treasury_st"
  )

  covered_lt_cols <- c(
    "monetary_authority_treasury_lt",
    "insurance_companies_treasury_securities_lt",
    "money_market_funds_treasury_lt",
    "mutual_funds_treasury_lt",
    "rest_of_the_world_treasury_lt"
  )

  required_z1 <- unique(c("date", ph_level_cols, covered_st_cols, covered_lt_cols))
  missing_z1 <- setdiff(required_z1, names(l210_gdp))
  if (length(missing_z1) > 0) {
    stop("Missing Z.1 columns: ", paste(missing_z1, collapse = ", "), call. = FALSE)
  }

  z1_proxy <- l210_gdp %>%
    mutate(
      date = as.yearqtr(date),
      year = as.integer(format(date, "%Y")),
      Z1_total = all_sectors_treasury_securities_asset,
      Z1PH_level = rowSums(across(all_of(ph_level_cols)), na.rm = TRUE),
      Z1PH_S_cov = rowSums(across(all_of(covered_st_cols)), na.rm = TRUE),
      Z1PH_L_cov = rowSums(across(all_of(covered_lt_cols)), na.rm = TRUE),
      Z1PH_cov = Z1PH_S_cov + Z1PH_L_cov,
      q_PH = if_else(Z1_total > 0, Z1PH_level / Z1_total, NA_real_),
      chi_S_cov = if_else(Z1PH_cov > 0, Z1PH_S_cov / Z1PH_cov, NA_real_),
      chi_L_cov = if_else(Z1PH_cov > 0, Z1PH_L_cov / Z1PH_cov, NA_real_)
    ) %>%
    left_join(gov_debt_obs, by = "date") %>%
    mutate(
      Y_PH_level = q_PH * d_G_obs,
      Y_PH_S = chi_S_cov * Y_PH_level,
      Y_PH_L = chi_L_cov * Y_PH_level
    ) %>%
    select(
      date, year,
      Y_PH_level, Y_PH_S, Y_PH_L,
      q_PH, d_G_obs, Z1_total, Z1PH_level,
      chi_S_cov, chi_L_cov,
      Z1PH_cov, Z1PH_S_cov, Z1PH_L_cov
    )

  tic_shares <- foreign_holdings_security %>%
    filter(Countries.and.Regions == "Total") %>%
    mutate(
      across(c(Total, `Total LT`, Nominal, TIPS, ST.debt.., FRN), ~ replace_na(.x, 0)),
      TIC_treasury_total = Nominal + TIPS + ST.debt.. + FRN,
      TIC_tips_share = if_else(TIC_treasury_total > 0, TIPS / TIC_treasury_total, NA_real_),
      TIC_non_tips_share = 1 - TIC_tips_share,
      # SHL/SHLA positions are measured as of June 30. Date each annual
      # observation at Q2 rather than assigning it to all four quarters.
      date = zoo::as.yearqtr(paste0(year, " Q2"), format = "%Y Q%q")
    ) %>%
    select(date, TIC_treasury_total, TIC_tips_share, TIC_non_tips_share)

  ph_holding_proxies <- z1_proxy %>%
    left_join(tic_shares, by = "date") %>%
    mutate(
      Y_PH_pi = TIC_tips_share * Y_PH_level,
      Y_PH_dollar = TIC_non_tips_share * Y_PH_level,
      date_label = format(date, "%Y:Q%q")
    ) %>%
    select(
      date, date_label, year,
      Y_PH_S, Y_PH_L, Y_PH_dollar, Y_PH_pi,
      Y_PH_level,
      chi_S_cov, chi_L_cov,
      TIC_tips_share, TIC_non_tips_share,
      q_PH, d_G_obs, Z1_total, Z1PH_level,
      Z1PH_cov, Z1PH_S_cov, Z1PH_L_cov,
      TIC_treasury_total
    )

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  save(ph_holding_proxies, ph_level_cols, covered_st_cols, covered_lt_cols,
       file = output_file)
  readr::write_csv(ph_holding_proxies, output_csv)

  invisible(ph_holding_proxies)
}

if (sys.nframe() == 0) {
  out <- build_ph_holding_proxies()
  message("Saved preferred-habitat proxy series with ", nrow(out), " rows.")
}
