# Build L.210 Treasury holder data from FRED -----------------------------------
#
# FRED mirrors the Board of Governors Z.1 Financial Accounts series. For most
# L.210 variables, the FRED id is "BOGZ1" + the Z.1 code with "." removed:
#   FL313161105.Q -> BOGZ1FL313161105Q
#
# This script reconstructs the same objects as Data/load_financial_accounts_row_handeled.R:
#   - l210
#   - l210_gdp
#
# By default it writes Data/l210_fred.Rda so the FRED version can be compared
# with the current CSV-based Data/l210.Rda before replacing it.

if (!exists("PROJECT_DIR", inherits = TRUE)) {
  if (file.exists("Scripts/config.R")) {
    source("Scripts/config.R")
  } else if (file.exists("Codes_RW/Scripts/config.R")) {
    source("Codes_RW/Scripts/config.R")
  }
}

if (!exists("attach_packages", inherits = TRUE)) {
  if (file.exists(file.path(PROJECT_DIR, "Scripts/utils/data_cache.R"))) {
    source(file.path(PROJECT_DIR, "Scripts/utils/data_cache.R"))
  } else {
    stop("Could not find Scripts/utils/data_cache.R. Run this from RW/ or Codes_RW/.", call. = FALSE)
  }
}

build_z1_holdings_fred <- function(output_file = file.path(DATA_DIR, "l210_fred.Rda"),
                                   dictionary_file = file.path(
                                     RW_DIR,
                                     "Data/US/Financial Accounts/z1_csv_files/data_dictionary/l210.txt"
                                   ),
                                   compare_to_csv = TRUE,
                                   request_pause = 0.6) {
  attach_packages(c("fredr", "dplyr", "tidyr", "tibble", "stringr", "zoo", "purrr"))
  set_fred_key_if_available()

  name_l210 <- read.delim(dictionary_file, header = FALSE)

  raw_codes_to_drop <- c(
    "LM713061103.Q", # monetary autho total
    "LM513061105.Q", # Property-casualty insurance companies total
    "LM543061105.Q", # Life insurance companies total
    "LM573061143.Q", # Private defined benefit pension funds (included  in Private pension funds)
    "LM573061133.Q", # Private defined contribution pension funds; (included  in Private pension funds)
    "LM343061165.Q", # Federal government defined benefit pension (included in Federal government pension funds)
    "LM343061113.Q", # Federal government defined contributio (included in Federal government pension funds)
    "FL633061105.Q", #Money market funds total
    "LM653061105.Q", #Mutual funds;
    "LM263061105.Q", # ROW total
    "FL313169205.Q" # Federal government; total nonmarketable 
  )

  add_labels <- function(df, dict) {
    label_vec <- dict %>% dplyr::select(V1, V2) %>% tibble::deframe()
    for (v in intersect(names(df), names(label_vec))) {
      attr(df[[v]], "label") <- label_vec[[v]]
    }
    df
  }

  rename_from_dict <- function(df, dict, max_len = 50) {
    rename_map <- dict %>%
      mutate(
        short = V2 %>%
          stringr::str_to_lower() %>%
          stringr::str_replace_all("[^a-z0-9]+", "_") %>%
          stringr::str_replace_all("_+", "_") %>%
          stringr::str_replace_all("^_|_$", "") %>%
          stringr::str_sub(1, max_len)
      ) %>%
      dplyr::select(V1, short)

    rename_vec <- rename_map$short
    names(rename_vec) <- rename_map$V1

    df %>%
      rename_with(~ rename_vec[.x], .cols = intersect(names(df), names(rename_vec)))
  }

  collapse_insurance <- function(df) {
    df %>%
      mutate(
        insurance_companies_treasury_securities_st =
          property_casualty_insurance_companies_treasury_st +
          life_insurance_treasury_st,
        insurance_companies_treasury_securities_lt =
          property_casualty_insurance_companies_treasury_lt +
          life_insurance_treasury_lt
      ) %>%
      dplyr::select(-c(
        property_casualty_insurance_companies_treasury_st,
        life_insurance_treasury_st,
        property_casualty_insurance_companies_treasury_lt,
        life_insurance_treasury_lt
      ))
  }

  collapse_pensions <- function(df) {
    df %>%
      mutate(
        pension_funds =
          state_and_local_government_employee_defined_benefi +
          private_pension_funds_treasury_securities_asset +
          federal_government_retirement_funds_treasury_secur
      ) %>%
      dplyr::select(-c(
        state_and_local_government_employee_defined_benefi,
        private_pension_funds_treasury_securities_asset,
        federal_government_retirement_funds_treasury_secur
      ))
  }

  fred_id_for_z1_code <- function(z1_code) {
    aliases <- c(
      "FL313161105.Q" = "FGTSL"
    )
    if (z1_code %in% names(aliases)) {
      return(unname(aliases[[z1_code]]))
    }
    paste0("BOGZ1", gsub("\\.", "", z1_code))
  }

# get data via FRED API
  fetch_fred_series <- function(z1_code) {
    fred_id <- fred_id_for_z1_code(z1_code)
    out <- fredr::fredr(series_id = fred_id) %>%
      transmute(
        date = zoo::as.yearqtr(as.Date(date)),
        series = z1_code,
        value = value
      )
    if (request_pause > 0) {
      Sys.sleep(request_pause)
    }
    out
  }

  l210_raw <- setdiff(name_l210$V1, raw_codes_to_drop) %>%
    purrr::map_dfr(fetch_fred_series) %>%
    tidyr::pivot_wider(names_from = series, values_from = value) %>%
    filter(if_any(-date, ~ !is.na(.x))) %>%
    arrange(date)

  gdp_q_level <- fredr::fredr(series_id = "GDP") %>%
    transmute(
      date = zoo::as.yearqtr(as.Date(date)),
      `GDP (billions)` = value
    )

  l210 <- l210_raw %>%
    add_labels(name_l210) %>%
    rename_from_dict(name_l210) %>%
    dplyr::select(-any_of(c(
      "monetary_authority_total_treasury_securities_asset",
      "property_casualty_insurance_companies_treasury_sec",
      "life_insurance_companies_treasury_securities_asset",
      "private_defined_benefit_pension_funds_treasury_sec",
      "private_defined_contribution_pension_funds_treasur",
      "federal_government_defined_benefit_retirement_fund",
      "federal_government_defined_contribution_retirement",
      "money_market_funds_treasury_securities_asset",
      "mutual_funds_treasury_securities_asset_market_valu",
      "rest_of_the_world_treasury_securities_asset",
      "federal_government_total_nonmarketable_treasury_se"
    ))) %>%
    rename(
      monetary_authority_treasury_st = monetary_authority_treasury_bills_asset,
      monetary_authority_treasury_lt = monetary_authority_other_treasury_securities_exclu,
      property_casualty_insurance_companies_treasury_st =
        property_casualty_insurance_companies_treasury_bil,
      property_casualty_insurance_companies_treasury_lt =
        property_casualty_insurance_companies_other_treasu,
      life_insurance_treasury_st =
        life_insurance_companies_treasury_bills_including_,
      life_insurance_treasury_lt =
        life_insurance_companies_other_treasury_securities,
      money_market_funds_treasury_st = money_market_funds_treasury_bills_asset,
      money_market_funds_treasury_lt =
        money_market_funds_other_treasury_securities_exclu,
      mutual_funds_treasury_st = mutual_funds_treasury_bills_asset,
      mutual_funds_treasury_lt =
        mutual_funds_other_treasury_securities_excluding_t,
      rest_of_the_world_treasury_st =
        rest_of_the_world_treasury_bills_and_certificates_,
      rest_of_the_world_treasury_lt =
        rest_of_the_world_other_treasury_securities_exclud
    ) %>%
    collapse_insurance() %>%
    collapse_pensions()

  pre_allocation_identity <- abs(
    rowSums(l210[, -c(1:5, 29)], na.rm = TRUE) - l210[, 5]
  ) < 1e-6

  l210$total_ROW <- l210$rest_of_the_world_treasury_lt + l210$rest_of_the_world_treasury_st
  l210$domestic_total <- l210$all_sectors_treasury_securities_asset - l210$total_ROW

  non_sector_cols <- c(
    "date",
    "federal_government_total_marketable_treasury_secur",
    "federal_government_total_marketable_treasury_bills",
    "federal_government_other_marketable_treasury_secur",
    "all_sectors_treasury_securities_asset",
    "instrument_discrepancies_treasury_securities_level",
    "rest_of_the_world_treasury_st",
    "rest_of_the_world_treasury_lt",
    "total_ROW",
    "domestic_total"
  )

  sector_cols <- l210 %>%
    dplyr::select(-all_of(non_sector_cols)) %>%
    names()

  domestic_identity <- abs(
    rowSums(l210[, sector_cols], na.rm = TRUE) - l210[, "domestic_total"]
  ) < 1e-6

  l210_gdp <- l210 %>%
    left_join(gdp_q_level, by = "date") %>%
    mutate(
      gdp_million = `GDP (billions)` * 1000,
      across(-c(date, `GDP (billions)`, gdp_million), ~ .x / gdp_million)
    )

  diagnostics <- list(
    source = "FRED",
    l210_series = name_l210$V1,
    fred_series = vapply(name_l210$V1, fred_id_for_z1_code, character(1)),
    pre_allocation_identity = pre_allocation_identity,
    domestic_identity = domestic_identity
  )

  if (isTRUE(compare_to_csv)) {
    csv_file <- file.path(DATA_DIR, "l210.Rda")
    if (file.exists(csv_file)) {
      env <- new.env(parent = emptyenv())
      load(csv_file, envir = env)
      common_dates <- intersect(as.character(l210$date), as.character(env$l210$date))
      common_cols <- intersect(names(l210), names(env$l210))
      diagnostics$csv_comparison <- list(
        n_common_dates = length(common_dates),
        n_common_cols = length(common_cols),
        max_abs_diff = suppressWarnings(max(abs(
          as.matrix(l210[as.character(l210$date) %in% common_dates, common_cols[-1]]) -
            as.matrix(env$l210[as.character(env$l210$date) %in% common_dates, common_cols[-1]])
        ), na.rm = TRUE))
      )
    }
  }

  save(l210, l210_gdp, diagnostics, file = output_file)
  invisible(list(l210 = l210, l210_gdp = l210_gdp, diagnostics = diagnostics))
}
