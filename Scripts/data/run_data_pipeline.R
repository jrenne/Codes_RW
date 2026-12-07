# Data pipeline ----------------------------------------------------------------
#
# Default behavior is conservative: use cached processed files when they exist,
# and rebuild only missing outputs. Pass force_build = TRUE to rebuild processed
# files. Pass force_download = TRUE to refresh downloaded raw inputs where the
# underlying legacy script supports that option.
#
# The steps below are deliberately indexed by role. Some datasets are likely
# model inputs; others are retained for charts, diagnostics, and future model
# extensions. The role tags keep those objects visible without forcing every
# routine run to redownload or rebuild everything.

source("Scripts/config.R")
source("Scripts/utils/data_cache.R")

default_first_date <- as.Date("1960-01-01")
default_last_date  <- as.Date("2026-03-31")
default_issuance_tips_first_date <- as.Date("1997-01-01")

make_quarter_bounds <- function(first_date, last_date) {
  list(
    first_year    = as.integer(format(first_date, "%Y")),
    first_quarter = trunc((as.integer(format(first_date, "%m")) - 1) / 3) + 1,
    last_year     = as.integer(format(last_date, "%Y")),
    last_quarter  = trunc((as.integer(format(last_date, "%m")) - 1) / 3) + 1
  )
}

build_macro_data <- function(first_date = default_first_date,
                             last_date = default_last_date,
                             force_download = FALSE) {
  attach_packages(c("fredr", "dplyr", "readxl", "zoo", "readr"))
  set_fred_key_if_available()
  with_project_dir({
    sys.source("Data/load_macro_data.R", envir = environment())
  })
}

build_auction_data <- function(first_date = default_first_date,
                               last_date = default_last_date,
                               force_download = FALSE) {
  cached_file <- file.path(DATA_DIR, "auctions.Rda")
  if (file.exists(cached_file) && !force_download) {
    message("Using cached Data/auctions.Rda. Set force_download = TRUE to refresh from Treasury.")
    return(invisible(FALSE))
  }
  
  api_ok <- treasury_auction_api_available()
  if (!api_ok && file.exists(cached_file) && !force_download) {
    warning(
      "Treasury FiscalData API is not reachable. Keeping cached Data/auctions.Rda.",
      call. = FALSE
    )
    return(invisible(FALSE))
  }
  if (!api_ok) {
    if (force_download) {
      stop("Treasury FiscalData API is not reachable; forced auction refresh failed.", call. = FALSE)
    }
    stop("Treasury FiscalData API is not reachable and no cached Data/auctions.Rda exists.", call. = FALSE)
  }
  
  with_project_dir({
    source("Scripts/data/build_auctions.R")
    build_auctions(first_date = first_date, last_date = last_date, output_file = cached_file)
  })
}

treasury_auction_api_available <- function() {
  ensure_packages("httr2")
  test_url <- "https://api.fiscaldata.treasury.gov/services/api/fiscal_service/v1/accounting/od/auctions_query"
  out <- tryCatch(
    {
      httr2::request(test_url) |>
        httr2::req_user_agent("RW preferred-habitat research") |>
        httr2::req_timeout(8) |>
        httr2::req_url_query(`page[size]` = 1, format = "json") |>
        httr2::req_perform()
      TRUE
    },
    error = function(e) {
      message("Treasury FiscalData API preflight failed: ", conditionMessage(e))
      FALSE
    }
  )
  isTRUE(out)
}

build_issuance_schedule_data <- function(first_date = default_first_date,
                                         last_date = default_last_date) {
  attach_packages(c("dplyr", "zoo", "Hmisc"))
  bounds <- make_quarter_bounds(first_date, last_date)
  with_project_dir({
    source("Scripts/data/build_issuance_schedule.R")
    build_issuance_schedule(
      first_year = bounds$first_year,
      first_quarter = bounds$first_quarter,
      last_year = bounds$last_year,
      last_quarter = bounds$last_quarter
    )
  })
}

build_issuance_schedule_with_TIPS_data <- function(first_date = default_issuance_tips_first_date,
                                                   last_date = default_last_date,
                                                   H = MODEL_H_QUARTERS) {
  attach_packages(c("dplyr", "zoo", "Hmisc"))
  first_date <- max(as.Date(first_date), default_issuance_tips_first_date)
  bounds <- make_quarter_bounds(first_date, last_date)
  with_project_dir({
    source("Scripts/data/build_issuance_schedule.R")
    build_issuance_schedule_with_TIPS(
      first_year = bounds$first_year,
      first_quarter = bounds$first_quarter,
      last_year = bounds$last_year,
      last_quarter = bounds$last_quarter,
      H = H
    )
  })
}

build_z1_holdings_data <- function() {
  attach_packages(c(
    "fredr", "readr", "dplyr", "tibble", "stringr", "tidyr", "zoo"
  ))
  set_fred_key_if_available()
  with_project_dir({
    sys.source("Data/load_financial_accounts_row_handeled.R", envir = environment())
  })
}

build_soma_holdings_data <- function(force_download = FALSE) {
  cached_file <- file.path(DATA_DIR, "fed_holdings.Rda")
  if (file.exists(cached_file) && !force_download) {
    message("Using cached Data/fed_holdings.Rda. Set force_download = TRUE to refresh from NY Fed SOMA.")
    return(invisible(FALSE))
  }
  
  attach_packages(c("httr", "jsonlite", "dplyr", "purrr"))
  with_project_dir({
    sys.source("Data/load_fed_holdings.R", envir = environment())
  })
}

build_tic_foreign_holdings_data <- function() {
  attach_packages(c("dplyr", "stringr", "data.table", "readr", "tidyr", "purrr", "rvest"))
  with_project_dir({
    sys.source("Data/load_foreign_holdings.R", envir = environment())
  })
}

build_debt_mspd_data <- function() {
  attach_packages(c("httr", "jsonlite", "dplyr"))
  with_project_dir({
    sys.source("Data/load_debt_API.R", envir = environment())
  })
}

build_form13f_data <- function() {
  with_project_dir({
    source("Scripts/data/build_form13f_treasury.R")
    build_form13f_treasury()
  })
}

data_pipeline_steps <- function(include_heavy = FALSE,
                                profile = c("default", "model", "charts", "all")) {
  profile <- match.arg(profile)
  
  steps <- list(
    macro = list(
      outputs = file.path(DATA_DIR, "macro_data.Rda"),
      build = function(first_date, last_date, force_download) {
        build_macro_data(first_date, last_date, force_download)
      },
      role = c("model", "charts"),
      note = "Macro variables and yield-curve factors used by model and figures.",
      heavy = FALSE
    ),
    auctions = list(
      outputs = file.path(DATA_DIR, "auctions.Rda"),
      build = function(first_date, last_date, force_download) {
        build_auction_data(first_date, last_date, force_download)
      },
      role = c("model", "charts"),
      note = "Treasury auction-level data; also source for issuance and schedule profiles.",
      remote = TRUE,
      heavy = FALSE
    ),
    issuance_schedule = list(
      outputs = file.path(DATA_DIR, "Issuances_and_Schedules.Rda"),
      build = function(first_date, last_date, force_download) {
        build_issuance_schedule_data(first_date, last_date)
      },
      role = c("model", "charts"),
      note = "Quarterly issuance-flow and redemption-schedule matrices built from auctions.",
      heavy = FALSE
    ),
    issuance_schedule_tips = list(
      outputs = file.path(DATA_DIR, "Issuances_and_Schedules_with_TIPS.Rda"),
      build = function(first_date, last_date, force_download) {
        build_issuance_schedule_with_TIPS_data(first_date, last_date)
      },
      role = c("model", "charts"),
      note = "Quarterly nominal and TIPS issuance-flow and redemption-schedule matrices.",
      heavy = FALSE
    ),
    z1_holdings = list(
      outputs = file.path(DATA_DIR, "l210.Rda"),
      build = function(first_date, last_date, force_download) {
        build_z1_holdings_data()
      },
      role = "charts",
      note = "Z.1 sectoral Treasury holdings; mostly chart/diagnostic material for now.",
      heavy = FALSE
    ),
    soma_holdings = list(
      outputs = file.path(DATA_DIR, "fed_holdings.Rda"),
      build = function(first_date, last_date, force_download) {
        build_soma_holdings_data(force_download)
      },
      role = "charts",
      note = "NY Fed SOMA holdings; remote and slower, retained for charts/diagnostics.",
      remote = TRUE,
      heavy = FALSE
    ),
    tic_foreign = list(
      outputs = file.path(DATA_DIR, "foreign_holdings.Rda"),
      build = function(first_date, last_date, force_download) {
        build_tic_foreign_holdings_data()
      },
      role = c("model", "charts"),
      note = "TIC foreign holdings by security type and maturity bucket.",
      heavy = FALSE
    ),
    z1_holdings_fred = list(
      outputs = file.path(DATA_DIR, "l210_fred.Rda"),
      build = function(first_date, last_date, force_download) {
        with_project_dir({
          source("Scripts/data/build_z1_holdings_fred.R", local = TRUE)
          build_z1_holdings_fred()
        })
      },
      role = "model",
      note = "FRED Financial Accounts inputs for preferred-habitat holdings.",
      remote = TRUE,
      heavy = FALSE
    ),
    ph_holding_proxies = list(
      outputs = file.path(PROCESSED_DIR, c("ph_holding_proxies.Rda", "ph_holding_proxies.csv")),
      build = function(first_date, last_date, force_download) {
        with_project_dir({
          source("Scripts/data/build_ph_holding_proxies.R", local = TRUE)
          build_ph_holding_proxies()
        })
      },
      role = "model",
      note = "Preferred-habitat measurements from Z.1, TIC, and Treasury schedules.",
      heavy = FALSE
    ),
    debt_mspd = list(
      outputs = file.path(DATA_DIR, "debt_mspd.Rda"),
      build = function(first_date, last_date, force_download) {
        build_debt_mspd_data()
      },
      role = c("model", "charts"),
      note = "Monthly Statement of the Public Debt data; useful for debt aggregates.",
      heavy = FALSE
    ),
    form13f = list(
      outputs = file.path(PROCESSED_DIR, "form13f_treasury_by_sector.Rda"),
      build = function(first_date, last_date, force_download) {
        build_form13f_data()
      },
      role = "future",
      note = "SEC 13F Treasury holdings; heavy future extension, excluded by default.",
      heavy = TRUE
    )
  )
  
  if (!include_heavy) {
    steps <- steps[!vapply(steps, `[[`, logical(1), "heavy")]
  }
  if (profile == "model") {
    steps <- steps[vapply(steps, function(x) "model" %in% x$role, logical(1))]
  }
  if (profile == "charts") {
    steps <- steps[vapply(steps, function(x) "charts" %in% x$role, logical(1))]
  }
  steps
}

run_data_pipeline <- function(steps = NULL,
                              force_build = FALSE,
                              force_download = FALSE,
                              first_date = default_first_date,
                              last_date = default_last_date,
                              include_heavy = FALSE,
                              profile = c("default", "model", "charts", "all")) {
  profile <- match.arg(profile)
  available_steps <- data_pipeline_steps(include_heavy = include_heavy, profile = profile)
  
  if (is.null(steps) || identical(steps, "all")) {
    steps <- names(available_steps)
  }
  
  unknown_steps <- setdiff(steps, names(available_steps))
  if (length(unknown_steps) > 0) {
    stop("Unknown data pipeline step(s): ", paste(unknown_steps, collapse = ", "), call. = FALSE)
  }
  
  for (step_name in steps) {
    step <- available_steps[[step_name]]
    is_remote <- isTRUE(step$remote)
    effective_force <- force_build
    if (is_remote && !force_download) {
      effective_force <- FALSE
    }
    run_cached_step(
      name = step_name,
      output_files = step$outputs,
      force = effective_force,
      use_cache_on_error = !force_download,
      build = function() {
        step$build(first_date, last_date, force_download)
      }
    )
  }
  
  invisible(TRUE)
}
