# Build Treasury auction data ---------------------------------------------------

source("Scripts/config.R")
source("Scripts/utils/data_cache.R")

TREASURY_AUCTIONS_URL <- "https://api.fiscaldata.treasury.gov/services/api/fiscal_service/v1/accounting/od/auctions_query"

auction_fields <- c(
  "cusip",
  "security_type",
  "security_term",
  "auction_date",
  "issue_date",
  "maturity_date",
  "price_per100",
  "cash_management_bill_cmb",
  "currently_outstanding",
  "est_pub_held_mat_by_type_amt",
  "floating_rate",
  "int_rate",
  "mat_date",
  "offering_amt",
  "reopening",
  "inflation_index_security",
  "total_accepted"
)

fetch_auction_page_once <- function(page,
                                    page_size = 10000,
                                    start_date = as.Date("1980-01-01")) {
  resp <- request(TREASURY_AUCTIONS_URL) |>
    req_user_agent("RW preferred-habitat research") |>
    req_timeout(30) |>
    req_url_query(
      fields = paste(auction_fields, collapse = ","),
      filter = paste0("security_type:in:(Bill,Note,Bond),auction_date:gte:", start_date),
      sort = "-auction_date",
      `page[size]` = page_size,
      `page[number]` = page,
      format = "json"
    ) |>
    req_perform()
  
  out <- jsonlite::fromJSON(httr2::resp_body_string(resp), flatten = TRUE)

  list(
    data = tibble::as_tibble(out$data),
    pages = as.integer(out$meta$`total-pages`)
  )
}

fetch_auction_page <- function(page,
                               page_size = 10000,
                               start_date = as.Date("1980-01-01"),
                               max_tries = 3) {
  for (try in seq_len(max_tries)) {
    out <- tryCatch(
      fetch_auction_page_once(page, page_size, start_date),
      error = function(e) e
    )
    
    if (!inherits(out, "error")) {
      return(out)
    }
    if (try == max_tries) {
      stop(out)
    }
    
    wait <- min(15, 2^try)
    message(
      "Auction page ", page, " failed on try ", try, " of ", max_tries,
      ". Retrying in ", wait, " seconds. Error: ", conditionMessage(out)
    )
    Sys.sleep(wait)
  }
}

download_auction_data <- function(start_date = as.Date("1980-01-01"),
                                  page_size = 10000) {
  first <- fetch_auction_page(1, page_size = page_size, start_date = start_date)
  
  all_data <- first$data
  n_pages <- first$pages
  
  if (n_pages >= 2) {
    for (page in 2:n_pages) {
      message("Downloading page ", page, " of ", n_pages)
      all_data <- dplyr::bind_rows(
        all_data,
        fetch_auction_page(page, page_size = page_size, start_date = start_date)$data
      )
      Sys.sleep(0.1)
    }
  }
  
  all_data
}

clean_auction_data <- function(auctions) {
  auctions$maturity_date <- as.Date(auctions$maturity_date)
  auctions$auction_date <- as.Date(auctions$auction_date)
  auctions$issue_date <- as.Date(auctions$issue_date)
  auctions$total_accepted <- as.numeric(auctions$total_accepted)
  auctions$int_rate <- as.numeric(auctions$int_rate) / 100
  auctions$int_rate[is.na(auctions$int_rate)] <- 0
  auctions
}

download_nominal_gdp <- function(first_date, last_date) {
  gdp <- fredr::fredr(
    series_id = "GDP",
    observation_start = first_date,
    observation_end = last_date
  ) |>
    dplyr::select(date, value) |>
    dplyr::rename(nominal_gdp = value)
  
  data.frame(
    DATE = as.Date(gdp$date, "%Y-%m-%d"),
    GDP = gdp$nominal_gdp
  )
}

build_auctions <- function(first_date = as.Date("1960-01-01"),
                           last_date = as.Date("2025-12-31"),
                           auction_start_date = as.Date("1980-01-01"),
                           output_file = file.path(DATA_DIR, "auctions.Rda")) {
  attach_packages(c("fredr", "dplyr", "httr2", "jsonlite", "tibble", "zoo"))
  set_fred_key_if_available()
  
  auctions <- download_auction_data(start_date = auction_start_date)
  auctions <- clean_auction_data(auctions)
  GDP <- download_nominal_gdp(first_date, last_date)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  save(auctions, GDP, file = output_file)
  
  invisible(list(auctions = auctions, GDP = GDP))
}
