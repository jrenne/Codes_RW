# ==============================================================================
#                  Holdings of US treasury of the FED
# ==============================================================================

# Using the New York Fed SOMA API, we construct two datasets: `fed_holdings_summary`
# and `fed_holdings`.
# `fed_holdings_summary` provides weekly aggregate information on the Federal
# Reserve's SOMA portfolio, including the total par value (in USD) of holdings by
# security category (Treasury bills, notes, bonds, TIPS, and FRNs), as well as the
# amount of inflation compensation associated with TIPS.
# `fed_holdings` provides security-level data on the Fed’s Treasury holdings for
# each weekly snapshot. For each security (identified by CUSIP), the dataset
# includes information such as maturity date, coupon rate, par value held by the
# Fed, the percentage of the issue held by the Fed, and the security type.
#
# Indexation for future cleaning:
#   1. This is chart/diagnostic material for now, not a required model input.
#   2. The summary endpoint is fast; the security-level endpoint loops over all
#      weekly as-of dates and is the reason this step can be slow.
#   3. The pipeline therefore keeps this cached unless force_download = TRUE.

library(httr)
library(jsonlite)
library(dplyr)
library(purrr)

read_soma_json <- function(url) {
  res <- GET(url, user_agent("RW preferred-habitat research"))
  stop_for_status(res)
  fromJSON(content(res, as = "text", encoding = "UTF-8"))
}

# fed_holdings_summary (weekly holdings, by security type)
summary_url <- "https://markets.newyorkfed.org/api/soma/summary.json"
df <- read_soma_json(summary_url)$soma$summary

fed_holdings_summary <- df %>% 
  select(asOfDate,tips,tipsInflationCompensation,notesbonds,bills,frn)

# ==== download, for each available date, the holdings, by security ======

#for one date : url <- "https://markets.newyorkfed.org/api/soma/tsy/get/all/asof/2003-07-09.json"

# available dates: 
dates_url <- "https://markets.newyorkfed.org/api/soma/asofdates/list.json"
dates <- read_soma_json(dates_url)$soma$asOfDates

#function to download one date:
get_soma <- function(date) {
  
  url <- paste0(
    "https://markets.newyorkfed.org/api/soma/tsy/get/all/asof/",
    date,
    ".json"
  )
  
  df <- read_soma_json(url)$soma$holdings
  df$asOfDate <- date
  df
}

# takes some time (couple of minutes)
fed_holdings <- purrr::map_dfr(seq_along(dates), function(i) {
  if (i == 1 || i %% 100 == 0 || i == length(dates)) {
    message("Downloading SOMA date ", i, " of ", length(dates), ": ", dates[[i]])
  }
  get_soma(dates[[i]])
})

save(fed_holdings, fed_holdings_summary, file = ("Data/fed_holdings.Rda"))
