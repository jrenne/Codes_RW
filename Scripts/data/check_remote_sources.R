# Check availability of public remote data sources -----------------------------

source("Scripts/config.R")

library(httr2)

check_treasury_auctions_api <- function(verbose = TRUE) {
  url <- "https://api.fiscaldata.treasury.gov/services/api/fiscal_service/v1/accounting/od/auctions_query"
  out <- tryCatch(
    {
      resp <- request(url) |>
        req_user_agent("RW preferred-habitat research") |>
        req_timeout(15) |>
        req_url_query(
          fields = "cusip,auction_date,maturity_date,total_accepted",
          filter = "security_type:in:(Bill,Note,Bond),auction_date:gte:1980-01-01",
          sort = "-auction_date",
          `page[size]` = 1,
          `page[number]` = 1,
          format = "json"
        ) |>
        req_perform()
      body <- resp_body_json(resp, simplifyVector = TRUE)
      list(ok = TRUE, status = resp_status(resp), sample = body$data)
    },
    error = function(e) {
      list(ok = FALSE, error = conditionMessage(e))
    }
  )
  
  if (verbose) {
    if (isTRUE(out$ok)) {
      message("Treasury auctions API reachable.")
      print(out$sample)
    } else {
      message("Treasury auctions API NOT reachable: ", out$error)
    }
  }
  invisible(out)
}
