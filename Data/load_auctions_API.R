# Legacy wrapper. The maintained implementation is in
# Scripts/data/build_auctions.R.

source("Scripts/data/build_auctions.R")

quarter_start <- function(year, quarter) {
  as.Date(zoo::as.yearqtr(sprintf("%d Q%d", year, quarter), format = "%Y Q%q"))
}

quarter_end <- function(year, quarter) {
  as.Date(
    zoo::as.yearqtr(sprintf("%d Q%d", year, quarter), format = "%Y Q%q"),
    frac = 1
  )
}

first_date <- if (exists("first_year", inherits = TRUE) &&
                  exists("first_quarter", inherits = TRUE)) {
  quarter_start(first_year, first_quarter)
} else {
  as.Date("1960-01-01")
}

last_date <- if (exists("last_year", inherits = TRUE) &&
                 exists("last_quarter", inherits = TRUE)) {
  quarter_end(last_year, last_quarter)
} else {
  as.Date("2026-03-31")
}

auction_build <- build_auctions(first_date = first_date, last_date = last_date)
auctions <- auction_build$auctions
GDP <- auction_build$GDP

invisible(auction_build)
