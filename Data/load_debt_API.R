# ==============================================================================
#                                 US data on treasury debt
# ==============================================================================

library(httr)
library(jsonlite)
library(dplyr)

# Base URL
url <- "https://api.fiscaldata.treasury.gov/services/api/fiscal_service/v1/debt/mspd/mspd_table_1"

# Query parameters
params <- list(
  fields = "record_date,security_type_desc,security_class_desc,debt_held_public_mil_amt,intragov_hold_mil_amt",
  "page[size]" = 10000
)
# Request
res <- GET(url, query = params)

# Parse JSON
txt <- content(res, as = "text", encoding = "UTF-8")
data_json <- fromJSON(txt)

# Extract data
df <- data_json$data

# Convert types
df <- df %>%
  mutate(
    record_date = as.Date(record_date),
    debt_held_public_mil_amt = as.numeric(debt_held_public_mil_amt),
    intragov_hold_mil_amt = as.numeric(intragov_hold_mil_amt)
  )

debt_mspd <- df

save(debt_mspd, file = "Data/debt_mspd.Rda")
