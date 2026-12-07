# ==============================================================================
#                      US Financial Accounts (Z.1) – Treasury Securities by Holder
#
#                          Source: Financial Accounts
# ==============================================================================

# ==============================================================================
# This script processes the Federal Reserve Financial Accounts (Z.1) tables
# L.210 (stocks) and F.210 (flows) to construct holder-based datasets
# for U.S. Treasury securities.
#
# Indexation for future cleaning:
#   1. L.210 is the object actually saved and used downstream (`l210`,
#      `l210_gdp`). It is mainly a chart/diagnostic dataset at this stage.
#   2. Rest-of-world holdings are allocated across domestic holder categories
#      using domestic shares. This is a practical charting convention, not a
#      structural model assumption.
#   3. F.210 is parsed at the end for future use, but is not saved yet. Keep it
#      here until we decide whether Treasury flow-of-funds data enter the model.
#
# For each table (L anf F), the script:
#  - maps series codes to variable names using  Z.1 dictionaries
#  - separates Treasury bills (short-term) from notes and bonds (long-term)
#
# For stock data (L.210): the first variables correspond to total Treasury
# securities outstanding (short-term and long-term). The variable
# `all_sectors_treasury_securities_asset` equals the sum of sectoral holdings
# minus `instrument_discrepancies_treasury_securities_level`, which captures
# accumulated valuation differences between issuance and holdings.
#
# We construct l210_gdp data, which are sector holdings as a fraction of
# nominal GDP.
# ==============================================================================

# ---- Libraries ----
library(readr)
library(dplyr)
library(tibble)
library(stringr)
library(tidyr)
library(zoo)

set_fred_key_if_available()
N_gdp <- fredr::fredr(series_id = "GDP")
gdp_q_level <- N_gdp %>%
  mutate(date = as.yearqtr(as.Date(date), format = "%Y:Q%q"))%>%
  select(date, `GDP (billions)` = value)

# ==============================================================================
# helper functions (to use for stock and flows )
# ==============================================================================

# attach variable labels
add_labels <- function(df, dict) {
  label_vec <- dict %>% dplyr::select(V1, V2) %>% deframe()
  for (v in intersect(names(df), names(label_vec))) {
    attr(df[[v]], "label") <- label_vec[[v]]
  }
  df
}

# Rename variables using dictionary
rename_from_dict <- function(df, dict, max_len = 50) {
  rename_map <- dict %>%
    mutate(
      short = V2 %>%
        str_to_lower() %>%
        str_replace_all("[^a-z0-9]+", "_") %>%
        str_replace_all("_+", "_") %>%
        str_replace_all("^_|_$", "") %>%
        str_sub(1, max_len)
    ) %>%
    dplyr::select(V1, short)
  
  rename_vec <- rename_map$short
  names(rename_vec) <- rename_map$V1
  
  df %>%
    rename_with(~ rename_vec[.x], .cols = intersect(names(df), names(rename_vec)))
}

# Collapse insurance companies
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

# Collapse pension funds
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

# ==============================================================================
# STOCKS – L210
# ==============================================================================

l210_raw  <- read_csv("../Data/US/Financial Accounts/z1_csv_files/csv/l210.csv",
                      show_col_types = FALSE)
name_l210 <- read.delim("../Data/US/Financial Accounts/z1_csv_files/data_dictionary/l210.txt",
                        header = FALSE)

l210 <- l210_raw %>%
  add_labels(name_l210) %>%
  mutate(date = as.yearqtr(date, format = "%Y:Q%q")) %>% 
  rename_from_dict(name_l210) %>%
  dplyr::select(-c(monetary_authority_total_treasury_securities_asset, #remove otherwise counted twice (total ; st + lt)
                   property_casualty_insurance_companies_treasury_sec,
                   life_insurance_companies_treasury_securities_asset,
                   private_defined_benefit_pension_funds_treasury_sec, # sum of private defined = pension fund
                   private_defined_contribution_pension_funds_treasur,
                   federal_government_defined_benefit_retirement_fund, # sum = Federal government retirement funds
                   federal_government_defined_contribution_retirement,
                   money_market_funds_treasury_securities_asset,
                   mutual_funds_treasury_securities_asset_market_valu,
                   rest_of_the_world_treasury_securities_asset,
                   federal_government_total_nonmarketable_treasury_se)) %>% #Nonmarketable Treasury securities are classified as other loans and advances because they are not negotiable and are therefore not considered debt securities.
  rename(monetary_authority_treasury_st = monetary_authority_treasury_bills_asset,
         monetary_authority_treasury_lt = monetary_authority_other_treasury_securities_exclu,
         
         property_casualty_insurance_companies_treasury_st = property_casualty_insurance_companies_treasury_bil,
         property_casualty_insurance_companies_treasury_lt = property_casualty_insurance_companies_other_treasu,
         
         life_insurance_treasury_st = life_insurance_companies_treasury_bills_including_,
         life_insurance_treasury_lt = life_insurance_companies_other_treasury_securities,
         
         money_market_funds_treasury_st = money_market_funds_treasury_bills_asset,
         money_market_funds_treasury_lt =  money_market_funds_other_treasury_securities_exclu,
         
         mutual_funds_treasury_st = mutual_funds_treasury_bills_asset,
         mutual_funds_treasury_lt = mutual_funds_other_treasury_securities_excluding_t,
         
         rest_of_the_world_treasury_st = rest_of_the_world_treasury_bills_and_certificates_,
         rest_of_the_world_treasury_lt = rest_of_the_world_other_treasury_securities_exclud
  ) %>%
  collapse_insurance() %>%
  collapse_pensions()

# check that colummns of sector adds up to the addition of all sectors holdings 
check_identity <- abs(
  rowSums(l210[, -c(1:5, 29)], na.rm = TRUE) -
    l210[, 5]
) < 1e-6

# ==============================================================================
# Allocation of rest-of-world holdings

# Rest of the world: to approximate final holder groups, we compute domestic
# sector shares excluding ROW and apply those shares to ROW holdings. This keeps
# the aggregate total intact while avoiding a separate ROW holder block in charts.

# 1. compute total adjusted (the sum of sectoral holdings
# minus `instrument_discrepancies_treasury_securities_level`) for share adding up to 1

# no need: it is l210$all_sectors_treasury_securities_asse
# l210$total_adjust <- l210$federal_government_total_marketable_treasury_secur - 
#                      l210$instrument_discrepancies_treasury_securities_level

# compute total ROW
l210$total_ROW <- l210$rest_of_the_world_treasury_lt + l210$rest_of_the_world_treasury_st

#compute total domestic
l210$domestic_total <- l210$all_sectors_treasury_securities_asset - l210$total_ROW

# non sector columns 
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

# check that sectoe adds up to domestic total
check_identity <- abs(
  rowSums(l210[,sector_cols], na.rm = TRUE) -
    l210[, "domestic_total"]
) < 1e-6

# compute domestic shares 
l210 <- l210 %>%
  mutate(
    across(all_of(sector_cols),
           ~ .x / domestic_total,
           .names = "share_{.col}"))

share_cols <- paste0("share_", sector_cols)

#allocate ROW 
l210 <- l210 %>%
  mutate(
    across(all_of(share_cols),
           ~ .x * total_ROW,
           .names = "row_alloc_{sub('^share_', '', .col)}"))

#add allocated ROW back to sectors 
for(i in seq_along(sector_cols)){
  l210[[sector_cols[i]]] <-
    l210[[sector_cols[i]]] +
    l210[[paste0("row_alloc_", sector_cols[i])]]
}

# can drop share and row_alloc_ as don't need them anymore
l210 <- l210 %>%
  select(-starts_with("share_"),
         -starts_with("row_alloc_"))

##check it works:
check_total <- abs(
  rowSums(l210[, sector_cols], na.rm = TRUE) -
    l210$all_sectors_treasury_securities_asset
) < 1e-6


# write.csv(l210,
#           "Data/l210_row_handeled.csv",
#           row.names = FALSE)

# ==============================================================================
# Construct dataset as share of gdp
# ==============================================================================

l210_gdp <- l210 %>%
  left_join(gdp_q_level, by = "date") %>% 
  #select(-starts_with("share_")) %>%
  mutate(
    gdp_million = `GDP (billions)` * 1000,
    across(-c(date, `GDP (billions)`, gdp_million),
           ~ .x / gdp_million)
  )

save(l210, l210_gdp, file = "Data/l210.Rda")
# comments: 
# - private_pension_funds_treasury_securities_asset = private_defined_benefit_pension_funds_treasury_sec + private_defined_contribution_pension_funds_treasur
# - federal_government_retirement_funds_treasury_secur = federal_government_defined_benefit_retirement_fund + federal_government_defined_contribution_retirement

# insurance companies and pension funds (= + FL523061105 + FL593061105),
# with FL523061105.Q:	Insurance companies; Treasury securities; asset
# with FL593061105.Q:	Pension funds; Treasury securities; asset

#l210_clean$insurance_companies_treasury_securities_total <- l210_clean$insurance_companies_treasury_securities_st + l210_clean$insurance_companies_treasury_securities_lt 

# pension funds: = + FL223061143 + FL573061105 + FL343061105

# check_identity <- abs(
#   rowSums(l210_clean[, -c(1:5, 29:30)], na.rm = TRUE) -
#     l210_clean[, 5]
# ) < 1e-6

# Gives a datset with first 3 variables being total securities (bill and long term), then
# "all_sectors_treasury_securities_asset" is the sum of all following columns (ie how much 
# each sector holds) minus "instrument_discrepancies_treasury_securities_level" 
# which is the accumulated valuation difference between issuance and holdings.


# ==============================================================================
# Table – L210
# ==============================================================================

# choose dates to keep.
dates_keep <- c("1990:Q1", "2000:Q2", 
                "2010:Q3", "2020:Q4", 
                "2025:Q2")

#l210$date <- as.Date(as.yearqtr(l210$date, format = "%Y:Q%q"))
l210_sel <- l210 %>%
  filter(date %in% dates_keep)

#keep only sector with ST and LT disagregation 
table_data <- l210_sel %>%
  transmute(
    date,
    
    total_ST = federal_government_total_marketable_treasury_bills,
    total_LT = federal_government_other_marketable_treasury_secur,
    
    Monetary_Authority_ST = monetary_authority_treasury_st,
    Monetary_Authority_LT = monetary_authority_treasury_lt,
    
    Insurance_ST = insurance_companies_treasury_securities_st,
    Insurance_LT = insurance_companies_treasury_securities_lt,
    
    MMF_ST = money_market_funds_treasury_st,
    MMF_LT = money_market_funds_treasury_lt,
    
    Mutual_ST = mutual_funds_treasury_st,
    Mutual_LT = mutual_funds_treasury_lt,
    
    ROW_ST = rest_of_the_world_treasury_st,
    ROW_LT = rest_of_the_world_treasury_lt
  )


#in billion, divide by 1000, and compute % of total debt
table_data <- table_data %>%
  mutate(
    across(contains("_ST"), ~ .x / 1e3),
    across(contains("_LT"), ~ .x / 1e3),
    
    Monetary_Authority_ST_pct = 100 * Monetary_Authority_ST / (total_ST ),
    Monetary_Authority_LT_pct = 100 * Monetary_Authority_LT / (total_LT ),
    
    Insurance_ST_pct = 100 * Insurance_ST / (total_ST ),
    Insurance_LT_pct = 100 * Insurance_LT / (total_LT),
    
    MMF_ST_pct = 100 * MMF_ST / (total_ST ),
    MMF_LT_pct = 100 * MMF_LT / (total_LT ),
    
    Mutual_ST_pct = 100 * Mutual_ST / (total_ST),
    Mutual_LT_pct = 100 * Mutual_LT / (total_LT ),
    
    ROW_ST_pct = 100 * ROW_ST / (total_ST ),
    ROW_LT_pct = 100 * ROW_LT / (total_LT )
  )


format_cell <- function(level, pct) {
  paste0(round(level,1), " (",
         round(pct,1), "\\%)")
}

#create latex table
latex.table <- character(0)

# ---- Header ----
latex.table <- c(latex.table,
                 "\\begin{table}[ht]",
                 "\\centering",
                 "\\caption{Treasury Holdings by Sector and Maturity}",
                 "\\label{tab:maturity_holdings}",
                 "\\begin{tabular}{llcc}",
                 "\\toprule",
                 "Date & Sector & Short-Term (bn) & Long-Term (bn) \\\\",
                 "\\midrule"
)

# ---- Body ----
for(i in 1:nrow(table_data)) {
  
  year <- table_data$date[i]
  
  latex.table <- c(latex.table,
                   
                   paste0("\\multirow{5}{*}{", year, "} ",
                          "& Monetary Authority & ",
                          format_cell(table_data$Monetary_Authority_ST[i],
                                      table_data$Monetary_Authority_ST_pct[i]),
                          " & ",
                          format_cell(table_data$Monetary_Authority_LT[i],
                                      table_data$Monetary_Authority_LT_pct[i]),
                          " \\\\"),
                   
                   paste0("& Insurance & ",
                          format_cell(table_data$Insurance_ST[i],
                                      table_data$Insurance_ST_pct[i]),
                          " & ",
                          format_cell(table_data$Insurance_LT[i],
                                      table_data$Insurance_LT_pct[i]),
                          " \\\\"),
                   
                   paste0("& Money Market Funds & ",
                          format_cell(table_data$MMF_ST[i],
                                      table_data$MMF_ST_pct[i]),
                          " & ",
                          format_cell(table_data$MMF_LT[i],
                                      table_data$MMF_LT_pct[i]),
                          " \\\\"),
                   
                   paste0("& Mutual Funds & ",
                          format_cell(table_data$Mutual_ST[i],
                                      table_data$Mutual_ST_pct[i]),
                          " & ",
                          format_cell(table_data$Mutual_LT[i],
                                      table_data$Mutual_LT_pct[i]),
                          " \\\\"),
                   
                   paste0("& Rest of the World & ",
                          format_cell(table_data$ROW_ST[i],
                                      table_data$ROW_ST_pct[i]),
                          " & ",
                          format_cell(table_data$ROW_LT[i],
                                      table_data$ROW_LT_pct[i]),
                          " \\\\"),
                   
                   "\\midrule"
  )
  
}

# Remove final midrule
latex.table <- latex.table[-length(latex.table)]

# ---- Footer ----
latex.table <- c(latex.table,
                 "\\bottomrule",
                 "\\end{tabular}",
                 "\\begin{footnotesize}",
                 "\\parbox{\\linewidth}{\\textit{Note}: The table reports sectoral holdings of marketable U.S. Treasury securities at selected dates, disaggregated by maturity. Entries are expressed in billions of U.S. dollars. Percentages in parentheses denote the share of total short-term Treasury debt (for Treasury bills) or total long-term Treasury debt (for Treasury notes and bonds), respectively.}",
                 "\\end{footnotesize}",
                 "\\end{table}"
)

#save it 
# writeLines(latex.table, "~/Desktop/Research/PH/Data/US data/Financial Accounts/output/Tables/table_maturity_holdings.tex")

# ==============================================================================
# FLOWS – F210
# ==============================================================================

f210_raw <- read_csv("../Data/US/Financial Accounts/z1_csv_files/csv/f210.csv",
                     show_col_types = FALSE)
f210_raw[-1] <- lapply(f210_raw[-1], readr::parse_number)

name_f210 <- read.delim("../Data/US/Financial Accounts/z1_csv_files/data_dictionary/f210.txt",
                        header = FALSE)

f210 <- f210_raw %>%
  add_labels(name_f210) %>%
  rename_from_dict(name_f210) %>%
  dplyr::select(-c(monetary_authority_total_treasury_securities_asset,
                   property_casualty_insurance_companies_treasury_sec,
                   life_insurance_companies_treasury_securities_asset,
                   private_defined_benefit_pension_funds_treasury_sec,
                   private_defined_contribution_pension_funds_treasur,
                   federal_government_defined_benefit_retirement_fund,
                   federal_government_defined_contribution_retirement,
                   money_market_funds_treasury_securities_asset,
                   mutual_funds_treasury_securities_asset_market_valu,
                   rest_of_the_world_treasury_securities_asset,
                   federal_government_total_nonmarketable_treasury_se )) %>% #Nonmarketable Treasury securities are classified as other loans and advances because they are not negotiable and are therefore not considered debt securities.
  rename(monetary_authority_treasury_st = monetary_authority_treasury_bills_asset,
         monetary_authority_treasury_lt = monetary_authority_other_treasury_securities_exclu,
         
         property_casualty_insurance_companies_treasury_st = property_casualty_insurance_companies_treasury_bil,
         property_casualty_insurance_companies_treasury_lt =  property_casualty_insurance_companies_other_treasu,
         
         life_insurance_treasury_st = life_insurance_companies_treasury_bills_including_,
         life_insurance_treasury_lt = life_insurance_companies_other_treasury_securities,
         
         money_market_funds_treasury_st = money_market_funds_treasury_bills_asset,
         money_market_funds_treasury_lt = money_market_funds_other_treasury_securities_exclu,
         
         mutual_funds_treasury_st = mutual_funds_treasury_bills_asset,
         mutual_funds_treasury_lt = mutual_funds_other_treasury_securities_excluding_t,
         
         rest_of_the_world_treasury_st = rest_of_the_world_treasury_bills_and_certificates_,
         rest_of_the_world_treasury_lt = rest_of_the_world_other_treasury_securities_exclud) %>%
  collapse_insurance() %>%
  collapse_pensions()
