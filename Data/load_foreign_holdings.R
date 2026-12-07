# ==============================================================================
#FOREIGN RESIDENTS' PORTFOLIO HOLDINGS OF U.S. SECURITIES (SHL & SHLA ANNUAL SURVEYS)
#
#                          Source: TIC
#   can help to know quantity foreign holdings of TIPS 
# ==============================================================================
#
# Indexation for future cleaning:
#   1. `foreign_holdings_security` gives annual foreign holdings by security
#      class. This is chart/diagnostic material for now.
#   2. `foreign_holdings_maturity` gives maturity buckets by holder block
#      (total/foreign official/private). Some totals do not add exactly because
#      the TIC tables have unknown maturity buckets.
#   3. Source files live in Data/shl and are local inputs, so this step should
#      remain fast and cached once the source files are present.

# https://home.treasury.gov/data/treasury-international-capital-tic-system/us-liabilities-to-foreigners-from-holdings-of-us-securities

library(dplyr)
library(stringr)
library(data.table)
library(readr)
library(tidyr)
library(purrr)
library(rvest)


# ==============================================================================
# ==============================================================================

path <- "Data/shl"
folder <- list.dirs(path, recursive = FALSE)
files <- list.files(path, recursive = TRUE, full.names = TRUE)

# ==============================================================================
# 1. Table total : LT Total/	LT  Nominal	/ LT Treasury TIPS/	LT Treasury FRN	/ ST Treasury Total
# ==============================================================================

# table 7 for 2025-2020

app07_files <- files[
  str_detect(basename(files), "(?i)(app)?07") &
    str_detect(basename(files), "\\.csv$") &
    !str_detect(basename(files), "_data_") &
    str_detect(basename(files), "202[0-5]")
]

shl_app07_panel <- map_dfr(app07_files, function(f) {
  
  year <- str_extract(basename(f), "\\d{4}")
  
  read.csv(f, skip = 5, header = TRUE) %>%
    filter(Countries.and.Regions %in% c("Total", "institutions"))%>%  
    mutate(year = as.numeric(year)) %>% 
    filter(year >= 2020)
  
})

# table 3 for 2014 à 2019

app07_files_2 <- files[
  str_detect(basename(files), "(?i)(tab03|app03)") &
    str_detect(basename(files), "\\.csv$") &
    !str_detect(basename(files), "_data_") &
    !str_detect(files, "202[0-9]") 
]

app07_files_2 <- app07_files_2[
  app07_files_2 != "Data/shl/shla2016r-appx/shl_app03_2015.csv"
]

shl_app07_panel_2 <- map_dfr(app07_files_2, function(f) {
  
  year <- str_extract(f, "\\d{4}")
  
  skip_val <- ifelse(year == "2014", 10, 5)
  
  read.csv(f, skip = skip_val, header = TRUE) %>%
    mutate(year = as.numeric(year))  %>% 
    filter(Countries.and.Regions %in% c("Total", "institutions")) 
})

foreign_holdings_security_1 <- rbind(shl_app07_panel_2, shl_app07_panel) %>%
  arrange(year) %>% 
  mutate(across(-c(1, year), readr::parse_number)) 

colnames(foreign_holdings_security_1)[3] <- "Total LT"


# ==============================================================================
# Data before 2014. Table total : LT Total/	LT  Nominal	/ LT Treasury TIPS/	LT Treasury FRN	/ ST Treasury Total
# ==============================================================================

years <- 2011:2013

df_all <- map_dfr(years, function(y) {
  
  file <- paste0("Data/shl/shla", y, "r-appx.xls")
  
  page <- read_html(file)
  tables <- html_table(page, fill = TRUE)
  
  df <- tables[[4]] %>%
    mutate(year = y)
  
  df
})

df_all <- df_all %>%
  rename_with(~colnames(foreign_holdings_security_1)[1:6], .cols = 1:6) %>%
  select(1:6, year) %>%
  mutate(
    Countries.and.Regions = str_squish(Countries.and.Regions),
    Countries.and.Regions = case_when(
      Countries.and.Regions == "Total" ~ "Total",
      str_detect(Countries.and.Regions, "foreign official institutions") ~ "institutions",
      TRUE ~ Countries.and.Regions
    )
  ) %>%
  filter(Countries.and.Regions %in% c("Total", "institutions")) %>%
  mutate(across(-c(1, year), readr::parse_number))

foreign_holdings_security <- bind_rows(foreign_holdings_security_1,df_all)

# ==============================================================================
# Maturity bucket (data from 2015 to 2025, in files 2021 to 2024) 
# ! total may not add up as some maturities are unknown for some bonds 
# ==============================================================================

app12_files <- files[
  str_detect(basename(files), "(?i)(app)?12") &
    str_detect(basename(files), "\\.csv$") &
    !str_detect(basename(files), "_data_") 
]

app12_files <- app12_files[
  order(as.numeric(str_extract(app12_files, "\\d{4}")))
]

# df_1 <- read_csv(
#   app12_files[4], # 2024 => to get from 2018 to 2024
#   skip = 6
# )
# 
# colnames(df_1)[1] <- "maturity"
# start <- which(str_detect(df_1$maturity, "U\\.S\\. Treasur"))[1]
# end   <- which(str_detect(df_1$maturity, "U.S. Treasuries Private"))[1] + 15
# 
# treasuries <- df_1 %>%
#   slice(start:end)
# 
# treasury_maturity <- treasuries %>%
#   
#   # identify blocks
#   mutate(block = case_when(
#     str_detect(maturity, "^U\\.S\\. Treasuries$") ~ "Total",
#     str_detect(maturity, "U\\.S\\. Treasuries FOI") ~ "FOI",
#     str_detect(maturity, "U\\.S\\. Treasuries Private") ~ "Private",
#     TRUE ~ NA_character_
#   )) %>%
#   
#   # fill block down
#   tidyr::fill(block) %>%
#   
#   # keep only maturity buckets
#   # filter(str_detect(maturity, "year")) %>%
#   
#   # reshape years
#   pivot_longer(
#     cols = matches("^20[0-9]{2}$"),
#     names_to = "year",
#     values_to = "value"
#   ) %>%
#   
#   # reshape type
#   pivot_wider(names_from = block, values_from = value)
# 

######

app12_panel <- map_dfr(app12_files[c(1,3:4)], function(f){
  
  release_year <- str_extract(basename(f), "\\d{4}")
  
  df <- read_csv(f, skip = 6, show_col_types = FALSE)
  colnames(df)[1] <- "maturity"
  
  start <- which(str_detect(df$maturity, "U\\.S\\. Treasur"))[1]
  end   <- which(str_detect(df$maturity, "U.S. Treasuries Private"))[1] + 15
  
  treasuries <- df %>%
    slice(start:end) %>%
    mutate(
      block = case_when(
        str_detect(maturity, "^U\\.S\\. Treasuries$") ~ "Total",
        str_detect(maturity, "U\\.S\\. Treasuries FOI") ~ "FOI",
        str_detect(maturity, "U\\.S\\. Treasuries Private") ~ "Private",
        TRUE ~ NA_character_
      )
    ) %>%
    tidyr::fill(block) %>%
    pivot_longer(
      cols = matches("^20[0-9]{2}$"),
      names_to = "year",
      values_to = "value"
    ) %>%
    mutate(
      year = as.numeric(year),
      release_year = as.numeric(release_year)
    )
  
  treasuries
})

foreign_holdings_maturity <- app12_panel %>%
  arrange(year, maturity, block, desc(release_year)) %>%
  distinct(year, maturity, block, .keep_all = TRUE) %>%
  filter(!is.na(maturity)) %>%
  select(-release_year)

foreign_holdings_maturity$value <- readr::parse_number(foreign_holdings_maturity$value)
foreign_holdings_maturity$maturity <- as.factor(foreign_holdings_maturity$maturity)
save(foreign_holdings_security, foreign_holdings_maturity, file = "Data/foreign_holdings.Rda")
