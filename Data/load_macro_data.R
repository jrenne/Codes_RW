# ==============================================================================
# Data download and preparation
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Options and paths
# ------------------------------------------------------------------------------

start_date <- as.Date(first_date)
end_date   <- as.Date(last_date)

dir.create("Data", recursive = TRUE, showWarnings = FALSE)
dir.create("Data/SPF", recursive = TRUE, showWarnings = FALSE)
dir.create("Data/others", recursive = TRUE, showWarnings = FALSE)
dir.create("Data/yields", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Helper functions
# ------------------------------------------------------------------------------

# Download a file if needed
download_if_needed <- function(url, destfile, force = FALSE) {
  if (force || !file.exists(destfile)) {
    download.file(url, destfile = destfile, mode = "wb")
  }
}

# Convert YEAR / QUARTER into quarter-start date
make_qdate <- function(year, quarter) {
  as.Date(sprintf("%d-%02d-01", year, 1 + 3 * (quarter - 1)))
}

# Download one FRED series at quarterly frequency and return date + value column
get_fred_q <- function(series_id, start_date, end_date) {
  fredr(
    series_id          = series_id,
    observation_start  = start_date,
    observation_end    = end_date,
    frequency          = "q",
    aggregation_method = "avg"
  ) %>%
    transmute(date, !!series_id := value)
}

# Read SPF file, build quarterly date, restrict sample
read_spf_file <- function(path, na = "#N/A") {
  readxl::read_xlsx(path = path, na = na) %>%
    mutate(date = make_qdate(YEAR, QUARTER)) %>%
    filter(date >= start_date & date <= end_date)
}

# Read GSW csv, aggregate to quarterly averages, keep selected columns
read_gsw_q <- function(path, skip, keep_cols) {
  
  dat <- read.csv(path, skip = skip, check.names = FALSE)
  dat$Date <- as.Date(dat$Date)
  
  dat <- dat %>%
    arrange(Date) %>%
    filter(Date >= start_date & Date <= end_date) %>%
    mutate(qdate = zoo::as.yearqtr(Date)) %>%
    group_by(qdate) %>%
    summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
    mutate(date = as.Date(qdate)) %>%
    dplyr::select(date, dplyr::all_of(keep_cols))
  
  dat
}

list.variables <- c(
  "DTB3", "THREEFY1", "THREEFY2", "THREEFY5", "THREEFY10",
  "THREEFYTP5", "THREEFYTP10",
  "CPIAUCSL", "GDPPOT", "GDPC1", "DFII5", "DFII10", "DGS30"
)

# ------------------------------------------------------------------------------
# 2. FRED data
# ------------------------------------------------------------------------------
#
# Never store an API credential in source code.  When no key is configured and
# the processed macro file already exists, reuse only its raw FRED columns. This
# keeps SPF and other locally cached inputs reproducible without a network call.
fred_key <- if (exists("set_fred_key_if_available", mode = "function")) {
  set_fred_key_if_available()
} else {
  Sys.getenv("FRED_API_KEY")
}
use_cached_fred <- !isTRUE(force_download) && !nzchar(fred_key) &&
  file.exists("Data/macro_data.Rda")

if (use_cached_fred) {
  cache_env <- new.env(parent = emptyenv())
  load("Data/macro_data.Rda", envir = cache_env)
  if (!exists("DATA", envir = cache_env, inherits = FALSE)) {
    stop("Data/macro_data.Rda does not contain DATA.", call. = FALSE)
  }
  missing_fred <- setdiff(c("date", list.variables), names(cache_env$DATA))
  if (length(missing_fred) > 0) {
    stop("Cached macro data miss FRED column(s): ",
         paste(missing_fred, collapse = ", "), call. = FALSE)
  }
  DATA <- cache_env$DATA[, c("date", list.variables)]
  DATA <- DATA[DATA$date >= start_date & DATA$date <= end_date, , drop = FALSE]
  message("Using cached raw FRED columns from Data/macro_data.Rda.")
} else {
  fred_list <- lapply(list.variables, get_fred_q,
                      start_date = start_date, end_date = end_date)
  DATA <- Reduce(function(x, y) merge(x, y, by = "date", all = TRUE), fred_list)
}
DATA <- DATA[order(DATA$date), ]

# Output gap (demeaned)
DATA$z <- log(DATA$GDPC1 / DATA$GDPPOT)
DATA$z <- DATA$z - mean(DATA$z, na.rm = TRUE)

# Quarterly inflation and GDP growth
lag_n <- 1
DATA$pi <- c(rep(NA_real_, lag_n),
             log(DATA$CPIAUCSL[(lag_n + 1):nrow(DATA)] /
                   DATA$CPIAUCSL[1:(nrow(DATA) - lag_n)]))

DATA$dy <- c(rep(NA_real_, lag_n),
             log(DATA$GDPC1[(lag_n + 1):nrow(DATA)] /
                   DATA$GDPC1[1:(nrow(DATA) - lag_n)]))

# ------------------------------------------------------------------------------
# 3. Survey of Professional Forecasters (SPF)
# ------------------------------------------------------------------------------

# 10-year GDP growth -----------------------------------------------------------
download_if_needed(
  url      = "https://www.philadelphiafed.org/-/media/frbp/assets/surveys-and-data/survey-of-professional-forecasters/data-files/files/mean_rgdp10_level.xlsx",
  destfile = "Data/SPF/mean_rgdp10_level.xlsx",
  force    = force_download
)

SPF <- read_spf_file("Data/SPF/mean_rgdp10_level.xlsx", na = "#N/A")
SPF.GDP10 <- data.frame(date = SPF$date, RGDP10 = as.numeric(SPF$RGDP10))

# 1-year GDP growth ------------------------------------------------------------
download_if_needed(
  url      = "https://www.philadelphiafed.org/-/media/frbp/assets/surveys-and-data/survey-of-professional-forecasters/data-files/files/mean_rgdp_level.xlsx",
  destfile = "Data/SPF/mean_rgdp_level.xlsx",
  force    = force_download
)

SPF <- read_spf_file("Data/SPF/mean_rgdp_level.xlsx")
SPF.GDP <- data.frame(
  date  = SPF$date,
  RGDP1 = 100 * log(as.numeric(SPF$RGDP6) / as.numeric(SPF$RGDP2))
)

# 1-year CPI -------------------------------------------------------------------
download_if_needed(
  url      = "https://www.philadelphiafed.org/-/media/frbp/assets/surveys-and-data/survey-of-professional-forecasters/data-files/files/mean_cpi_level.xlsx",
  destfile = "Data/SPF/mean_cpi_level.xlsx",
  force    = force_download
)

SPF <- read_spf_file("Data/SPF/mean_cpi_level.xlsx")
SPF.CPI <- data.frame(
  date = SPF$date,
  # Average expected annualized inflation over the next four quarters.
  CPI1 = rowMeans(sapply(SPF[paste0("CPI", 3:6)], as.numeric), na.rm = FALSE)
)

# 10-year CPI ------------------------------------------------------------------
download_if_needed(
  url      = "https://www.philadelphiafed.org/-/media/frbp/assets/surveys-and-data/survey-of-professional-forecasters/data-files/files/mean_cpi10_level.xlsx",
  destfile = "Data/SPF/mean_cpi10_level.xlsx",
  force    = force_download
)

SPF <- read_spf_file("Data/SPF/mean_cpi10_level.xlsx")
SPF.CPI10 <- data.frame(date = SPF$date, CPI10 = as.numeric(SPF$CPI10))

# 1-year TBILL -----------------------------------------------------------------
download_if_needed(
  url      = "https://www.philadelphiafed.org/-/media/frbp/assets/surveys-and-data/survey-of-professional-forecasters/data-files/files/mean_tbill_level.xlsx",
  destfile = "Data/SPF/mean_tbill_level.xlsx",
  force    = force_download
)

SPF <- read_spf_file("Data/SPF/mean_tbill_level.xlsx")
SPF.BILL <- data.frame(
  date = SPF$date,
  # Average expected three-month bill rate over the next four quarters.
  BILL1 = rowMeans(sapply(SPF[paste0("TBILL", 3:6)], as.numeric), na.rm = FALSE)
)

# 10-year TBILL ----------------------------------------------------------------
download_if_needed(
  url      = "https://www.philadelphiafed.org/-/media/frbp/assets/surveys-and-data/survey-of-professional-forecasters/data-files/files/mean_bill10_level.xlsx",
  destfile = "Data/SPF/mean_bill10_level.xlsx",
  force    = force_download
)

SPF <- read_spf_file("Data/SPF/mean_bill10_level.xlsx")
SPF.BILL10 <- data.frame(date = SPF$date, BILL10 = as.numeric(SPF$BILL10))

# ------------------------------------------------------------------------------
# 4. Laubach-Williams estimates
# ------------------------------------------------------------------------------

download_if_needed(
  url      = "https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Laubach_Williams_current_estimates.xlsx",
  destfile = "Data/others/Laubach_Williams_current_estimates.xlsx",
  force    = force_download
)

LW <- readxl::read_xlsx(
  path  = "Data/others/Laubach_Williams_current_estimates.xlsx",
  sheet = "data",
  skip  = 5
)

LW$date <- as.Date(substr(LW$Date, 1, 10))
LW <- LW %>%
  filter(date >= start_date & date <= end_date) %>%
  transmute(date, rstarLW = as.numeric(rstar...8))

# ------------------------------------------------------------------------------
# 5. Nominal yield data from GSW 2006
# ------------------------------------------------------------------------------

download_if_needed(
  url      = "https://www.federalreserve.gov/data/yield-curve-tables/feds200628.csv",
  destfile = "Data/yields/feds200628.csv",
  force    = force_download
)

DAT_GSW_nom <- read_gsw_q(
  path     = "Data/yields/feds200628.csv",
  skip     = 9,
  keep_cols = sprintf("SVENY%02d", 1:30)
)

# ------------------------------------------------------------------------------
# 6. Real yield data from GSW 2008
# ------------------------------------------------------------------------------

download_if_needed(
  url      = "https://www.federalreserve.gov/data/yield-curve-tables/feds200805.csv",
  destfile = "Data/yields/feds200805.csv",
  force    = force_download
)

DAT_GSW_real <- read_gsw_q(
  path      = "Data/yields/feds200805.csv",
  skip      = 18,
  keep_cols = sprintf("TIPSY%02d", 2:20)
)


# ------------------------------------------------------------------------------
# 7. PTR data from Fed data_only_package
# ------------------------------------------------------------------------------

zip_file    <- "Data/others/data_only_package.zip"
extract_dir <- "Data/others"

download_if_needed(
  url      = "https://www.federalreserve.gov/econres/files/data_only_package.zip",
  destfile = zip_file,
  force    = force_download
)

# Inspect zip contents
zip_contents <- unzip(zip_file, list = TRUE)

# Locate HISTDATA file
hist_file <- zip_contents$Name[grep("HISTDATA", zip_contents$Name)]

# Extract it
unzip(zip_file, files = hist_file, exdir = extract_dir)

hist_path <- file.path(extract_dir, hist_file)

# Read CSV-style text file
raw_dat <- readr::read_csv(hist_path, show_col_types = FALSE)

# Keep PTR and convert quarter labels such as 1968Q1 into dates
DAT_PTR <- raw_dat %>%
  dplyr::select(OBS, PTR) %>%
  dplyr::filter(!is.na(PTR), !is.na(OBS)) %>%
  dplyr::mutate(
    qtr  = zoo::as.yearqtr(OBS, format = "%YQ%q"),
    date = as.Date(qtr)
  ) %>%
  dplyr::select(date, PTR) %>%
  dplyr::filter(date >= start_date & date <= end_date)



# ------------------------------------------------------------------------------
# 8. Merge all data frames
# ------------------------------------------------------------------------------

to_merge <- list(
  DATA,
  SPF.GDP10,
  SPF.GDP,
  SPF.CPI10,
  SPF.CPI,
  SPF.BILL10,
  SPF.BILL,
  DAT_GSW_nom,
  DAT_GSW_real,
  DAT_PTR,
  LW
)

DATA <- Reduce(function(x, y) merge(x, y, by = "date", all = TRUE), to_merge)
DATA <- DATA[order(DATA$date), ]

# ------------------------------------------------------------------------------
# 9. Construct additional variables
# ------------------------------------------------------------------------------

DATA$TRP10 <- DATA$THREEFY10 - DATA$BILL10
DATA$IRP10 <- (DATA$THREEFY10 - DATA$TIPSY10) - DATA$CPI10

# ------------------------------------------------------------------------------
# 10. Save
# ------------------------------------------------------------------------------

save(DATA, file = "Data/macro_data.Rda")


# ------------------------------------------------------------------------------
# Prepare dataset for State-Space model (Matrix Y)
# ------------------------------------------------------------------------------

# Inflation:
DATA$inflation <- log(DATA$CPIAUCSL/lag(DATA$CPIAUCSL))

# GDP growth
DATA$dy <- log(DATA$GDPC1/lag(DATA$GDPC1))
# Remove outliers (COVID)
DATA$dy[abs(DATA$dy)>.05] <- NaN

DATA$r <- DATA$DTB3/4/100

DATA$PTR_quarterly <- DATA$PTR/4/100

DATA$CPI1_quarterly  <- DATA$CPI1/4/100
DATA$CPI10_quarterly <- DATA$CPI10/4/100

DATA$RGDP1_quarterly  <- DATA$RGDP1/4/100
DATA$RGDP10_quarterly <- DATA$RGDP10/4/100

DATA$BILL1_quarterly  <- DATA$BILL1/4/100
DATA$BILL10_quarterly <- DATA$BILL10/4/100

names_data <- c("dy","inflation","r",
                "PTR_quarterly",
                "CPI1_quarterly","CPI10_quarterly",
                "RGDP1_quarterly","RGDP10_quarterly",
                "BILL1_quarterly","BILL10_quarterly")
Y <- DATA[,names_data]
vec_dates <- DATA$date

# # ============================
# # ============================
# Y[,"dy"] <- Y[,"dy"] - mean(Y[,"dy"],na.rm=TRUE)
# # ============================
# # ============================

#Y[,"RGDP1_quarterly"] <- NaN
#Y[,"RGDP10_quarterly"] <- NaN

#Y[,"CPI1_quarterly"] <- NaN

#Y[,"BILL1_quarterly"] <- NaN
