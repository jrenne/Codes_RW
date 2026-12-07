# Project configuration ---------------------------------------------------------

find_project_dir <- function() {
  if (file.exists("Codes_RW.Rproj")) {
    return(normalizePath(getwd(), mustWork = TRUE))
  }
  if (file.exists("Codes_RW/Codes_RW.Rproj")) {
    return(normalizePath("Codes_RW", mustWork = TRUE))
  }
  stop("Could not locate Codes_RW project root. Run scripts from RW/ or Codes_RW/.")
}

PROJECT_DIR <- find_project_dir()
RW_DIR      <- normalizePath(file.path(PROJECT_DIR, ".."), mustWork = TRUE)

DATA_DIR       <- file.path(PROJECT_DIR, "Data")
PROCESSED_DIR  <- file.path(DATA_DIR, "processed")
RAW_DATA_DIR   <- file.path(RW_DIR, "RawData")
RAW_13F_DIR    <- file.path(RAW_DATA_DIR, "13F")

# Structural maturity horizon used by the active preferred-habitat model.
# The model is quarterly, so 120 buckets span 30 years.
MODEL_H_QUARTERS <- 120L
MODEL_H_YEARS <- MODEL_H_QUARTERS / 4

dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RAW_DATA_DIR, recursive = TRUE, showWarnings = FALSE)

get_fred_key <- function() {
  key <- Sys.getenv("FRED_API_KEY")
  if (!nzchar(key)) {
    key <- getOption("rw.fred_api_key", "")
  }
  if (!nzchar(key)) {
    warning("No FRED API key found. Set Sys.getenv('FRED_API_KEY') or option rw.fred_api_key.")
  }
  key
}

set_fred_key_if_available <- function() {
  key <- get_fred_key()
  if (nzchar(key)) {
    fredr::fredr_set_key(key)
  }
  invisible(key)
}

get_sec_user_agent <- function() {
  ua <- Sys.getenv("SEC_USER_AGENT")
  if (!nzchar(ua)) {
    ua <- getOption("rw.sec_user_agent", "RW preferred-habitat research contact@example.com")
  }
  ua
}
