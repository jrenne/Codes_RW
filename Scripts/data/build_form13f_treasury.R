# Build a compact Treasury-focused data set from SEC Form 13F files -------------

source("Scripts/config.R")

library(data.table)
library(stringr)

read_form13f_quarter <- function(folder) {
  files <- list.files(folder, full.names = TRUE)
  
  infotable_file  <- files[str_detect(toupper(basename(files)), "INFOTABLE")]
  submission_file <- files[str_detect(toupper(basename(files)), "SUBMISSION")]
  cover_file      <- files[str_detect(toupper(basename(files)), "COVERPAGE")]
  
  if (length(infotable_file) == 0 ||
      length(submission_file) == 0 ||
      length(cover_file) == 0) {
    warning("Skipping incomplete Form 13F folder: ", folder)
    return(NULL)
  }
  
  holdings <- fread(infotable_file[1])
  submission <- fread(submission_file[1])
  cover <- fread(cover_file[1])
  
  holdings <- merge(
    holdings,
    submission[, .(ACCESSION_NUMBER, CIK)],
    by = "ACCESSION_NUMBER",
    all.x = TRUE
  )
  
  holdings <- merge(
    holdings,
    cover[, .(ACCESSION_NUMBER, FILINGMANAGER_NAME)],
    by = "ACCESSION_NUMBER",
    all.x = TRUE
  )
  
  holdings[, CUSIP := toupper(CUSIP)]
  holdings[, dataset := basename(folder)]
  
  holdings[
    substr(CUSIP, 1, 4) %in% c("9127", "9128") &
      !str_detect(
        paste(NAMEOFISSUER, TITLEOFCLASS),
        regex("ETF|ETP|FUND|OIL|GAS|FOODS|GROUP|CORP|CLOSED|NATURAL|STOCK|COMMON",
              ignore_case = TRUE)
      ) &
      !toupper(TITLEOFCLASS) %in% c("COM", "CS", "UNIT BEN INT") &
      !str_detect(NAMEOFISSUER, regex("INC", ignore_case = TRUE))
  ]
}

classify_13f_manager <- function(manager_name) {
  fifelse(
    str_detect(manager_name, regex("BANK|NATIONAL ASSOCIATION| N A |TRUST", TRUE)),
    "banking_sector",
    fifelse(
      str_detect(manager_name, regex("PENSION|RETIREMENT|EMPLOYEES RETIREMENT", TRUE)),
      "pension_funds",
      fifelse(
        str_detect(manager_name, regex("SECURITIES|BROKER|DEALER", TRUE)),
        "security_brokers_and_dealers",
        fifelse(
          str_detect(manager_name, regex("HOLDING", TRUE)),
          "holding_companies",
          "other_financial_business"
        )
      )
    )
  )
}

build_form13f_treasury <- function(raw_dir = RAW_13F_DIR,
                                   output_file = file.path(PROCESSED_DIR, "form13f_treasury_by_sector.Rda")) {
  folders <- list.dirs(raw_dir, recursive = FALSE, full.names = TRUE)
  folders <- folders[basename(folders) != "_zips"]
  
  treasury_holdings <- rbindlist(lapply(folders, read_form13f_quarter), fill = TRUE)
  
  if (nrow(treasury_holdings) == 0) {
    stop("No Treasury holdings found in Form 13F folders.")
  }
  
  treasury_holdings[, year := as.integer(str_sub(dataset, 1, 4))]
  treasury_holdings[, value_usd := as.numeric(VALUE)]
  treasury_holdings[year < 2023, value_usd := value_usd * 1000]
  treasury_holdings[, z1_sector := classify_13f_manager(FILINGMANAGER_NAME)]
  
  treasury_by_sector <- treasury_holdings[
    ,
    .(treasury_value_usd = sum(value_usd, na.rm = TRUE)),
    by = .(dataset, z1_sector)
  ]
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  save(treasury_holdings, treasury_by_sector, file = output_file)
  
  invisible(list(
    treasury_holdings = treasury_holdings,
    treasury_by_sector = treasury_by_sector
  ))
}
