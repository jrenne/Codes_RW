# Download SEC Form 13F data sets ---------------------------------------------
#
# Source:
# https://www.sec.gov/data-research/sec-markets-data/form-13f-data-sets
#
# The SEC publishes one zip file per reporting period. Each zip contains files
# such as INFOTABLE.tsv, COVERPAGE.tsv, SUBMISSION.tsv, and metadata.

source("Scripts/config.R")

library(httr2)

SEC_13F_BASE_URL <- "https://www.sec.gov/files/structureddata/data/form-13f-data-sets"

sec_13f_url <- function(dataset_name) {
  paste0(SEC_13F_BASE_URL, "/", dataset_name, ".zip")
}

download_sec_13f_dataset <- function(dataset_name,
                                     raw_dir = RAW_13F_DIR,
                                     force = FALSE,
                                     keep_zip = TRUE,
                                     user_agent = get_sec_user_agent()) {
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  zip_dir <- file.path(raw_dir, "_zips")
  dir.create(zip_dir, recursive = TRUE, showWarnings = FALSE)
  
  out_dir  <- file.path(raw_dir, dataset_name)
  zip_path <- file.path(zip_dir, paste0(dataset_name, ".zip"))
  
  if (dir.exists(out_dir) && !force) {
    message("Already extracted: ", dataset_name)
    return(invisible(out_dir))
  }
  
  if (!file.exists(zip_path) || force) {
    message("Downloading SEC 13F dataset: ", dataset_name)
    req <- request(sec_13f_url(dataset_name)) |>
      req_user_agent(user_agent) |>
      req_retry(max_tries = 3) |>
      req_perform(path = zip_path)
  }
  
  if (dir.exists(out_dir) && force) {
    unlink(out_dir, recursive = TRUE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  unzip(zip_path, exdir = out_dir)
  
  nested <- file.path(out_dir, dataset_name)
  if (dir.exists(nested)) {
    nested_files <- list.files(nested, all.files = TRUE, no.. = TRUE, full.names = TRUE)
    file.copy(nested_files, out_dir, recursive = TRUE, overwrite = TRUE)
    unlink(nested, recursive = TRUE)
  }
  
  if (!keep_zip) {
    unlink(zip_path)
  }
  
  invisible(out_dir)
}

download_sec_13f_datasets <- function(dataset_names,
                                      raw_dir = RAW_13F_DIR,
                                      force = FALSE,
                                      keep_zip = TRUE) {
  lapply(dataset_names, download_sec_13f_dataset,
         raw_dir = raw_dir, force = force, keep_zip = keep_zip)
  invisible(file.path(raw_dir, dataset_names))
}

# Names currently present in RawData/13F. The downloader also accepts any new SEC
# dataset name that follows the SEC zip-file naming convention.
local_sec_13f_datasets <- function(raw_dir = RAW_13F_DIR) {
  if (!dir.exists(raw_dir)) {
    return(character(0))
  }
  dirs <- list.dirs(raw_dir, recursive = FALSE, full.names = FALSE)
  sort(dirs[dirs != "_zips"])
}
