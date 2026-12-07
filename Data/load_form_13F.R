# Backward-compatible wrapper for SEC Form 13F processing.
#
# Raw Form 13F files are intentionally stored outside Codes_RW, in:
#   ../RawData/13F
#
# To recreate missing raw folders from SEC zip files, use:
#   source("Scripts/data/download_form13f.R")
#   download_sec_13f_datasets(c("2023q3_form13f"))

source("Scripts/data/build_form13f_treasury.R")

build_form13f_treasury()
