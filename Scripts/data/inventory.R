# Inspect cached data products --------------------------------------------------

source("Scripts/config.R")

pipeline_metadata <- function() {
  if (!file.exists(file.path(PROJECT_DIR, "Scripts/data/run_data_pipeline.R"))) {
    return(data.frame())
  }
  
  env <- new.env(parent = globalenv())
  sys.source(file.path(PROJECT_DIR, "Scripts/data/run_data_pipeline.R"), envir = env)
  steps <- env$data_pipeline_steps(include_heavy = TRUE, profile = "all")
  
  rows <- lapply(names(steps), function(step_name) {
    step <- steps[[step_name]]
    data.frame(
      step = step_name,
      file = basename(step$outputs),
      role = paste(step$role, collapse = ", "),
      remote = isTRUE(step$remote),
      heavy = isTRUE(step$heavy),
      note = step$note,
      stringsAsFactors = FALSE
    )
  })
  
  do.call(rbind, rows)
}

inspect_rda <- function(path) {
  env <- new.env(parent = emptyenv())
  objects <- load(path, envir = env)
  
  rows <- lapply(objects, function(object) {
    value <- env[[object]]
    data.frame(
      file = basename(path),
      path = path,
      object = object,
      class = paste(class(value), collapse = "/"),
      nrow = if (is.data.frame(value) || is.matrix(value)) nrow(value) else NA_integer_,
      ncol = if (is.data.frame(value) || is.matrix(value)) ncol(value) else NA_integer_,
      min_date = get_date_range(value)[1],
      max_date = get_date_range(value)[2],
      stringsAsFactors = FALSE
    )
  })
  
  do.call(rbind, rows)
}

get_date_range <- function(value) {
  if (!is.data.frame(value)) {
    return(c(NA_character_, NA_character_))
  }
  
  date_names <- intersect(
    c("date", "DATE", "auction_date", "asOfDate", "record_date", "year"),
    names(value)
  )
  
  if (length(date_names) == 0) {
    return(c(NA_character_, NA_character_))
  }
  
  x <- value[[date_names[1]]]
  if (inherits(x, "yearqtr")) {
    if (!requireNamespace("zoo", quietly = TRUE)) {
      return(as.character(range(x, na.rm = TRUE)))
    }
    x <- zoo::as.Date.yearqtr(x)
  }
  if (inherits(x, "Date")) {
    return(as.character(range(x, na.rm = TRUE)))
  }
  if (inherits(x, "POSIXct") || inherits(x, "POSIXlt")) {
    return(as.character(as.Date(range(x, na.rm = TRUE))))
  }
  if (is.numeric(x) || is.integer(x)) {
    return(as.character(range(x, na.rm = TRUE)))
  }
  
  x_date <- tryCatch(
    suppressWarnings(as.Date(x)),
    error = function(e) rep(as.Date(NA), length(x))
  )
  if (all(is.na(x_date))) {
    return(as.character(range(x, na.rm = TRUE)))
  }
  as.character(range(x_date, na.rm = TRUE))
}

data_inventory <- function(include_processed = TRUE) {
  files <- list.files(DATA_DIR, pattern = "\\.Rda$", full.names = TRUE)
  if (include_processed && dir.exists(PROCESSED_DIR)) {
    files <- c(files, list.files(PROCESSED_DIR, pattern = "\\.Rda$", full.names = TRUE))
  }
  files <- sort(files)
  
  if (length(files) == 0) {
    return(data.frame())
  }
  
  inv <- do.call(rbind, lapply(files, inspect_rda))
  meta <- pipeline_metadata()
  if (nrow(meta) > 0) {
    inv <- merge(inv, meta, by = "file", all.x = TRUE, sort = FALSE)
  }
  inv
}

print_data_inventory <- function(include_processed = TRUE) {
  inv <- data_inventory(include_processed = include_processed)
  cols <- intersect(
    c("file", "object", "class", "nrow", "ncol", "min_date", "max_date", "role", "remote", "heavy"),
    names(inv)
  )
  print(inv[, cols],
        row.names = FALSE)
  invisible(inv)
}
