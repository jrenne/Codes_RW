# Helpers for cached data-building scripts -------------------------------------

ensure_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("Missing required R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

attach_packages <- function(packages) {
  ensure_packages(packages)
  invisible(lapply(packages, library, character.only = TRUE))
}

needs_rebuild <- function(output_files, force = FALSE) {
  force || any(!file.exists(output_files))
}

run_cached_step <- function(name,
                            output_files,
                            build,
                            force = FALSE,
                            use_cache_on_error = TRUE) {
  if (!needs_rebuild(output_files, force = force)) {
    message("[cached] ", name)
    return(invisible(FALSE))
  }
  message("[build]  ", name)
  build_error <- tryCatch(
    {
      build()
      NULL
    },
    error = function(e) e
  )
  
  if (!is.null(build_error)) {
    if (use_cache_on_error && all(file.exists(output_files))) {
      warning(
        "Could not rebuild `", name, "`; keeping existing cached output(s). Error: ",
        conditionMessage(build_error),
        call. = FALSE
      )
      return(invisible(FALSE))
    }
    stop(build_error)
  }
  
  missing_outputs <- output_files[!file.exists(output_files)]
  if (length(missing_outputs) > 0) {
    stop(
      "Step `", name, "` did not create expected output(s): ",
      paste(missing_outputs, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

with_project_dir <- function(expr) {
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(PROJECT_DIR)
  force(expr)
}
