# Exercise the actual checkpoint-resume branch without running estimation.
source("Scripts/model/functions/complete_estimation_functions.R")
expressions <- parse("Scripts/model/runs/complete_model_estimation.R")
branches <- Filter(function(x) startsWith(paste(deparse(x), collapse = " "),
  "if (isTRUE(resume_from_checkpoint))"), as.list(expressions))
stopifnot(length(branches) == 1L)
checkpoint <- tempfile(fileext = ".Rda")
check_resume <- function(sensitivity, experiment) {
  spec_hat <- make_complete_model_default_spec(H = 120L, freq = 4L)
  spec_hat$private[["price_sensitivity"]] <- sensitivity
  save(spec_hat, file = checkpoint)
  env <- new.env()
  env$resume_from_checkpoint <- TRUE; env$output_file <- checkpoint
  env$H <- spec_hat$H; env$freq <- spec_hat$freq
  env$price_sensitivity_run <- experiment; env$estimate <- TRUE
  result <- tryCatch(eval(branches[[1]], env), error = identity)
  list(result = result, env = env)
}
zero <- check_resume(0, FALSE)
stopifnot(!inherits(zero$result, "error"), !zero$env$estimate,
          zero$env$base_spec$private[["price_sensitivity"]] == 0)
blocked <- check_resume(0.1, FALSE)
stopifnot(inherits(blocked$result, "error"),
          grepl("positive-sensitivity checkpoint", conditionMessage(blocked$result)),
          blocked$env$estimate)
extension <- check_resume(0.1, TRUE)
stopifnot(!inherits(extension$result, "error"), !extension$env$estimate,
          extension$env$base_spec$private[["price_sensitivity"]] == 0.1)
unlink(checkpoint)
cat("Paper and extension checkpoint routing checks passed.\n")
