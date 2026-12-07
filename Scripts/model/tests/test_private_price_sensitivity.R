# Run from Codes_RW. Does not write benchmark results.
source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp", showOutput = FALSE)
Rcpp::sourceCpp("Scripts/model/functions/functions_kalman.cpp", showOutput = FALSE)
close <- function(a, b, tol = 1e-8) {
  stopifnot(isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol)))
}
errors <- function(expr) stopifnot(inherits(tryCatch(expr, error = identity), "error"))
fields <- c("A_dollar", "B_dollar", "A_pi", "B_pi", "kappa", "M", "C", "D")

for (H in c(40L, 120L)) {
  spec <- make_complete_model_default_spec(H)
  old <- spec
  old$private$price_sensitivity <- old$private$price_sensitivity_profile <- NULL
  migrated <- complete_spec_add_missing_fields(old)
  stopifnot(migrated$private$price_sensitivity == 0)
  m0 <- make_complete_model_from_spec(migrated)
  m_legacy <- m0; m_legacy$private_price_slopes <- NULL
  z0 <- solve_complete_model(m0, use_eh_only = FALSE, tol = 1e-10, max_iter = 1000)
  zlegacy <- solve_complete_model(m_legacy, use_eh_only = FALSE, tol = 1e-10, max_iter = 1000)
  for (field in fields) close(z0[[field]], zlegacy[[field]], 0)

  spec$private$price_sensitivity <- 0.25
  # Unequal, fixed profiles exercise instrument and maturity ordering.
  profile <- seq_len(2 * H); profile <- profile / sum(profile)
  spec$private$price_sensitivity_profile <- profile
  model <- make_complete_model_from_spec(spec)
  cpp <- solve_ph_bonds_cpp_eigen(model, tol = 1e-10, max_iter = 2000, damping = 0.5, verbose = FALSE)
  ref <- solve_ph_bonds(model, tol = 1e-10, max_iter = 2000, damping = 0.5, verbose = FALSE)
  stopifnot(cpp$converged, ref$converged)
  for (field in fields) close(cpp[[field]], ref[[field]], 1e-9)
  stopifnot(max(abs(cpp$B_dollar - z0$B_dollar)) > 1e-7)
  solved <- solve_complete_model(model, use_eh_only = FALSE, tol = 1e-10,
                                 max_iter = 2000, damping = 0.5)

  # Independently reconstruct actual holdings and verify measurement aggregation.
  w <- as.numeric(solved$Ew) + seq_len(length(model$mu)) * 0.001
  state <- c(w, w)
  expected <- lapply(c("dollar", "pi"), function(instrument) {
    rows <- if (instrument == "dollar") seq_len(H) else H + seq_len(H)
    as.numeric(model[[paste0("mathcalB_", instrument, "_P")]] +
      model[[paste0("mathcalA_", instrument, "_P")]] %*% w) -
      model$private_price_slopes[rows] * as.numeric(
        solved[[paste0("B_", instrument)]] + solved[[paste0("A_", instrument)]] %*% w)
  })
  buckets <- list(S = 1:4, L = 5:H)
  block <- make_private_PH_holdings_measurement(solved, buckets,
    holdings = c(short = "S", long = "L", nom = "dollar", tips = "pi"))
  close(block$mu + block$G %*% state,
        c(sum(expected[[1]][1:4] + expected[[2]][1:4]),
          sum(expected[[1]][5:H] + expected[[2]][5:H]),
          sum(expected[[1]]), sum(expected[[2]])))

  # Risk compensation must use the same actual holdings, not demand intercepts.
  gov <- c(model$mathcalB_dollar_G + model$mathcalA_dollar_G %*% w,
           model$mathcalB_pi_G + model$mathcalA_pi_G %*% w)
  net <- gov - unlist(expected)
  eta <- -model$gamma * t(solved$Theta_star) %*% (as.numeric(solved$kappa) * net)
  close(eta, solved$prices_of_risk$eta0_real + solved$prices_of_risk$eta1_real %*% w)

  # Freeze effective PH coefficients and recover the same equilibrium through
  # the original, price-inelastic solver. This independently checks closure/signs.
  frozen <- model
  actual <- complete_private_PH_coefficients(solved)
  for (instrument in c("dollar", "pi")) {
    for (coefficient in c("A", "B")) {
      frozen[[paste0("mathcal", coefficient, "_", instrument, "_P")]] <-
        actual[[paste0(coefficient, "_", instrument)]]
    }
  }
  frozen$private_price_slopes <- NULL
  check <- solve_ph_bonds_cpp_eigen(frozen, tol = 1e-10, max_iter = 2000, verbose = FALSE)
  stopifnot(check$converged)
  for (field in fields) close(solved[[field]], check[[field]], 1e-7)
  stopifnot(identical(model$mathcalA_dollar_G, m0$mathcalA_dollar_G),
            identical(model$mathcalA_pi_G, m0$mathcalA_pi_G))

  # Tiny damping must not certify a large fixed-point residual as convergence.
  tiny <- solve_ph_bonds_cpp_eigen(model, tol = 1e-8, max_iter = 1,
                                 damping = 1e-12, verbose = FALSE)
  stopifnot(!tiny$converged)
  message("Equilibrium, measurement, and risk tests passed at H=", H)
}

spec <- make_complete_model_default_spec(40)
spec$private$price_sensitivity <- 0.2
blocks <- c("private_price_sensitivity", "private_share")
theta <- pack_theta_complete(spec, blocks)
restored <- update_complete_spec(theta, spec, blocks)
close(restored$private$price_sensitivity, 0.2)
stopifnot(identical(restored$private$price_sensitivity_profile, spec$private$price_sensitivity_profile))
# Shared beta profile: normalization, instrument equality, and shape estimation.
profile <- complete_private_price_profile(spec)
close(sum(profile), 1)
close(profile[1:40], profile[41:80], 0)
all_blocks <- c("private_price_sensitivity", "private_price_shape")
all_theta <- pack_theta_complete(spec, all_blocks)
stopifnot(length(all_theta) == 3)
shaped <- update_complete_spec(all_theta, spec, all_blocks)
close(shaped$private$price_sensitivity_beta, spec$private$price_sensitivity_beta)
changed <- all_theta
changed["log_private_price_theta1"] <- log(3)
changed_spec <- update_complete_spec(changed, spec, all_blocks)
stopifnot(max(abs(complete_private_price_profile(changed_spec) - profile)) > 1e-4)
stopifnot(identical(changed_spec$private$lambda_P_dollar_beta,
                    spec$private$lambda_P_dollar_beta))
# Concentrated profiles are normalized in log space, without underflow.
concentrated <- spec
concentrated$private$price_sensitivity_beta <- c(theta1 = 1000, theta2 = 1000)
stopifnot(all(is.finite(complete_private_price_profile(concentrated))))
close(sum(complete_private_price_profile(concentrated)), 1)
fixed <- spec; fixed$private$price_sensitivity_profile <- rep(1 / 80, 80)
errors(pack_theta_complete(fixed, "private_price_shape"))
spec$private$price_sensitivity <- 0
errors(pack_theta_complete(spec, "private_price_sensitivity"))
spec$private$price_sensitivity <- -1
errors(make_complete_model_from_spec(spec))
spec$private$price_sensitivity <- 0.2
spec$private$price_sensitivity_profile <- rep(1, 80)
errors(make_complete_model_from_spec(spec))
for (slopes in list(-rep(1, 80), rep(NA_real_, 80), 1:79)) {
  m <- make_complete_model_example(40); m$private_price_slopes <- slopes
  errors(solve_ph_bonds(m, verbose = FALSE))
  errors(solve_ph_bonds_cpp_eigen(m, verbose = FALSE))
}

# End-to-end likelihood check with the existing empirical ragged panel when
# available. Read-only: do not update any saved estimates, tables, or figures.
run_file <- "Results/model/complete_model_estimation.Rda"
if (file.exists(run_file)) {
  saved <- new.env(parent = emptyenv()); load(run_file, saved)
  spec <- complete_spec_add_missing_fields(saved$spec_hat)
  spec$private$price_sensitivity <- 0
  zero <- solve_complete_model(make_complete_model_from_spec(spec), use_eh_only = FALSE,
    tol = saved$ph_tol, max_iter = saved$ph_max_iter, damping = saved$ph_damping)
  stopifnot(zero$converged)
  ss0 <- build_SS_complete(saved$inputs$Y, zero,
    saved$inputs$measurement_config, saved$inputs$meas_sd)
  kf0 <- KF_filter_cpp(as.matrix(saved$inputs$Y), ss0)
  # The saved filter may predate the correction to the short-bond reference.
  # Compare both solvers on the same saved inputs under the current equations.
  cpp_solver <- solve_ph_bonds_cpp_eigen
  rm(solve_ph_bonds_cpp_eigen)
  ref <- solve_complete_model(make_complete_model_from_spec(spec), use_eh_only = FALSE,
    tol = saved$ph_tol, max_iter = saved$ph_max_iter, damping = saved$ph_damping,
    # Verify the simultaneous equations at the accelerated solution. Cold
    # iteration is slow when the empirical loading fixed point is nearly flat.
    init = if (isTRUE(spec$log_return_covariance)) zero else NULL)
  solve_ph_bonds_cpp_eigen <- cpp_solver
  stopifnot(ref$converged, is.finite(kf0$loglik))
  ss_ref <- build_SS_complete(saved$inputs$Y, ref,
    saved$inputs$measurement_config, saved$inputs$meas_sd)
  close(ss0$G, ss_ref$G, 1e-7)
  close(ss0$mu_t, ss_ref$mu_t, 1e-7)
  close(kf0$loglik, KF_filter_cpp(as.matrix(saved$inputs$Y), ss_ref)$loglik, 1e-7)
  spec$private$price_sensitivity <- 0.1
  theta <- pack_theta_complete(spec, "private_price_sensitivity")
  args <- list(base_spec = spec, Y = saved$inputs$Y,
               measurement_config = saved$inputs$measurement_config,
               meas_sd = saved$inputs$meas_sd,
               estimate_blocks = "private_price_sensitivity",
               ph_tol = 1e-8, ph_max_iter = 2000, ph_damping = 0.5)
  objective1 <- do.call(loglik_complete_model, c(list(theta = theta), args))
  objective2 <- do.call(loglik_complete_model, c(list(theta = theta + log(2)), args))
  stopifnot(is.finite(objective1), objective1 < 1e12,
            is.finite(objective2), objective2 < 1e12,
            abs(objective1 - objective2) > 1e-5)
  message("Empirical likelihood checks passed; fixed-parameter sensitivity objectives: ",
          signif(objective1, 9), ", ", signif(objective2, 9),
          ". This is not an identification test or re-estimation.")
}
message("All private price-sensitivity checks passed.")
