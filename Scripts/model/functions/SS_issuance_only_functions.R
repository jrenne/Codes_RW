# Functions for the nominal-only state-space issuance model --------------------
#
# The model uses the state (d_t, ell^M_t, d_{t-1}, ell^M_{t-1}) and links
# issuance to the debt schedule through the aging identity
#
#   I_{t,h} = s_{t,h} - s_{t-1,h+1}.
#
# The loading restrictions are imposed by parameterization:
#   sum_h lambda^d_h = 1,
#   sum_h lambda^M_h = 0.

library(optimx)

Rcpp::sourceCpp("Scripts/model/functions/functions_kalman.cpp")

load_nominal_issuance_profile <- function(file = "Data/Issuances_and_Schedules.Rda",
                                          H = 40) {
  env <- new.env(parent = emptyenv())
  load(file, envir = env)
  
  if (!exists("matrix_Issuances", envir = env, inherits = FALSE) ||
      !exists("matrix_Schedule", envir = env, inherits = FALSE)) {
    stop("The profile file must contain `matrix_Issuances` and `matrix_Schedule`.",
         call. = FALSE)
  }
  if (ncol(env$matrix_Issuances) < H || ncol(env$matrix_Schedule) < H) {
    stop("Cached nominal profile matrices have fewer than H columns.",
         call. = FALSE)
  }
  
  I <- env$matrix_Issuances[, seq_len(H), drop = FALSE]
  S <- env$matrix_Schedule[, seq_len(H), drop = FALSE]
  d_obs <- rowSums(S, na.rm = TRUE)
  Y <- cbind(I, d_obs = d_obs)
  colnames(Y) <- c(paste0("I_h", seq_len(H)), "d_obs")
  
  list(I = I, S = S, d_obs = d_obs, Y = Y)
}

make_initial_lambdas_issuance_only <- function(profile_data, H) {
  I <- profile_data$I
  avg_issuance <- colMeans(I, na.rm = TRUE)
  a_hp1 <- avg_issuance[H]
  all_a <- a_hp1
  for (h in (H - 1):1) {
    a_h <- avg_issuance[h] + a_hp1
    all_a <- c(a_h, all_a)
    a_hp1 <- a_h
  }
  
  if (!is.finite(sum(all_a)) || sum(all_a) == 0) {
    all_a <- rep(1 / H, H)
  } else {
    all_a <- all_a / sum(all_a)
  }
  cbind(d = all_a, M = rep(0, H))
}

pack_lambdas_issuance_only <- function(lambda_nom) {
  H <- nrow(lambda_nom)
  c(
    lambda_nom[seq_len(H - 1), "d"],
    lambda_nom[seq_len(H - 1), "M"]
  )
}

pack_theta_issuance_only <- function(lambda_nom, sigma_d, sigma_i, sigma_di) {
  c(
    pack_lambdas_issuance_only(lambda_nom),
    log(sigma_d),
    log(sigma_i),
    log(sigma_di)
  )
}

make_initial_theta_issuance_only <- function(profile_data, H) {
  lambda_nom <- make_initial_lambdas_issuance_only(profile_data, H)
  pack_theta_issuance_only(
    lambda_nom = lambda_nom,
    sigma_d = 0.1,
    sigma_i = 0.01,
    sigma_di = 0.04
  )
}

make_initial_state_issuance <- function(profile_data, H) {
  d0 <- sum(profile_data$S[1, seq_len(H)], na.rm = TRUE)
  c(d0, 0, d0, 0)
}

make_issuance_measurement_sd <- function(Y, H) {
  sd_safe <- function(x, floor = 1e-5) {
    out <- sd(x, na.rm = TRUE)
    if (!is.finite(out) || out < floor) floor else out
  }
  vec_std_iss <- apply(Y[, seq_len(H), drop = FALSE], 2, sd_safe)
  alpha <- 0.0025
  beta <- sqrt(0.1)
  alpha + beta * vec_std_iss
}

build_SS_issuance_only <- function(Y,
                                   lambda_nom,
                                   sigma_i,
                                   sigma_d,
                                   sigma_l,
                                   sigma_di,
                                   rho_0,
                                   Sigma_0,
                                   include_d_obs = TRUE) {
  H_hor <- nrow(lambda_nom)
  lambda_d <- lambda_nom[, "d"]
  lambda_M <- lambda_nom[, "M"]
  
  if (length(sigma_i) == 1) {
    sigma_i <- rep(sigma_i, H_hor)
  }
  if (length(sigma_i) != H_hor) {
    stop("sigma_i must be either a scalar or a vector of length nrow(lambda_nom).",
         call. = FALSE)
  }
  if (length(rho_0) != 4) {
    stop("rho_0 must be a vector of length 4.", call. = FALSE)
  }
  if (!all(dim(Sigma_0) == c(4, 4))) {
    stop("Sigma_0 must be a 4x4 matrix.", call. = FALSE)
  }
  
  T_obs <- nrow(Y)
  
  G_issuance <- matrix(0, nrow = H_hor, ncol = 4)
  for (h in seq_len(H_hor - 1)) {
    G_issuance[h, ] <- c(lambda_d[h], lambda_M[h],
                         -lambda_d[h + 1], -lambda_M[h + 1])
  }
  G_issuance[H_hor, ] <- c(lambda_d[H_hor], lambda_M[H_hor], 0, 0)
  
  if (include_d_obs) {
    G <- rbind(G_issuance, matrix(c(1, 0, 0, 0), nrow = 1))
  } else {
    G <- G_issuance
  }
  
  n_meas <- nrow(G)
  M <- matrix(0, n_meas, n_meas)
  diag(M)[seq_len(H_hor)] <- sigma_i
  if (include_d_obs) {
    M[n_meas, n_meas] <- sigma_di
  }
  
  H_mat <- matrix(c(
    1, 0, 0, 0,
    0, 1, 0, 0,
    1, 0, 0, 0,
    0, 1, 0, 0
  ), nrow = 4, byrow = TRUE)
  
  N <- matrix(0, 4, 2)
  N[1, 1] <- sigma_d
  N[2, 2] <- sigma_l
  
  list(
    H = H_mat,
    N = N,
    G = G,
    M = M,
    Sigma_0 = Sigma_0,
    rho_0 = matrix(rho_0, ncol = 1),
    mu_t = matrix(0, T_obs, n_meas),
    nu_t = matrix(0, T_obs, 4),
    lambda_nom = lambda_nom,
    H_hor = H_hor
  )
}

unpack_theta_issuance_only <- function(theta, H) {
  n_ad <- H - 1
  n_al <- H - 1
  expected_length <- n_ad + n_al + 3
  if (length(theta) != expected_length) {
    stop("theta has wrong length.", call. = FALSE)
  }
  
  lambda_d <- numeric(H)
  lambda_d[seq_len(H - 1)] <- theta[seq_len(n_ad)]
  lambda_d[H] <- 1 - sum(lambda_d[seq_len(H - 1)])
  
  lambda_M <- numeric(H)
  lambda_M[seq_len(H - 1)] <- theta[n_ad + seq_len(n_al)]
  lambda_M[H] <- -sum(lambda_M[seq_len(H - 1)])
  
  list(
    lambda_nom = cbind(d = lambda_d, M = lambda_M),
    sigma_d = exp(theta[n_ad + n_al + 1]),
    sigma_l = 0.01,
    sigma_i = exp(theta[n_ad + n_al + 2]),
    sigma_di = exp(theta[n_ad + n_al + 3])
  )
}

loglik_issuance <- function(theta,
                            Y,
                            H,
                            rho_0,
                            Sigma_0,
                            sigma_i_fixed = NULL,
                            include_d_obs = TRUE,
                            penalty = 1e6) {
  pars <- unpack_theta_issuance_only(theta, H)
  lambda_nom <- pars$lambda_nom
  
  pen <- 0
  if (any(abs(lambda_nom[, "d"]) > 0.5)) {
    bad <- abs(lambda_nom[, "d"]) > 0.5
    pen <- pen + penalty * sum((abs(lambda_nom[bad, "d"]) - 0.5)^2)
  }
  if (any(abs(lambda_nom[, "M"]) > 5)) {
    bad <- abs(lambda_nom[, "M"]) > 5
    pen <- pen + penalty * sum((abs(lambda_nom[bad, "M"]) - 5)^2)
  }
  
  sigma_i <- if (is.null(sigma_i_fixed)) pars$sigma_i else sigma_i_fixed
  
  StateSpace <- build_SS_issuance_only(
    Y = Y,
    lambda_nom = lambda_nom,
    sigma_i = sigma_i,
    sigma_d = pars$sigma_d,
    sigma_l = pars$sigma_l,
    sigma_di = pars$sigma_di,
    rho_0 = rho_0,
    Sigma_0 = Sigma_0,
    include_d_obs = include_d_obs
  )
  
  KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
  -KF_out$loglik + pen
}

estimate_SS_issuance_only <- function(theta_init,
                                      Y,
                                      H,
                                      rho_0,
                                      Sigma_0,
                                      sigma_i_fixed = NULL,
                                      include_d_obs = TRUE,
                                      nb_loops = 5,
                                      methods = c("Nelder-Mead", "nlminb"),
                                      maxit = c("Nelder-Mead" = 10000,
                                                "nlminb" = 100)) {
  theta <- theta_init
  optim_history <- list()
  
  if (nb_loops <= 0) {
    return(list(theta = theta, optim_history = optim_history))
  }
  
  for (i in seq_len(nb_loops)) {
    message("--- Loop ", i, " ---")
    for (method in methods) {
      method_maxit <- if (length(maxit) == 1 && is.null(names(maxit))) {
        maxit
      } else if (method %in% names(maxit)) {
        maxit[[method]]
      } else {
        stop("Missing maxit value for method `", method, "`.", call. = FALSE)
      }
      
      res.optim <- optimx(
        par = theta,
        fn = loglik_issuance,
        Y = Y,
        H = H,
        rho_0 = rho_0,
        Sigma_0 = Sigma_0,
        sigma_i_fixed = sigma_i_fixed,
        include_d_obs = include_d_obs,
        method = method,
        control = list(trace = TRUE, maxit = method_maxit, kkt = FALSE)
      )
      
      value <- suppressWarnings(as.numeric(res.optim$value[1]))
      message("--- Log-lik objective (", method, "): ", round(value, 4), " ---")
      theta <- c(as.matrix(res.optim)[seq_along(theta)])
      optim_history[[length(optim_history) + 1]] <- res.optim
    }
  }
  
  list(theta = theta, optim_history = optim_history)
}

plot_SS_issuance_only <- function(Y,
                                  KF_out,
                                  H,
                                  output_file = "Results/figures/model/SS_issuance_only_fit.pdf") {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 11, height = 8.5)
  on.exit(dev.off(), add = TRUE)
  
  fitted <- t(KF_out$Y.fitted)
  plot_cols <- seq_len(ncol(Y))
  panels_per_page <- 12
  pages <- split(plot_cols, ceiling(seq_along(plot_cols) / panels_per_page))
  
  for (page_cols in pages) {
    par(mfrow = c(4, 3), mar = c(3, 3, 2, 1))
    for (j in page_cols) {
      y_data <- Y[, j]
      y_fit <- fitted[, j]
      main <- if (j <= H) paste0("Nominal h=", j) else "Total debt"
      plot(y_data, type = "l", main = main, xlab = "", ylab = "",
           ylim = range(c(y_data, y_fit), na.rm = TRUE))
      lines(y_fit, col = "red")
    }
  }
  
  invisible(output_file)
}

plot_lambdas_issuance_only <- function(lambda_nom,
                                       output_file = "Results/figures/model/SS_issuance_only_lambdas.pdf") {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 9, height = 4.5)
  on.exit(dev.off(), add = TRUE)
  
  H <- nrow(lambda_nom)
  maturities <- seq_len(H)
  ylim <- range(lambda_nom, na.rm = TRUE)
  
  plot(maturities, lambda_nom[, "d"], type = "l", lwd = 2, col = "black",
       xlab = "Maturity bucket", ylab = "Loading", ylim = ylim,
       main = "Estimated nominal schedule loadings")
  lines(maturities, lambda_nom[, "M"], lwd = 2, col = "red")
  abline(h = 0, col = "gray70", lty = 3)
  legend("topright", legend = c("lambda_d", "lambda_M"), col = c("black", "red"),
         lwd = 2, bty = "n")
  
  invisible(output_file)
}

plot_time_series_issuance_only <- function(result,
                                           output_file = "Results/figures/model/SS_issuance_only_fit.pdf") {
  out <- plot_SS_issuance_only(
    Y = result$Y,
    KF_out = result$KF_out,
    H = nrow(result$lambda_nom),
    output_file = output_file
  )
  message("Saved time-series diagnostics to: ", out)
  invisible(out)
}

plot_lambdas_from_issuance_only <- function(result,
                                            output_file = "Results/figures/model/SS_issuance_only_lambdas.pdf") {
  out <- plot_lambdas_issuance_only(
    lambda_nom = result$lambda_nom,
    output_file = output_file
  )
  message("Saved lambda plot to: ", out)
  invisible(out)
}

run_SS_issuance_only <- function(H = 40,
                                 estimate = TRUE,
                                 nb_loops = 5,
                                 methods = c("Nelder-Mead", "nlminb"),
                                 maxit = c("Nelder-Mead" = 10000,
                                           "nlminb" = 100),
                                 theta_start = NULL,
                                 start_from = NULL,
                                 issuance_schedule_file = "Data/Issuances_and_Schedules.Rda",
                                 output_file = "Results/model/SS_issuance_only.Rda",
                                 time_series_plot_file = "Results/figures/model/SS_issuance_only_fit.pdf",
                                 lambda_plot_file = "Results/figures/model/SS_issuance_only_lambdas.pdf") {
  profile_data <- load_nominal_issuance_profile(issuance_schedule_file, H)
  Y <- profile_data$Y
  rho_0 <- make_initial_state_issuance(profile_data, H)
  Sigma_0 <- diag(1, 4)
  sigma_i_fixed <- make_issuance_measurement_sd(Y, H)
  
  theta_default <- make_initial_theta_issuance_only(profile_data, H)
  
  if (!is.null(start_from)) {
    if (!file.exists(start_from)) {
      stop("Cannot find start_from file: ", start_from, call. = FALSE)
    }
    start_env <- new.env(parent = emptyenv())
    load(start_from, envir = start_env)
    if (!exists("theta_hat", envir = start_env, inherits = FALSE)) {
      stop("The start_from file does not contain `theta_hat`.", call. = FALSE)
    }
    theta_start <- get("theta_hat", envir = start_env)
    message("Starting from saved estimate: ", start_from)
  }
  
  if (is.null(theta_start)) {
    theta_init <- theta_default
    message("Starting from default initial parameters.")
  } else {
    theta_init <- as.numeric(theta_start)
    expected_length <- length(theta_default)
    if (length(theta_init) != expected_length) {
      implied_H <- (length(theta_init) + 1) / 2
      stop("theta_start has length ", length(theta_init),
           ", but H = ", H, " requires length ", expected_length,
           ". The supplied theta implies H = ", implied_H, ".", call. = FALSE)
    }
    message("Starting from supplied theta_start.")
  }
  
  theta_hat <- theta_init
  optim_history <- list()
  objective_init <- loglik_issuance(
    theta_init, Y, H, rho_0, Sigma_0,
    sigma_i_fixed = sigma_i_fixed,
    include_d_obs = TRUE
  )
  
  if (isTRUE(estimate)) {
    est <- estimate_SS_issuance_only(
      theta_init = theta_init,
      Y = Y,
      H = H,
      rho_0 = rho_0,
      Sigma_0 = Sigma_0,
      sigma_i_fixed = sigma_i_fixed,
      include_d_obs = TRUE,
      nb_loops = nb_loops,
      methods = methods,
      maxit = maxit
    )
    theta_hat <- est$theta
    optim_history <- est$optim_history
  }
  
  model_parameters <- unpack_theta_issuance_only(theta_hat, H)
  lambda_nom <- model_parameters$lambda_nom
  StateSpace <- build_SS_issuance_only(
    Y = Y,
    lambda_nom = lambda_nom,
    sigma_i = sigma_i_fixed,
    sigma_d = model_parameters$sigma_d,
    sigma_l = model_parameters$sigma_l,
    sigma_di = model_parameters$sigma_di,
    rho_0 = rho_0,
    Sigma_0 = Sigma_0,
    include_d_obs = TRUE
  )
  KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
  
  objective_hat <- loglik_issuance(
    theta_hat, Y, H, rho_0, Sigma_0,
    sigma_i_fixed = sigma_i_fixed,
    include_d_obs = TRUE
  )
  theta_move <- theta_hat - theta_init
  theta_move_summary <- c(
    max_abs_move = max(abs(theta_move)),
    n_moved_1e8 = sum(abs(theta_move) > 1e-8),
    n_parameters = length(theta_move)
  )
  constraints <- c(
    sum_lambda_d = sum(lambda_nom[, "d"]),
    sum_lambda_M = sum(lambda_nom[, "M"])
  )
  
  result <- list(
    profile_data = profile_data,
    Y = Y,
    StateSpace = StateSpace,
    KF_out = KF_out,
    model_parameters = model_parameters,
    lambda_nom = lambda_nom,
    sigma_i_fixed = sigma_i_fixed,
    theta_init = theta_init,
    theta_hat = theta_hat,
    optim_history = optim_history,
    objective_init = objective_init,
    objective_hat = objective_hat,
    theta_move_summary = theta_move_summary,
    constraints = constraints,
    time_series_plot_file = time_series_plot_file,
    lambda_plot_file = lambda_plot_file
  )
  
  if (!is.null(time_series_plot_file)) {
    result$time_series_plot_file <- plot_time_series_issuance_only(
      result = result,
      output_file = time_series_plot_file
    )
  }
  if (!is.null(lambda_plot_file)) {
    result$lambda_plot_file <- plot_lambdas_from_issuance_only(
      result = result,
      output_file = lambda_plot_file
    )
  }
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  save(
    profile_data, Y, StateSpace, KF_out, model_parameters, lambda_nom,
    sigma_i_fixed,
    theta_init, theta_hat, optim_history, objective_init, objective_hat,
    theta_move_summary, constraints,
    time_series_plot_file, lambda_plot_file,
    file = output_file
  )
  
  print(round(constraints, 8))
  message("Initial objective: ", round(objective_init, 4))
  message("Final objective:   ", round(objective_hat, 4))
  message("Max |theta_hat - theta_init|: ", signif(theta_move_summary["max_abs_move"], 4))
  message("Moved parameters (>1e-8): ", theta_move_summary["n_moved_1e8"], "/", theta_move_summary["n_parameters"])
  message("Saved state-space objects to: ", output_file)
  
  invisible(result)
}
