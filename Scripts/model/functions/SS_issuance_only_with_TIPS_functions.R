# Functions for the state-space debt-profile model with nominal bonds and TIPS -
#
# Role in the complete-model workflow:
#   This file estimates a preliminary government debt-schedule block. The output
#   is meant to initialize/calibrate the Lambda_G loadings and government
#   supply-factor dynamics in the complete preferred-habitat model.
#
#   This preliminary block uses a simplified aging identity for issuance. The
#   complete model uses the article's price-adjusted iota equations, implemented
#   in compute_iota_specs().
#
# This extends SS_issuance_only.R to the government-debt block described in the
# TeX model section:
#
#   x_G,t = (d_t, ell^M_t, ell^pi_t)'
#
# with nominal and TIPS schedules
#
#   s^$_t  = Lambda^$  x_G,t
#   s^pi_t = Lambda^pi x_G,t.
#
# The loading restrictions imposed below match the current TeX notation:
#   sum_h lambda^{pi,pi}_h = 1
#   lambda^{$,pi}_h = -lambda^{pi,pi}_h at every maturity h
#   sum_h lambda^{$,M}_h = 0 and sum_h lambda^{pi,M}_h = 0
#   sum_h lambda^{$,d}_h + sum_h lambda^{pi,d}_h = 1
#
# Issuance is linked to the repayment schedule by the same aging identity as in
# the nominal-only script:
#
#   I^k_{t,h} = s^k_{t,h} - s^k_{t-1,h+1},  k in {$, pi}.
#
# Source from Codes_RW:
#   source("Scripts/model/functions/SS_issuance_only_with_TIPS_functions.R")
#
# Continue from a previous saved run:
#   run_SS_issuance_with_TIPS(start_from = "Results/model/SS_issuance_only_with_TIPS.Rda")
#
# Build the cached profile data first if needed:
#   source("Scripts/data/run_data_pipeline.R")
#   run_data_pipeline(steps = "issuance_schedule_tips")

library(optimx)

Rcpp::sourceCpp("Scripts/model/functions/functions_kalman.cpp")
source("Scripts/figures/functions/functions_charts.R")
source("Scripts/model/functions/government_loading_functions.R")

load_issuance_schedule_with_TIPS <- function(
    file = "Data/Issuances_and_Schedules_with_TIPS.Rda",
    quantity_measure = c("market_value", "promised")) {
  quantity_measure <- match.arg(quantity_measure)
  if (!file.exists(file)) {
    source("Scripts/data/build_issuance_schedule.R")
    build_issuance_schedule_with_TIPS(output_file = file)
  }
  
  env <- new.env(parent = emptyenv())
  load(file, envir = env)

  suffix <- if (quantity_measure == "market_value") {
    "market_value"
  } else {
    "promised"
  }
  required <- paste0(
    c("matrix_Issuances_nominal_", "matrix_Issuances_TIPS_",
      "matrix_Schedule_nominal_", "matrix_Schedule_TIPS_"),
    suffix
  )
  if (!all(vapply(required, exists, logical(1), envir = env,
                  inherits = FALSE))) {
    stop(
      "The cached issuance schedule predates the dual quantity construction. ",
      "Rebuild it with build_issuance_schedule_with_TIPS().",
      call. = FALSE
    )
  }

  list(
    dates = env$dates,
    I_nom = get(required[1], envir = env),
    I_tips = get(required[2], envir = env),
    S_nom = get(required[3], envir = env),
    S_tips = get(required[4], envir = env),
    quantity_measure = quantity_measure
  )
}

moving_average_columns <- function(x, window = 1) {
  if (window <= 1) {
    return(x)
  }
  out <- x
  for (t in seq_len(nrow(x))) {
    first <- max(1, t - window + 1)
    out[t, ] <- colMeans(x[first:t, , drop = FALSE], na.rm = TRUE)
  }
  out
}

make_issuance_groups_with_TIPS <- function(H,
                                           dollar_groups = NULL,
                                           pi_groups = NULL) {
  normalize_groups <- function(groups, prefix) {
    if (is.null(groups)) {
      return(make_issuance_measurement_groups(H, prefix))
    }
    if (is.atomic(groups)) {
      groups <- as.list(groups)
    }
    groups <- lapply(groups, function(h) {
      h <- sort(unique(as.integer(h)))
      h[h >= 1L & h <= H]
    })
    groups <- groups[lengths(groups) > 0]
    group_names <- names(groups)
    if (is.null(group_names)) {
      group_names <- rep("", length(groups))
    }
    auto_names <- vapply(groups, function(h) {
        if (length(h) == 1L) {
          paste0(prefix, "_h", h)
        } else {
          paste0(prefix, "_h", min(h), "_", max(h))
        }
    }, character(1))
    group_names[group_names == ""] <- auto_names[group_names == ""]
    group_names <- ifelse(
      grepl(paste0("^", prefix, "_"), group_names),
      group_names,
      paste0(prefix, "_", group_names)
    )
    names(groups) <- group_names
    
    grouped_h <- sort(unique(unlist(groups, use.names = FALSE)))
    single_h <- setdiff(seq_len(H), grouped_h)
    singletons <- if (length(single_h) == 0L) {
      list()
    } else {
      stats::setNames(as.list(single_h), paste0(prefix, "_h", single_h))
    }
    c(singletons, groups)
  }
  
  list(
    dollar = normalize_groups(dollar_groups, "I_dollar"),
    pi = normalize_groups(pi_groups, "I_pi")
  )
}

make_measurement_matrix_with_TIPS <- function(lambda_nom,
                                              lambda_tips,
                                              issuance_groups = NULL) {
  H <- nrow(lambda_nom)
  if (is.null(issuance_groups)) {
    issuance_groups <- make_issuance_groups_with_TIPS(H)
  }
  if (is.null(issuance_groups$dollar) && !is.null(issuance_groups$nominal)) {
    issuance_groups$dollar <- issuance_groups$nominal
  }
  if (is.null(issuance_groups$pi) && !is.null(issuance_groups$tips)) {
    issuance_groups$pi <- issuance_groups$tips
  }
  
  G_nom_bucket <- matrix(0, H, 6)
  G_tips_bucket <- matrix(0, H, 6)
  
  for (h in 1:(H - 1)) {
    G_nom_bucket[h, ] <- c(lambda_nom[h, ], -lambda_nom[h + 1, ])
    G_tips_bucket[h, ] <- c(lambda_tips[h, ], -lambda_tips[h + 1, ])
  }
  G_nom_bucket[H, ] <- c(lambda_nom[H, ], 0, 0, 0)
  G_tips_bucket[H, ] <- c(lambda_tips[H, ], 0, 0, 0)
  
  sum_group_rows <- function(groups, G_bucket) {
    out <- matrix(0, nrow = length(groups), ncol = ncol(G_bucket))
    for (i in seq_along(groups)) {
      h <- groups[[i]]
      h <- h[h <= nrow(G_bucket)]
      out[i, ] <- colSums(G_bucket[h, , drop = FALSE])
    }
    rownames(out) <- names(groups)
    out
  }
  G_nom <- sum_group_rows(issuance_groups$dollar, G_nom_bucket)
  G_tips <- sum_group_rows(issuance_groups$pi, G_tips_bucket)
  
  G_total_debt <- matrix(c(
    sum(lambda_nom[, "d"]) + sum(lambda_tips[, "d"]),
    sum(lambda_nom[, "M"]) + sum(lambda_tips[, "M"]),
    sum(lambda_nom[, "pi"]) + sum(lambda_tips[, "pi"]),
    0, 0, 0
  ), nrow = 1)
  
  G_tips_debt <- matrix(c(
    sum(lambda_tips[, "d"]),
    sum(lambda_tips[, "M"]),
    sum(lambda_tips[, "pi"]),
    0, 0, 0
  ), nrow = 1)
  
  rbind(G_nom, G_tips, G_total_debt, G_tips_debt)
}

build_SS_issuance_with_TIPS <- function(Y,
                                        lambda_nom,
                                        lambda_tips,
                                        sigma_state,
                                        sigma_meas,
                                        rho_0,
                                        Sigma_0,
                                        issuance_groups = NULL) {
  T_obs <- nrow(Y)
  n_meas <- ncol(Y)
  
  H_mat <- rbind(
    cbind(diag(3), matrix(0, 3, 3)),
    cbind(diag(3), matrix(0, 3, 3))
  )
  
  N <- matrix(0, 6, 3)
  N[1, 1] <- sigma_state["d"]
  N[2, 2] <- sigma_state["M"]
  N[3, 3] <- sigma_state["pi"]
  
  G <- make_measurement_matrix_with_TIPS(
    lambda_nom,
    lambda_tips,
    issuance_groups = issuance_groups
  )
  
  M <- diag(sigma_meas, nrow = n_meas, ncol = n_meas)
  
  list(
    H = H_mat,
    N = N,
    G = G,
    M = M,
    Sigma_0 = Sigma_0,
    rho_0 = matrix(rho_0, ncol = 1),
    mu_t = matrix(0, T_obs, n_meas),
    nu_t = matrix(0, T_obs, 6),
    lambda_nom = lambda_nom,
    lambda_tips = lambda_tips,
    issuance_groups = issuance_groups
  )
}

make_observation_matrix_with_TIPS <- function(profile_data,
                                             issuance_groups = NULL) {
  H <- ncol(profile_data$I_nom)
  if (is.null(issuance_groups)) {
    issuance_groups <- make_issuance_groups_with_TIPS(H)
  }
  if (is.null(issuance_groups$dollar) && !is.null(issuance_groups$nominal)) {
    issuance_groups$dollar <- issuance_groups$nominal
  }
  if (is.null(issuance_groups$pi) && !is.null(issuance_groups$tips)) {
    issuance_groups$pi <- issuance_groups$tips
  }
  sum_group_cols <- function(x, groups) {
    out <- matrix(0, nrow = nrow(x), ncol = length(groups))
    for (i in seq_along(groups)) {
      h <- groups[[i]]
      h <- h[h <= ncol(x)]
      out[, i] <- rowSums(x[, h, drop = FALSE], na.rm = FALSE)
    }
    colnames(out) <- names(groups)
    out
  }
  
  I_nom_obs <- sum_group_cols(profile_data$I_nom, issuance_groups$dollar)
  I_tips_obs <- sum_group_cols(profile_data$I_tips, issuance_groups$pi)
  
  Y <- cbind(
    I_nom_obs,
    I_tips_obs,
    # Sum observed nominal and TIPS blocks jointly.  Elementwise addition
    # would turn an observed nominal cell into NA when the TIPS valuation is
    # unavailable at that maturity.
    d_total_obs = rowSums(cbind(profile_data$S_nom, profile_data$S_tips),
                          na.rm = TRUE),
    d_tips_obs = rowSums(profile_data$S_tips, na.rm = FALSE)
  )
  Y
}

make_measurement_sd_with_TIPS <- function(Y,
                                          H,
                                          issuance_groups = NULL,
                                          issuance_relevance_share = 0.025,
                                          issuance_relative_sd = 0.20,
                                          nominal_min_sd = 5e-5,
                                          tips_min_sd = 1e-4,
                                          nominal_zero_sd = 2.5e-4,
                                          tips_zero_sd = 1e-4,
                                          total_debt_sd = 0.003,
                                          tips_debt_sd = 0.0015) {
  if (is.null(issuance_groups)) {
    issuance_groups <- make_issuance_groups_with_TIPS(H)
  }
  if (is.null(issuance_groups$dollar) && !is.null(issuance_groups$nominal)) {
    issuance_groups$dollar <- issuance_groups$nominal
  }
  if (is.null(issuance_groups$pi) && !is.null(issuance_groups$tips)) {
    issuance_groups$pi <- issuance_groups$tips
  }
  n_dollar <- length(issuance_groups$dollar)
  n_pi <- length(issuance_groups$pi)
  dollar_level <- colMeans(abs(Y[, seq_len(n_dollar), drop = FALSE]), na.rm = TRUE)
  pi_level <- colMeans(abs(Y[, n_dollar + seq_len(n_pi), drop = FALSE]), na.rm = TRUE)
  
  dollar_cutoff <- issuance_relevance_share * max(dollar_level, na.rm = TRUE)
  pi_cutoff <- issuance_relevance_share * max(pi_level, na.rm = TRUE)
  dollar_relevant <- dollar_level >= dollar_cutoff
  pi_relevant <- pi_level >= pi_cutoff
  
  dollar_sd <- ifelse(
    dollar_relevant,
    pmax(issuance_relative_sd * dollar_level, nominal_min_sd),
    nominal_zero_sd
  )
  pi_sd <- ifelse(
    pi_relevant,
    pmax(issuance_relative_sd * pi_level, tips_min_sd),
    tips_zero_sd
  )
  
  out <- c(dollar_sd, pi_sd, total_debt_sd, tips_debt_sd)
  attr(out, "calibration") <- list(
    dollar_relevant = dollar_relevant,
    pi_relevant = pi_relevant,
    dollar_cutoff = dollar_cutoff,
    pi_cutoff = pi_cutoff,
    nominal_relevant = dollar_relevant,
    tips_relevant = pi_relevant,
    nominal_cutoff = dollar_cutoff,
    tips_cutoff = pi_cutoff,
    issuance_relevance_share = issuance_relevance_share,
    issuance_relative_sd = issuance_relative_sd,
    nominal_min_sd = nominal_min_sd,
    tips_min_sd = tips_min_sd,
    nominal_zero_sd = nominal_zero_sd,
    tips_zero_sd = tips_zero_sd,
    total_debt_sd = total_debt_sd,
    tips_debt_sd = tips_debt_sd,
    issuance_groups = issuance_groups
  )
  out
}

pack_theta_with_TIPS <- function(lambda_nom,
                                 lambda_tips,
                                 sigma_state,
                                 lambda_spec = list(mode = "full", H = nrow(lambda_nom))) {
  c(
    pack_lambdas_with_TIPS_mode(lambda_nom, lambda_tips, lambda_spec),
    log(sigma_state)
  )
}

num_lambda_parameters_with_TIPS <- function(H, lambda_spec = NULL) {
  if (is.null(lambda_spec) || lambda_spec$mode == "full") {
    return(6 * H - 5)
  }
  if (lambda_spec$mode == "debt_only") {
    return(length(lambda_spec$nominal_knots))
  }
  3 * (length(lambda_spec$nominal_knots) + length(lambda_spec$tips_knots))
}

unpack_theta_with_TIPS <- function(theta, H, lambda_spec = NULL) {
  n_lambda <- num_lambda_parameters_with_TIPS(H, lambda_spec)
  if (length(theta) != n_lambda + 3) {
    stop("theta has wrong length.", call. = FALSE)
  }
  
  lambdas <- unpack_lambdas_with_TIPS(theta[seq_len(n_lambda)], H, lambda_spec)
  sigma_state <- exp(theta[(n_lambda + 1):(n_lambda + 3)])
  names(sigma_state) <- c("d", "M", "pi")
  
  c(lambdas, list(sigma_state = sigma_state))
}

lambda_penalty_with_TIPS <- function(lambda_nom,
                                     lambda_tips,
                                     penalty = 1e6,
                                     max_abs_loading = 5,
                                     positivity_weight = 1e5) {
  pen <- 0
  all_loadings <- c(lambda_nom, lambda_tips)
  too_large <- abs(all_loadings) > max_abs_loading
  if (any(too_large)) {
    pen <- pen + penalty * sum((abs(all_loadings[too_large]) - max_abs_loading)^2)
  }
  
  # These positivity penalties are soft. The accounting restrictions are exact,
  # while these only discourage economically odd decompositions.
  pen <- pen + positivity_weight * sum(pmin(lambda_nom[, "d"], 0)^2)
  pen <- pen + positivity_weight * sum(pmin(lambda_tips[, "d"], 0)^2)
  pen <- pen + positivity_weight * sum(pmin(lambda_tips[, "pi"], 0)^2)
  pen <- pen + positivity_weight * sum(pmax(lambda_nom[, "pi"], 0)^2)
  
  pen
}

loglik_issuance_with_TIPS <- function(theta,
                                      Y,
                                      H,
                                      sigma_meas,
                                      rho_0,
                                      Sigma_0,
                                      lambda_spec = NULL,
                                      issuance_groups = NULL,
                                      penalty = 1e6) {
  pars <- tryCatch(
    unpack_theta_with_TIPS(theta, H, lambda_spec),
    error = function(e) e
  )
  if (inherits(pars, "error")) {
    return(penalty)
  }
  
  pen <- lambda_penalty_with_TIPS(
    pars$lambda_nom,
    pars$lambda_tips,
    penalty = penalty
  )
  
  if (any(!is.finite(pars$sigma_state)) || any(pars$sigma_state <= 0)) {
    return(penalty + pen)
  }
  
  out <- tryCatch(
    {
      StateSpace <- build_SS_issuance_with_TIPS(
        Y = Y,
        lambda_nom = pars$lambda_nom,
        lambda_tips = pars$lambda_tips,
        sigma_state = pars$sigma_state,
        sigma_meas = sigma_meas,
        rho_0 = rho_0,
        Sigma_0 = Sigma_0,
        issuance_groups = issuance_groups
      )
      KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
      -KF_out$loglik + pen
    },
    error = function(e) penalty + pen
  )
  
  if (!is.finite(out)) {
    return(penalty + pen)
  }
  out
}

estimate_SS_issuance_with_TIPS <- function(theta_init,
                                           Y,
                                           H,
                                           sigma_meas,
                                           rho_0,
                                           Sigma_0,
                                           lambda_spec = NULL,
                                           issuance_groups = NULL,
                                           nb_loops = 4,
                                           methods = c("BFGS", "nlminb"),
                                           maxit = c("BFGS" = 1000,
                                                     "nlminb" = 200),
                                           finite_diff_step = 1e-8,
                                           nlminb_diff_step = finite_diff_step,
                                           accept_only_improvements = TRUE) {
  theta <- theta_init
  optim_history <- list()
  current_value <- loglik_issuance_with_TIPS(
    theta, Y = Y, H = H, sigma_meas = sigma_meas,
    rho_0 = rho_0, Sigma_0 = Sigma_0, lambda_spec = lambda_spec,
    issuance_groups = issuance_groups
  )
  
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
      
      message("Starting ", method, " with maxit = ", method_maxit,
              " and ", length(theta), " free parameters.")
      control <- list(trace = TRUE, maxit = method_maxit, kkt = FALSE)
      if (method %in% c("BFGS", "CG", "L-BFGS-B")) {
        control$ndeps <- rep(finite_diff_step, length(theta))
        control$reltol <- 1e-12
      }
      if (method == "nlminb") {
        control$diff.g <- nlminb_diff_step
        control$x.tol <- 1e-12
        control$rel.tol <- 1e-12
      }
      res.optim <- optimx(
        par = theta,
        fn = loglik_issuance_with_TIPS,
        Y = Y,
        H = H,
        sigma_meas = sigma_meas,
        rho_0 = rho_0,
        Sigma_0 = Sigma_0,
        lambda_spec = lambda_spec,
        issuance_groups = issuance_groups,
        method = method,
        control = control
      )
      
      value <- suppressWarnings(as.numeric(res.optim$value[1]))
      message("--- Log-lik objective (", method, "): ", round(value, 4), " ---")
      theta_candidate <- c(as.matrix(res.optim)[seq_along(theta)])
      if (!accept_only_improvements || is.finite(value) && value <= current_value) {
        theta <- theta_candidate
        current_value <- value
      } else {
        message("Rejected ", method, " result because objective worsened from ",
                round(current_value, 4), " to ", round(value, 4), ".")
      }
      optim_history[[length(optim_history) + 1]] <- res.optim
    }
  }
  
  list(theta = theta, optim_history = optim_history)
}

plot_SS_issuance_with_TIPS <- function(profile_data,
                                       KF_out,
                                       H,
                                       issuance_groups = NULL,
                                       output_file = "Results/figures/model/SS_issuance_only_with_TIPS_fit.pdf") {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 11, height = 8.5)
  on.exit(dev.off(), add = TRUE)
  
  Y <- make_observation_matrix_with_TIPS(
    profile_data,
    issuance_groups = issuance_groups
  )
  fitted <- t(KF_out$Y.fitted)
  dates <- profile_data$dates
  
  plot_cols <- seq_len(ncol(Y))
  panels_per_page <- 12
  pages <- split(plot_cols, ceiling(seq_along(plot_cols) / panels_per_page))
  
  for (page_cols in pages) {
    par(mfrow = c(4, 3), mar = c(3, 3, 2, 1))
    for (j in page_cols) {
      plot(dates, Y[, j], type = "l", main = colnames(Y)[j],
           xlab = "", ylab = "",
           ylim = range(c(Y[, j], fitted[, j]), na.rm = TRUE))
      lines(dates, fitted[, j], col = "red")
    }
  }
  
  invisible(output_file)
}

plot_lambdas_issuance_with_TIPS <- function(lambda_nom,
                                           lambda_tips,
                                           output_file = "Results/figures/model/SS_issuance_only_with_TIPS_lambdas.pdf") {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 11, height = 8)
  on.exit(dev.off(), add = TRUE)
  
  H <- nrow(lambda_nom)
  maturities <- seq_len(H)
  factors <- c("d", "M", "pi")
  titles <- c("Debt factor", "Maturity factor", "TIPS factor")
  
  par(mfrow = c(3, 1), mar = c(3, 4, 2, 1))
  for (j in seq_along(factors)) {
    factor_name <- factors[j]
    y <- c(lambda_nom[, factor_name], lambda_tips[, factor_name])
    plot(maturities, lambda_nom[, factor_name], type = "l", lwd = 2,
         col = "black", xlab = "Maturity bucket", ylab = "Loading",
         ylim = range(y, na.rm = TRUE), main = titles[j])
    lines(maturities, lambda_tips[, factor_name], lwd = 2, col = "red")
    abline(h = 0, col = "gray70", lty = 3)
    legend("topright", legend = c("Nominal", "TIPS"),
           col = c("black", "red"), lwd = 2, bty = "n")
  }
  
  invisible(output_file)
}

plot_time_series_issuance_with_TIPS <- function(result,
                                                output_file = "Results/figures/model/SS_issuance_only_with_TIPS_fit.pdf") {
  out <- plot_SS_issuance_with_TIPS(
    profile_data = result$profile_data,
    KF_out = result$KF_out,
    H = nrow(result$lambda_nom),
    issuance_groups = result$issuance_groups,
    output_file = output_file
  )
  message("Saved time-series diagnostics to: ", out)
  invisible(out)
}

plot_lambdas_from_issuance_with_TIPS <- function(result,
                                                 output_file = "Results/figures/model/SS_issuance_only_with_TIPS_lambdas.pdf") {
  out <- plot_lambdas_issuance_with_TIPS(
    lambda_nom = result$lambda_nom,
    lambda_tips = result$lambda_tips,
    output_file = output_file
  )
  message("Saved lambda plot to: ", out)
  invisible(out)
}

run_SS_issuance_with_TIPS <- function(H = 120L,
                                      estimate = TRUE,
                                      nb_loops = 1,
                                      methods = c("BFGS", "nlminb"),
                                      maxit = c("BFGS" = 1000, "nlminb" = 200),
                                      finite_diff_step = 1e-8,
                                      nlminb_diff_step = finite_diff_step,
                                      lambda_mode = c("full", "piecewise", "debt_only"),
                                      knot_relevance_share = issuance_relevance_share,
                                      nominal_knots = NULL,
                                      tips_knots = NULL,
                                      maturity_curvature_start = 1,
                                      maturity_curvature_bounds = c(0.25, 4),
                                      nominal_issuance_ma = 1,
                                      tips_issuance_ma = 2,
                                      dollar_issuance_groups = NULL,
                                      pi_issuance_groups = NULL,
                                      issuance_relevance_share = 0.025,
                                      issuance_relative_sd = 0.20,
                                      nominal_min_sd = 5e-5,
                                      tips_min_sd = 1e-4,
                                      nominal_zero_sd = 2.5e-4,
                                      tips_zero_sd = 1e-4,
                                      total_debt_sd = 0.003,
                                      tips_debt_sd = 0.0015,
                                      theta_start = NULL,
                                      start_from = NULL,
                                      reuse_start_settings = TRUE,
                                      theta_jitter_sd = 0,
                                      theta_jitter_seed = NULL,
                                      issuance_schedule_file = "Data/Issuances_and_Schedules_with_TIPS.Rda",
                                      output_file = "Results/model/SS_issuance_only_with_TIPS.Rda",
                                      time_series_plot_file = "Results/figures/model/SS_issuance_only_with_TIPS_fit.pdf",
                                      lambda_plot_file = "Results/figures/model/SS_issuance_only_with_TIPS_lambdas.pdf") {
  lambda_mode <- match.arg(lambda_mode)
  start_env <- NULL
  if (!is.null(start_from)) {
    if (!file.exists(start_from)) {
      stop("Cannot find start_from file: ", start_from, call. = FALSE)
    }
    start_env <- new.env(parent = emptyenv())
    load(start_from, envir = start_env)
    
    if (isTRUE(reuse_start_settings)) {
      if (exists("issuance_smoothing", envir = start_env, inherits = FALSE)) {
        saved_smoothing <- get("issuance_smoothing", envir = start_env)
        if ("nominal_issuance_ma" %in% names(saved_smoothing)) {
          nominal_issuance_ma <- saved_smoothing[["nominal_issuance_ma"]]
        }
        if ("tips_issuance_ma" %in% names(saved_smoothing)) {
          tips_issuance_ma <- saved_smoothing[["tips_issuance_ma"]]
        }
        message("Reusing issuance smoothing from: ", start_from)
      }
      if (exists("issuance_groups", envir = start_env, inherits = FALSE)) {
        saved_groups <- get("issuance_groups", envir = start_env)
        dollar_issuance_groups <- if (!is.null(saved_groups$dollar)) {
          saved_groups$dollar
        } else {
          saved_groups$nominal
        }
        pi_issuance_groups <- if (!is.null(saved_groups$pi)) {
          saved_groups$pi
        } else {
          saved_groups$tips
        }
        message("Reusing issuance groups from: ", start_from)
      }
      
      if (exists("measurement_sd_calibration", envir = start_env, inherits = FALSE)) {
        saved_calibration <- get("measurement_sd_calibration", envir = start_env)
        for (setting_name in c(
          "issuance_relevance_share", "issuance_relative_sd",
          "nominal_min_sd", "tips_min_sd", "nominal_zero_sd",
          "tips_zero_sd", "total_debt_sd", "tips_debt_sd"
        )) {
          if (setting_name %in% names(saved_calibration)) {
            assign(setting_name, saved_calibration[[setting_name]])
          }
        }
        message("Reusing measurement-error calibration from: ", start_from)
      }
      
      if (exists("lambda_spec", envir = start_env, inherits = FALSE)) {
        saved_lambda_spec <- get("lambda_spec", envir = start_env)
        lambda_mode <- saved_lambda_spec$mode
        knot_relevance_share <- saved_lambda_spec$knot_relevance_share
        nominal_knots <- saved_lambda_spec$nominal_knots
        tips_knots <- saved_lambda_spec$tips_knots
        if (!is.null(saved_lambda_spec$maturity_curvature)) {
          maturity_curvature_start <- saved_lambda_spec$maturity_curvature
        }
        if (!is.null(saved_lambda_spec$maturity_curvature_bounds)) {
          maturity_curvature_bounds <-
            saved_lambda_spec$maturity_curvature_bounds
        }
        message("Reusing lambda specification from: ", start_from)
      }
    }
  }
  
  profile_data <- load_issuance_schedule_with_TIPS(issuance_schedule_file)
  message("Loaded issuance schedule sample: ",
          as.character(min(profile_data$dates)), " to ",
          as.character(max(profile_data$dates)), ".")
  if (ncol(profile_data$I_nom) < H || ncol(profile_data$I_tips) < H) {
    stop("Cached profile matrices have fewer than H columns.", call. = FALSE)
  }
  profile_data$I_nom <- profile_data$I_nom[, 1:H, drop = FALSE]
  profile_data$I_tips <- profile_data$I_tips[, 1:H, drop = FALSE]
  profile_data$S_nom <- profile_data$S_nom[, 1:H, drop = FALSE]
  profile_data$S_tips <- profile_data$S_tips[, 1:H, drop = FALSE]
  profile_data$I_nom <- moving_average_columns(profile_data$I_nom, nominal_issuance_ma)
  profile_data$I_tips <- moving_average_columns(profile_data$I_tips, tips_issuance_ma)
  issuance_smoothing <- c(
    nominal_issuance_ma = nominal_issuance_ma,
    tips_issuance_ma = tips_issuance_ma
  )
  issuance_groups <- make_issuance_groups_with_TIPS(
    H = H,
    dollar_groups = dollar_issuance_groups,
    pi_groups = pi_issuance_groups
  )
  
  Y <- make_observation_matrix_with_TIPS(
    profile_data,
    issuance_groups = issuance_groups
  )
  init <- make_initial_lambdas_with_TIPS(profile_data, H)
  lambda_nom <- init$lambda_nom
  lambda_tips <- init$lambda_tips
  lambda_spec <- make_lambda_spec_with_TIPS(
    profile_data = profile_data,
    H = H,
    lambda_mode = lambda_mode,
    knot_relevance_share = knot_relevance_share,
    nominal_knots = nominal_knots,
    tips_knots = tips_knots,
    maturity_curvature = maturity_curvature_start,
    maturity_curvature_bounds = maturity_curvature_bounds
  )
  
  sigma_state <- c(d = 0.02, M = 0.01, pi = 0.005)
  sigma_meas <- make_measurement_sd_with_TIPS(
    Y = Y,
    H = H,
    issuance_groups = issuance_groups,
    issuance_relevance_share = issuance_relevance_share,
    issuance_relative_sd = issuance_relative_sd,
    nominal_min_sd = nominal_min_sd,
    tips_min_sd = tips_min_sd,
    nominal_zero_sd = nominal_zero_sd,
    tips_zero_sd = tips_zero_sd,
    total_debt_sd = total_debt_sd,
    tips_debt_sd = tips_debt_sd
  )
  measurement_sd_calibration <- attr(sigma_meas, "calibration")
  
  theta_default <- pack_theta_with_TIPS(lambda_nom, lambda_tips, sigma_state, lambda_spec)
  
  if (!is.null(start_env)) {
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
      stop("theta_start has length ", length(theta_init),
           ", but H = ", H, " requires length ", expected_length,
           " under lambda_mode = `", lambda_spec$mode, "`.", call. = FALSE)
    }
    message("Starting from supplied theta_start.")
  }
  
  theta_base <- theta_init
  if (theta_jitter_sd > 0) {
    if (!is.null(theta_jitter_seed)) {
      set.seed(theta_jitter_seed)
    }
    theta_init <- theta_init + rnorm(length(theta_init), sd = theta_jitter_sd)
    message("Applied N(0, ", signif(theta_jitter_sd, 3),
            "^2) jitter to starting theta.")
  }
  
  start_pars <- unpack_theta_with_TIPS(theta_init, H, lambda_spec)
  model_parameters <- start_pars
  lambda_nom <- model_parameters$lambda_nom
  lambda_tips <- model_parameters$lambda_tips
  sigma_state <- model_parameters$sigma_state
  
  d0 <- Y[1, "d_total_obs"]
  tips0 <- Y[1, "d_tips_obs"]
  rho_0 <- c(
    d0,
    0,
    tips0 - sum(lambda_tips[, "d"]) * d0,
    d0,
    0,
    tips0 - sum(lambda_tips[, "d"]) * d0
  )
  
  StateSpace <- build_SS_issuance_with_TIPS(
    Y = Y,
    lambda_nom = lambda_nom,
    lambda_tips = lambda_tips,
    sigma_state = sigma_state,
    sigma_meas = sigma_meas,
    rho_0 = rho_0,
    Sigma_0 = diag(1, 6),
    issuance_groups = issuance_groups
  )
  KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
  
  theta_hat <- theta_init
  optim_history <- list()
  objective_init <- loglik_issuance_with_TIPS(
    theta_init, Y, H, sigma_meas, rho_0, diag(1, 6),
    lambda_spec = lambda_spec,
    issuance_groups = issuance_groups
  )
  objective_base <- loglik_issuance_with_TIPS(
    theta_base, Y, H, sigma_meas, rho_0, diag(1, 6),
    lambda_spec = lambda_spec,
    issuance_groups = issuance_groups
  )
  
  if (isTRUE(estimate)) {
    est <- estimate_SS_issuance_with_TIPS(
      theta_init = theta_init,
      Y = Y,
      H = H,
      sigma_meas = sigma_meas,
      rho_0 = rho_0,
      Sigma_0 = diag(1, 6),
      lambda_spec = lambda_spec,
      issuance_groups = issuance_groups,
      nb_loops = nb_loops,
      methods = methods,
      maxit = maxit,
      finite_diff_step = finite_diff_step,
      nlminb_diff_step = nlminb_diff_step,
      accept_only_improvements = TRUE
    )
    
    theta_hat <- est$theta
    optim_history <- est$optim_history
    
    model_parameters <- unpack_theta_with_TIPS(theta_hat, H, lambda_spec)
    if (!is.null(model_parameters$maturity_curvature)) {
      lambda_spec$maturity_curvature <- model_parameters$maturity_curvature
    }
    lambda_nom <- model_parameters$lambda_nom
    lambda_tips <- model_parameters$lambda_tips
    sigma_state <- model_parameters$sigma_state
    
    StateSpace <- build_SS_issuance_with_TIPS(
      Y = Y,
      lambda_nom = lambda_nom,
      lambda_tips = lambda_tips,
      sigma_state = sigma_state,
      sigma_meas = sigma_meas,
      rho_0 = rho_0,
      Sigma_0 = diag(1, 6),
      issuance_groups = issuance_groups
    )
    KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
  }
  
  objective_hat <- loglik_issuance_with_TIPS(
    theta_hat, Y, H, sigma_meas, rho_0, diag(1, 6),
    lambda_spec = lambda_spec,
    issuance_groups = issuance_groups
  )
  if (isTRUE(estimate) && objective_hat > objective_base) {
    message("Keeping original starting theta because estimation worsened objective from ",
            round(objective_base, 4), " to ", round(objective_hat, 4), ".")
    theta_hat <- theta_base
    model_parameters <- unpack_theta_with_TIPS(theta_hat, H, lambda_spec)
    if (!is.null(model_parameters$maturity_curvature)) {
      lambda_spec$maturity_curvature <- model_parameters$maturity_curvature
    }
    lambda_nom <- model_parameters$lambda_nom
    lambda_tips <- model_parameters$lambda_tips
    sigma_state <- model_parameters$sigma_state
    StateSpace <- build_SS_issuance_with_TIPS(
      Y = Y,
      lambda_nom = lambda_nom,
      lambda_tips = lambda_tips,
      sigma_state = sigma_state,
      sigma_meas = sigma_meas,
      rho_0 = rho_0,
      Sigma_0 = diag(1, 6),
      issuance_groups = issuance_groups
    )
    KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
    objective_hat <- objective_base
  }
  theta_move <- theta_hat - theta_init
  theta_move_summary <- c(
    max_abs_move = max(abs(theta_move)),
    n_moved_1e8 = sum(abs(theta_move) > 1e-8),
    n_parameters = length(theta_move)
  )
  
  constraints <- check_lambda_constraints(lambda_nom, lambda_tips)
  
  result <- list(
    profile_data = profile_data,
    Y = Y,
    StateSpace = StateSpace,
    KF_out = KF_out,
    model_parameters = model_parameters,
    lambda_nom = lambda_nom,
    lambda_tips = lambda_tips,
    sigma_state = sigma_state,
    sigma_meas = sigma_meas,
    measurement_sd_calibration = measurement_sd_calibration,
    issuance_smoothing = issuance_smoothing,
    issuance_groups = issuance_groups,
    lambda_spec = lambda_spec,
    theta_base = theta_base,
    theta_init = theta_init,
    theta_hat = theta_hat,
    optim_history = optim_history,
    objective_base = objective_base,
    objective_init = objective_init,
    objective_hat = objective_hat,
    theta_move_summary = theta_move_summary,
    constraints = constraints,
    time_series_plot_file = time_series_plot_file,
    lambda_plot_file = lambda_plot_file
  )
  
  if (!is.null(time_series_plot_file)) {
    result$time_series_plot_file <- plot_time_series_issuance_with_TIPS(
      result = result,
      output_file = time_series_plot_file
    )
  }
  if (!is.null(lambda_plot_file)) {
    result$lambda_plot_file <- plot_lambdas_from_issuance_with_TIPS(
      result = result,
      output_file = lambda_plot_file
    )
  }
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  save(
    profile_data, Y, StateSpace, KF_out, model_parameters, lambda_nom, lambda_tips,
    sigma_state, sigma_meas, measurement_sd_calibration, issuance_smoothing,
    issuance_groups, lambda_spec,
    theta_base, theta_init, theta_hat, optim_history, objective_base, objective_init, objective_hat, theta_move_summary,
    constraints,
    time_series_plot_file, lambda_plot_file,
    file = output_file
  )
  
  constraint_targets <- c(
    total_d = 1,
    nominal_M = 0,
    tips_M = 0,
    nominal_pi = -1,
    total_pi = 0,
    tips_pi = 1
  )
  max_constraint_deviation <- max(abs(
    constraints[names(constraint_targets)] - constraint_targets
  ))
  message("Loading restriction max deviation: ",
          signif(max_constraint_deviation, 4),
          " (full vector saved as result$constraints).")
  message("Relevant issuance buckets: dollar ",
          sum(measurement_sd_calibration$dollar_relevant), "/",
          length(issuance_groups$dollar),
          "; pi ", sum(measurement_sd_calibration$pi_relevant), "/",
          length(issuance_groups$pi), ".")
  message("Issuance moving averages: dollar ", nominal_issuance_ma,
          "; pi ", tips_issuance_ma, ".")
  if (lambda_spec$mode == "piecewise") {
    message("Piecewise lambda knots: nominal ",
            paste(lambda_spec$nominal_knots, collapse = ", "),
            "; TIPS ", paste(lambda_spec$tips_knots, collapse = ", "), ".")
  }
  message("Initial objective: ", round(objective_init, 4))
  message("Final objective:   ", round(objective_hat, 4))
  message("Max |theta_hat - theta_init|: ", signif(theta_move_summary["max_abs_move"], 4))
  message("Moved parameters (>1e-8): ", theta_move_summary["n_moved_1e8"], "/", theta_move_summary["n_parameters"])
  message("Saved state-space objects to: ", output_file)
  
  result
}
