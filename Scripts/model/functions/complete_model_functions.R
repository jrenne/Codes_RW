# ==============================================================================
# Complete preferred-habitat model: structural and state-space helpers
#
# These functions assemble the model in the format expected by KF_filter_cpp:
#   H, N, G, M, nu_t, mu_t, rho_0, Sigma_0.
#
# Unit convention:
#   - The model is quarterly.
#   - Rates, inflation, yields, and survey forecasts entering Y must be quarterly
#     decimals. Annualized percentages must therefore be divided by 400 before
#     being passed to the Kalman filter.
#
# Naming convention matching the TeX paper:
#   TeX dollar superscript $  -> R suffix/prefix "dollar"
#   TeX inflation-linked pi   -> R suffix/prefix "pi"
#   d_{P,t}^$                 -> d_P_dollar
#   d_{P,t}^pi                -> d_P_pi
#   Lambda_G^$, Lambda_P^$    -> mathcalA_dollar_*, mathcalB_dollar_*
#   Lambda_G^pi, Lambda_P^pi  -> mathcalA_pi_*, mathcalB_pi_*
# ==============================================================================

source("Scripts/model/functions/functions_matrix.R")

make_complete_state_names <- function(model_solved) {
  n <- length(model_solved$model$mu)
  names_w <- names(model_solved$model$mu)
  if (is.null(names_w)) names_w <- rownames(model_solved$model$Phi)
  if (is.null(names_w)) {
    names_w <- paste0("w", seq_len(n))
  }
  
  list(
    current = names_w,
    lagged = paste0(names_w, "_lag"),
    augmented = c(names_w, paste0(names_w, "_lag"))
  )
}

complete_shock_impact <- function(model) {
  covariance <- model$Sigma
  states <- rownames(covariance)
  ordered <- states
  if (!is.null(model$settings$spec$inflation_trend)) {
    # Identify the common level shock before the inflation gap innovation.
    ordered <- c("L", setdiff(ordered, "L"))
  }
  if (!is.null(model$settings$spec$debt_transition)) {
    # Debt inherits the contemporaneous macro innovations, including growth.
    ordered <- c(setdiff(ordered, "d_G"), "d_G")
  }
  if (identical(ordered, states)) return(t(chol(covariance)))
  impact <- t(chol(covariance[ordered, ordered, drop = FALSE]))
  impact[states, states, drop = FALSE]
}

make_complete_transition <- function(model_solved) {
  mu <- as.numeric(model_solved$model$mu)
  Phi <- model_solved$model$Phi
  Sigma <- model_solved$model$Sigma
  
  n <- length(mu)
  if (!is.matrix(Phi) || any(dim(Phi) != c(n, n))) {
    stop("model_solved$model$Phi must be n x n.", call. = FALSE)
  }
  if (!is.matrix(Sigma) || any(dim(Sigma) != c(n, n))) {
    stop("model_solved$model$Sigma must be n x n.", call. = FALSE)
  }
  
  H_aug <- rbind(
    cbind(Phi, matrix(0, n, n)),
    cbind(diag(n), matrix(0, n, n))
  )
  
  N_w <- complete_shock_impact(model_solved$model)
  N_aug <- rbind(N_w, matrix(0, n, n))
  
  nu_aug <- c(mu, rep(0, n))
  
  names_state <- make_complete_state_names(model_solved)
  rownames(H_aug) <- colnames(H_aug) <- names_state$augmented
  rownames(N_aug) <- names_state$augmented
  names(nu_aug) <- names_state$augmented
  
  list(H = H_aug, N = N_aug, nu = nu_aug)
}

make_complete_initial_distribution <- function(model_solved) {
  mu <- as.numeric(model_solved$model$mu)
  Phi <- model_solved$model$Phi
  Sigma <- model_solved$model$Sigma
  n <- length(mu)

  # The bond solver already computes these moments. Reuse them in the
  # likelihood path; retain the direct calculation for EH-only or standalone
  # model objects that do not carry cached moments.
  if (!is.null(model_solved$Ew) && !is.null(model_solved$Vw)) {
    Ew <- as.numeric(model_solved$Ew)
    Vw <- as.matrix(model_solved$Vw)
  } else {
    Ew <- as.numeric(solve(diag(n) - Phi, mu))
    Vw <- matrix(
      solve(diag(n^2) - kronecker(Phi, Phi), as.vector(Sigma)),
      nrow = n,
      ncol = n
    )
  }
  Vw <- 0.5 * (Vw + t(Vw))
  
  Cov_w_lag <- Phi %*% Vw
  Sigma_0 <- rbind(
    cbind(Vw, Cov_w_lag),
    cbind(t(Cov_w_lag), Vw)
  )
  Sigma_0 <- 0.5 * (Sigma_0 + t(Sigma_0))
  
  rho_0 <- c(Ew, Ew)
  names(rho_0) <- make_complete_state_names(model_solved)$augmented
  
  list(rho_0 = rho_0, Sigma_0 = Sigma_0, Ew = Ew, Vw = Vw)
}

affine_exponential_gaussian_moments <- function(alpha,
                                                A,
                                                beta,
                                                B,
                                                gaussian_mean,
                                                gaussian_covariance) {
  # Joint moments of
  #   Y_i = (alpha_i + A_i X) exp(beta_i + B_i X),
  # for a jointly Gaussian vector X. This is the vector version of the
  # affine-times-exponential-affine lemma in the paper; importantly, the full
  # covariance matrix retains cross terms between components with different
  # exponential loadings.
  A <- as.matrix(A)
  B <- as.matrix(B)
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)
  gaussian_mean <- as.numeric(gaussian_mean)
  gaussian_covariance <- as.matrix(gaussian_covariance)
  m <- nrow(A)
  n <- ncol(A)
  if (nrow(B) != m || ncol(B) != n || length(alpha) != m ||
      length(beta) != m || length(gaussian_mean) != n ||
      any(dim(gaussian_covariance) != c(n, n))) {
    stop("Incompatible dimensions in affine-exponential Gaussian moments.",
         call. = FALSE)
  }
  if (any(!is.finite(c(alpha, A, beta, B, gaussian_mean,
                       gaussian_covariance)))) {
    stop("All affine-exponential Gaussian-moment inputs must be finite.",
         call. = FALSE)
  }
  gaussian_covariance <- 0.5 *
    (gaussian_covariance + t(gaussian_covariance))

  u <- alpha + as.numeric(A %*% gaussian_mean)
  v <- beta + as.numeric(B %*% gaussian_mean)
  C <- A %*% gaussian_covariance %*% t(A)
  D <- A %*% gaussian_covariance %*% t(B)
  E <- B %*% gaussian_covariance %*% t(B)
  diag_D <- diag(D)
  diag_E <- diag(E)
  component_mean <-
    (u + diag_D) * exp(v + 0.5 * diag_E)

  ones <- rep(1, m)
  L <- outer(u + diag_D, ones) + D
  R <- outer(ones, u + diag_D) + t(D)
  exponent <- outer(v, ones) + outer(ones, v) +
    0.5 * (outer(diag_E, ones) + outer(ones, diag_E) + 2 * E)
  second_moment <- (C + L * R) * exp(exponent)
  component_covariance <- second_moment -
    tcrossprod(component_mean)
  component_covariance <- 0.5 *
    (component_covariance + t(component_covariance))

  component_names <- rownames(A)
  if (!is.null(component_names)) {
    names(component_mean) <- component_names
    dimnames(second_moment) <- list(component_names, component_names)
    dimnames(component_covariance) <- list(component_names, component_names)
  }
  list(
    mean = component_mean,
    second_moment = second_moment,
    covariance = component_covariance
  )
}

compute_complete_budget_surplus_moments <- function(model_solved) {
  # The quarterly required primary surplus (as a fraction of GDP) is
  #   repayment_nominal + repayment_ilb - issuance_nominal - issuance_ilb.
  # Both repayments are affine times exponential-affine functions of
  # X_t = (w_t', w_{t-1}')'. Aggregate issuance is affine in the same vector
  # and is included as a third component with a zero exponential loading.
  if (is.null(model_solved$model)) {
    stop("model_solved must contain the solved complete model.", call. = FALSE)
  }
  if (is.null(model_solved$iota_specs)) {
    model_solved <- if (exists("compute_iota_specs_cpp", mode = "function")) {
      compute_iota_specs_cpp(model_solved)
    } else {
      compute_iota_specs(model_solved)
    }
  }
  model <- model_solved$model
  init <- make_complete_initial_distribution(model_solved)
  n <- length(init$Ew)
  n_aug <- 2 * n
  component_names <- c("nominal_repayment", "ilb_repayment",
                       "total_issuance")

  alpha <- c(
    as.numeric(model$mathcalB_dollar_G[1]),
    as.numeric(model$mathcalB_pi_G[1]),
    sum(model_solved$iota_specs$nominal$B_iota_dollar_G) +
      sum(model_solved$iota_specs$ilb$B_iota_pi_G)
  )
  A <- matrix(0, nrow = 3, ncol = n_aug,
              dimnames = list(component_names,
                              make_complete_state_names(model_solved)$augmented))
  A["nominal_repayment", n + seq_len(n)] <-
    model$mathcalA_dollar_G[1, ]
  A["ilb_repayment", n + seq_len(n)] <- model$mathcalA_pi_G[1, ]
  A["total_issuance", seq_len(n)] <-
    colSums(model_solved$iota_specs$nominal$C_iota_dollar_G) +
    colSums(model_solved$iota_specs$ilb$C_iota_pi_G)
  A["total_issuance", n + seq_len(n)] <-
    colSums(model_solved$iota_specs$nominal$D_iota_dollar_G) +
    colSums(model_solved$iota_specs$ilb$D_iota_pi_G)

  beta <- c(
    -as.numeric(model_solved$B_dollar[1]) - model$mu_y0 - model$mu_pi0,
    -as.numeric(model_solved$B_pi[1]) - model$mu_y0,
    0
  )
  B <- matrix(0, nrow = 3, ncol = n_aug,
              dimnames = dimnames(A))
  B["nominal_repayment", seq_len(n)] <-
    -as.numeric(model$mu_y1) - as.numeric(model$mu_pi1)
  B["nominal_repayment", n + seq_len(n)] <-
    -model_solved$A_dollar[1, ]
  B["ilb_repayment", seq_len(n)] <- -as.numeric(model$mu_y1)
  B["ilb_repayment", n + seq_len(n)] <- -model_solved$A_pi[1, ]

  component_moments <- affine_exponential_gaussian_moments(
    alpha = alpha,
    A = A,
    beta = beta,
    B = B,
    gaussian_mean = init$rho_0,
    gaussian_covariance = init$Sigma_0
  )
  surplus_weights <- stats::setNames(c(1, 1, -1), component_names)
  surplus_mean <- sum(surplus_weights * component_moments$mean)
  surplus_variance <- as.numeric(
    t(surplus_weights) %*% component_moments$covariance %*%
      surplus_weights
  )
  if (surplus_variance < 0 && surplus_variance > -1e-12) {
    surplus_variance <- 0
  }
  if (!is.finite(surplus_variance) || surplus_variance < 0) {
    stop("Computed required-primary-surplus variance is invalid.",
         call. = FALSE)
  }

  list(
    mean = surplus_mean,
    variance = surplus_variance,
    sd = sqrt(surplus_variance),
    mean_percent_gdp = 100 * surplus_mean,
    sd_percent_gdp = 100 * sqrt(surplus_variance),
    component_mean = component_moments$mean,
    component_covariance = component_moments$covariance,
    component_second_moment = component_moments$second_moment,
    surplus_weights = surplus_weights,
    cashflow_weights = surplus_weights,
    cashflow_name = "required_primary_surplus",
    coefficients = list(alpha = stats::setNames(alpha, component_names),
                        A = A,
                        beta = stats::setNames(beta, component_names),
                        B = B),
    joint_state_mean = init$rho_0,
    joint_state_covariance = init$Sigma_0,
    history_lags = 0:1,
    units = "quarterly cash flow as a fraction of GDP"
  )
}

make_complete_price_taking_solution <- function(baseline_solved,
                                                strategy_spec,
                                                tolerance = 1e-12) {
  # Apply a counterfactual government debt schedule while retaining the
  # baseline nominal and real bond-price functions. This is the price-taking
  # benchmark for the debt-management exercise: quantities and the issuance
  # needed to implement them change, but the strategy is not allowed to feed
  # back into equilibrium yields.
  if (is.null(baseline_solved$model) || is.null(baseline_solved$A_dollar) ||
      is.null(baseline_solved$A_pi)) {
    stop("baseline_solved must contain a solved complete model.",
         call. = FALSE)
  }
  strategy_model <- make_complete_model_from_spec(strategy_spec)
  baseline_model <- baseline_solved$model
  unchanged_dynamics <-
    max(abs(strategy_model$Phi - baseline_model$Phi)) <= tolerance &&
    max(abs(strategy_model$Sigma - baseline_model$Sigma)) <= tolerance
  if (!isTRUE(unchanged_dynamics)) {
    stop(
      "The price-taking benchmark requires unchanged state dynamics.",
      call. = FALSE
    )
  }

  price_taking <- baseline_solved
  price_taking$model <- strategy_model
  n <- length(strategy_model$mu)
  baseline_mean <- if (!is.null(baseline_solved$Ew)) {
    as.numeric(baseline_solved$Ew)
  } else {
    as.numeric(solve(diag(n) - baseline_model$Phi, baseline_model$mu))
  }
  strategy_mean <- as.numeric(
    solve(diag(n) - strategy_model$Phi, strategy_model$mu)
  )
  mean_shift <- strategy_mean - baseline_mean

  # Government strategy means are state means in the structural model. If the
  # baseline price intercepts were left unchanged, merely recentering a supply
  # state would shift average yields even though the counterfactual is meant to
  # hold their process fixed. Recenter the price intercepts so that B + A w has
  # exactly its baseline unconditional distribution. Its covariance is already
  # unchanged because Phi and Sigma are unchanged.
  price_taking$B_dollar <- baseline_solved$B_dollar -
    baseline_solved$A_dollar %*% mean_shift
  price_taking$B_pi <- baseline_solved$B_pi -
    baseline_solved$A_pi %*% mean_shift
  price_taking$Ew <- strategy_mean
  price_taking$Vw <- if (!is.null(baseline_solved$Vw)) {
    baseline_solved$Vw
  } else {
    make_complete_initial_distribution(list(model = strategy_model))$Vw
  }
  price_taking$iota_specs <- NULL
  if (exists("compute_iota_specs_cpp", mode = "function")) {
    compute_iota_specs_cpp(price_taking)
  } else {
    compute_iota_specs(price_taking)
  }
}

reweight_complete_budget_cashflow_moments <- function(moments,
                                                       weights,
                                                       cashflow_name,
                                                       units) {
  # Reuse a common vector of primitive affine-exponential cash flows for a
  # different accounting aggregate, such as gross debt redemptions.
  weights <- as.numeric(weights)
  if (length(weights) != length(moments$component_mean)) {
    stop("Cash-flow weights do not match the primitive components.",
         call. = FALSE)
  }
  names(weights) <- names(moments$component_mean)
  cashflow_mean <- sum(weights * moments$component_mean)
  cashflow_variance <- as.numeric(
    t(weights) %*% moments$component_covariance %*% weights
  )
  if (cashflow_variance < 0 && cashflow_variance > -1e-12) {
    cashflow_variance <- 0
  }
  if (!is.finite(cashflow_variance) || cashflow_variance < 0) {
    stop("Computed cash-flow variance is invalid.", call. = FALSE)
  }
  moments$mean <- cashflow_mean
  moments$variance <- cashflow_variance
  moments$sd <- sqrt(cashflow_variance)
  moments$mean_percent_gdp <- 100 * cashflow_mean
  moments$sd_percent_gdp <- 100 * sqrt(cashflow_variance)
  moments$surplus_weights <- NULL
  moments$cashflow_weights <- weights
  moments$cashflow_name <- cashflow_name
  moments$units <- units
  moments
}

compute_complete_budget_redemption_moments <- function(model_solved) {
  # Gross nominal and indexed obligations maturing this quarter, before
  # subtracting the proceeds from new issuance.
  surplus_moments <- compute_complete_budget_surplus_moments(model_solved)
  reweight_complete_budget_cashflow_moments(
    moments = surplus_moments,
    weights = c(1, 1, 0),
    cashflow_name = "gross_debt_redemptions",
    units = "quarterly maturing government obligations as a fraction of GDP"
  )
}

compute_complete_budget_surplus_growth_exposure <- function(model_solved,
                                                             periods = 4L) {
  # Exact joint moments of a multi-quarter required-primary-surplus sum and
  # real GDP growth over the same dates. The reported adverse-growth exposure
  # is the linear-projection change in required surplus associated with a
  # one-standard-deviation decline in cumulative real GDP growth.
  periods <- as.integer(periods)
  if (length(periods) != 1L || is.na(periods) || periods < 1L) {
    stop("periods must be one positive integer.", call. = FALSE)
  }
  base <- compute_complete_budget_surplus_moments(model_solved)
  n <- length(model_solved$model$mu)
  history <- make_complete_state_history_distribution(
    model_solved,
    max_history_lag = periods
  )
  primitive_count <- length(base$coefficients$alpha)
  surplus_component_count <- periods * primitive_count
  component_count <- surplus_component_count + 1L
  history_dimension <- length(history$mean)
  component_names <- c(
    unlist(lapply(0:(periods - 1L), function(lag) {
      paste0(names(base$coefficients$alpha), "_lag", lag)
    }), use.names = FALSE),
    "cumulative_real_gdp_growth"
  )

  alpha <- numeric(component_count)
  beta <- numeric(component_count)
  A <- matrix(
    0,
    nrow = component_count,
    ncol = history_dimension,
    dimnames = list(component_names, names(history$mean))
  )
  B <- A
  for (lag in 0:(periods - 1L)) {
    rows <- lag * primitive_count + seq_len(primitive_count)
    current_columns <- lag * n + seq_len(n)
    previous_columns <- (lag + 1L) * n + seq_len(n)
    alpha[rows] <- base$coefficients$alpha
    beta[rows] <- base$coefficients$beta
    A[rows, current_columns] <- base$coefficients$A[, seq_len(n)]
    A[rows, previous_columns] <-
      base$coefficients$A[, n + seq_len(n)]
    B[rows, current_columns] <- base$coefficients$B[, seq_len(n)]
    B[rows, previous_columns] <-
      base$coefficients$B[, n + seq_len(n)]
  }

  growth_row <- component_count
  alpha[growth_row] <- periods * model_solved$model$mu_y0
  for (lag in 0:(periods - 1L)) {
    growth_columns <- lag * n + seq_len(n)
    A[growth_row, growth_columns] <-
      A[growth_row, growth_columns] + model_solved$model$mu_y1
  }
  names(alpha) <- names(beta) <- component_names

  joint_moments <- affine_exponential_gaussian_moments(
    alpha = alpha,
    A = A,
    beta = beta,
    B = B,
    gaussian_mean = history$mean,
    gaussian_covariance = history$covariance
  )
  surplus_weights <- rep(base$cashflow_weights, periods)
  surplus_indices <- seq_len(surplus_component_count)
  surplus_mean <- sum(
    surplus_weights * joint_moments$mean[surplus_indices]
  )
  surplus_variance <- as.numeric(
    t(surplus_weights) %*%
      joint_moments$covariance[surplus_indices, surplus_indices] %*%
      surplus_weights
  )
  growth_mean <- joint_moments$mean[growth_row]
  growth_variance <- joint_moments$covariance[growth_row, growth_row]
  surplus_growth_covariance <- sum(
    surplus_weights *
      joint_moments$covariance[surplus_indices, growth_row]
  )
  if (surplus_variance < 0 && surplus_variance > -1e-12) {
    surplus_variance <- 0
  }
  if (growth_variance < 0 && growth_variance > -1e-12) {
    growth_variance <- 0
  }
  if (!is.finite(surplus_variance) || surplus_variance < 0 ||
      !is.finite(growth_variance) || growth_variance <= 0) {
    stop("Invalid surplus-growth joint variance.", call. = FALSE)
  }
  surplus_sd <- sqrt(surplus_variance)
  growth_sd <- sqrt(growth_variance)
  list(
    periods = periods,
    surplus_mean = surplus_mean,
    surplus_variance = surplus_variance,
    surplus_sd = surplus_sd,
    growth_mean = growth_mean,
    growth_variance = growth_variance,
    growth_sd = growth_sd,
    surplus_growth_covariance = surplus_growth_covariance,
    surplus_growth_correlation =
      surplus_growth_covariance / (surplus_sd * growth_sd),
    adverse_growth_surplus_shift = -surplus_growth_covariance / growth_sd,
    adverse_growth_surplus_shift_percent_gdp =
      -100 * surplus_growth_covariance / growth_sd,
    interpretation = paste(
      "Linear-projection change in the required primary surplus associated",
      "with a one-standard-deviation decline in cumulative real GDP growth."
    )
  )
}

complete_stationary_state_block_covariance <- function(Phi,
                                                        Vw,
                                                        left_lags,
                                                        right_lags) {
  # Covariance between stacks (w_{t-i})_{i in left_lags} and
  # (w_{t-j})_{j in right_lags} for a stationary VAR(1).
  Phi <- as.matrix(Phi)
  Vw <- as.matrix(Vw)
  left_lags <- as.integer(left_lags)
  right_lags <- as.integer(right_lags)
  n <- nrow(Phi)
  max_power <- max(abs(outer(left_lags, right_lags, `-`)))
  powers <- vector("list", max_power + 1L)
  powers[[1L]] <- diag(n)
  if (max_power >= 1L) {
    for (k in seq_len(max_power)) {
      powers[[k + 1L]] <- powers[[k]] %*% Phi
    }
  }
  out <- matrix(0, length(left_lags) * n, length(right_lags) * n)
  for (i in seq_along(left_lags)) {
    rows <- (i - 1L) * n + seq_len(n)
    for (j in seq_along(right_lags)) {
      cols <- (j - 1L) * n + seq_len(n)
      gap <- right_lags[j] - left_lags[i]
      block <- if (gap >= 0L) {
        powers[[gap + 1L]] %*% Vw
      } else {
        t(powers[[-gap + 1L]] %*% Vw)
      }
      out[rows, cols] <- block
    }
  }
  out
}

make_complete_state_history_distribution <- function(model_solved,
                                                       max_history_lag) {
  max_history_lag <- as.integer(max_history_lag)
  if (length(max_history_lag) != 1L || is.na(max_history_lag) ||
      max_history_lag < 0L) {
    stop("max_history_lag must be one nonnegative integer.", call. = FALSE)
  }
  init <- make_complete_initial_distribution(model_solved)
  n <- length(init$Ew)
  lags <- 0:max_history_lag
  state_names <- rownames(model_solved$model$Phi)
  history_names <- unlist(lapply(lags, function(lag) {
    paste0(state_names, "_lag", lag)
  }), use.names = FALSE)
  history_mean <- rep(init$Ew, length(lags))
  names(history_mean) <- history_names
  history_covariance <- complete_stationary_state_block_covariance(
    Phi = model_solved$model$Phi,
    Vw = init$Vw,
    left_lags = lags,
    right_lags = lags
  )
  dimnames(history_covariance) <- list(history_names, history_names)
  list(
    mean = history_mean,
    covariance = history_covariance,
    lags = lags,
    state_dimension = n,
    state_names = state_names
  )
}

affine_exponential_gaussian_cross_covariance <- function(alpha,
                                                         A,
                                                         beta,
                                                         B,
                                                         gaussian_mean,
                                                         gaussian_covariance,
                                                         gaussian_cross_covariance) {
  # Cross covariance of the same affine-times-exponential-affine vector
  # evaluated on Gaussian X and Y with common marginal moments and
  # Cov(X,Y) supplied in gaussian_cross_covariance.
  A <- as.matrix(A)
  B <- as.matrix(B)
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)
  gaussian_mean <- as.numeric(gaussian_mean)
  gaussian_covariance <- as.matrix(gaussian_covariance)
  gaussian_cross_covariance <- as.matrix(gaussian_cross_covariance)
  m <- nrow(A)
  n <- ncol(A)
  if (nrow(B) != m || ncol(B) != n || length(alpha) != m ||
      length(beta) != m || length(gaussian_mean) != n ||
      any(dim(gaussian_covariance) != c(n, n)) ||
      any(dim(gaussian_cross_covariance) != c(n, n))) {
    stop("Incompatible cross-moment dimensions.", call. = FALSE)
  }
  marginal <- affine_exponential_gaussian_moments(
    alpha = alpha,
    A = A,
    beta = beta,
    B = B,
    gaussian_mean = gaussian_mean,
    gaussian_covariance = gaussian_covariance
  )
  u <- alpha + as.numeric(A %*% gaussian_mean)
  v <- beta + as.numeric(B %*% gaussian_mean)
  D <- A %*% gaussian_covariance %*% t(B)
  E <- B %*% gaussian_covariance %*% t(B)
  base_affine <- u + diag(D)
  C_cross <- A %*% gaussian_cross_covariance %*% t(A)
  F <- A %*% gaussian_cross_covariance %*% t(B)
  G <- A %*% t(gaussian_cross_covariance) %*% t(B)
  H_cross <- B %*% gaussian_cross_covariance %*% t(B)
  ones <- rep(1, m)
  L <- outer(base_affine, ones) + F
  R <- outer(ones, base_affine) + t(G)
  exponent <- outer(v, ones) + outer(ones, v) +
    0.5 * (outer(diag(E), ones) + outer(ones, diag(E))) + H_cross
  second_cross <- (C_cross + L * R) * exp(exponent)
  cross_covariance <- second_cross - tcrossprod(marginal$mean)
  component_names <- rownames(A)
  if (!is.null(component_names)) {
    dimnames(cross_covariance) <- list(component_names, component_names)
  }
  cross_covariance
}

make_complete_interest_expense_coefficients <- function(model_solved) {
  # Zero-coupon financing interest recognized when a vintage matures. For an
  # h-quarter nominal vintage issued at t-h, the interest portion is promised
  # repayment minus its original issuance proceeds. For ILBs, the same
  # difference is computed in nominal units and therefore includes cumulative
  # inflation compensation. Each component is affine times exponential-affine
  # in the finite state history (w_t,...,w_{t-H-1}).
  if (is.null(model_solved$model)) {
    stop("model_solved must contain the solved complete model.", call. = FALSE)
  }
  if (is.null(model_solved$iota_specs)) {
    model_solved <- if (exists("compute_iota_specs_cpp", mode = "function")) {
      compute_iota_specs_cpp(model_solved)
    } else {
      compute_iota_specs(model_solved)
    }
  }
  model <- model_solved$model
  H <- model$H
  n <- nrow(model$Phi)
  history <- make_complete_state_history_distribution(model_solved, H + 1L)
  n_history <- length(history$mean)
  terms_per_maturity <- 4L
  m <- terms_per_maturity * H
  component_names <- character(m)
  alpha <- numeric(m)
  beta <- numeric(m)
  weights <- numeric(m)
  A <- matrix(0, m, n_history)
  B <- matrix(0, m, n_history)
  instrument <- character(m)
  term_type <- character(m)
  maturity <- integer(m)
  block <- function(lag) lag * n + seq_len(n)

  nominal_iota <- model_solved$iota_specs$nominal
  ilb_iota <- model_solved$iota_specs$ilb
  nominal_growth_loading <- as.numeric(model$mu_y1 + model$mu_pi1)
  real_growth_loading <- as.numeric(model$mu_y1)
  nominal_growth_intercept <- model$mu_y0 + model$mu_pi0
  real_growth_intercept <- model$mu_y0

  add_iota <- function(row, iota, h) {
    alpha[row] <<- as.numeric(iota$B[h])
    A[row, block(h)] <<- as.numeric(iota$C[h, ])
    A[row, block(h + 1L)] <<- as.numeric(iota$D[h, ])
  }
  # Normalize the C++ and basic-R field names once.
  nominal_iota <- list(
    B = nominal_iota$B_iota_dollar_G,
    C = nominal_iota$C_iota_dollar_G,
    D = nominal_iota$D_iota_dollar_G
  )
  ilb_iota <- list(
    B = ilb_iota$B_iota_pi_G,
    C = ilb_iota$C_iota_pi_G,
    D = ilb_iota$D_iota_pi_G
  )

  row <- 0L
  for (h in seq_len(H)) {
    row <- row + 1L
    component_names[row] <- paste0("nominal_repayment_h", h)
    instrument[row] <- "nominal"
    term_type[row] <- "repayment"
    maturity[row] <- h
    weights[row] <- 1
    add_iota(row, nominal_iota, h)
    beta[row] <- -h * nominal_growth_intercept -
      as.numeric(model_solved$B_dollar[h])
    for (lag in 0:(h - 1L)) {
      B[row, block(lag)] <- B[row, block(lag)] - nominal_growth_loading
    }
    B[row, block(h)] <- B[row, block(h)] -
      as.numeric(model_solved$A_dollar[h, ])

    row <- row + 1L
    component_names[row] <- paste0("nominal_original_proceeds_h", h)
    instrument[row] <- "nominal"
    term_type[row] <- "original_proceeds"
    maturity[row] <- h
    weights[row] <- -1
    add_iota(row, nominal_iota, h)
    beta[row] <- -h * nominal_growth_intercept
    for (lag in 0:(h - 1L)) {
      B[row, block(lag)] <- B[row, block(lag)] - nominal_growth_loading
    }

    row <- row + 1L
    component_names[row] <- paste0("ilb_indexed_repayment_h", h)
    instrument[row] <- "ilb"
    term_type[row] <- "repayment"
    maturity[row] <- h
    weights[row] <- 1
    add_iota(row, ilb_iota, h)
    beta[row] <- -h * real_growth_intercept -
      as.numeric(model_solved$B_pi[h])
    for (lag in 0:(h - 1L)) {
      B[row, block(lag)] <- B[row, block(lag)] - real_growth_loading
    }
    B[row, block(h)] <- B[row, block(h)] -
      as.numeric(model_solved$A_pi[h, ])

    row <- row + 1L
    component_names[row] <- paste0("ilb_original_proceeds_h", h)
    instrument[row] <- "ilb"
    term_type[row] <- "original_proceeds"
    maturity[row] <- h
    weights[row] <- -1
    add_iota(row, ilb_iota, h)
    beta[row] <- -h * nominal_growth_intercept
    for (lag in 0:(h - 1L)) {
      B[row, block(lag)] <- B[row, block(lag)] - nominal_growth_loading
    }
  }
  rownames(A) <- rownames(B) <- component_names
  names(alpha) <- names(beta) <- names(weights) <- component_names
  list(
    alpha = alpha,
    A = A,
    beta = beta,
    B = B,
    weights = weights,
    component_table = data.frame(
      component = component_names,
      instrument = instrument,
      term_type = term_type,
      maturity_quarters = maturity,
      weight = weights,
      stringsAsFactors = FALSE
    ),
    history = history
  )
}

compute_complete_budget_interest_expense_moments <- function(model_solved) {
  coefficients <- make_complete_interest_expense_coefficients(model_solved)
  component_moments <- affine_exponential_gaussian_moments(
    alpha = coefficients$alpha,
    A = coefficients$A,
    beta = coefficients$beta,
    B = coefficients$B,
    gaussian_mean = coefficients$history$mean,
    gaussian_covariance = coefficients$history$covariance
  )
  weights <- coefficients$weights
  interest_mean <- sum(weights * component_moments$mean)
  interest_variance <- as.numeric(
    t(weights) %*% component_moments$covariance %*% weights
  )
  if (interest_variance < 0 && interest_variance > -1e-12) {
    interest_variance <- 0
  }
  if (!is.finite(interest_variance) || interest_variance < 0) {
    stop("Computed maturity-interest variance is invalid.", call. = FALSE)
  }
  list(
    mean = interest_mean,
    variance = interest_variance,
    sd = sqrt(interest_variance),
    mean_percent_gdp = 100 * interest_mean,
    sd_percent_gdp = 100 * sqrt(interest_variance),
    component_mean = component_moments$mean,
    component_covariance = component_moments$covariance,
    component_second_moment = component_moments$second_moment,
    cashflow_weights = weights,
    cashflow_name = "interest_expense_at_maturity",
    coefficients = coefficients[c("alpha", "A", "beta", "B")],
    component_table = coefficients$component_table,
    joint_state_mean = coefficients$history$mean,
    joint_state_covariance = coefficients$history$covariance,
    history_lags = coefficients$history$lags,
    units = paste(
      "quarterly zero-coupon financing interest recognized at maturity",
      "as a fraction of GDP; ILB cost includes cumulative inflation"
    )
  )
}

compute_complete_affine_exponential_autocorrelation <- function(
    model_solved,
    moments,
    max_lag = 20L) {
  # Exact stationary autocovariances for a weighted sum of
  # affine-times-exponential-affine components in a finite state history.
  max_lag <- as.integer(max_lag)
  if (length(max_lag) != 1L || is.na(max_lag) || max_lag < 0L) {
    stop("max_lag must be one nonnegative integer.", call. = FALSE)
  }
  coefficients <- moments$coefficients
  weights <- moments$cashflow_weights
  history_lags <- moments$history_lags
  Vw <- make_complete_initial_distribution(model_solved)$Vw
  autocovariance <- numeric(max_lag + 1L)
  autocovariance[1] <- moments$variance
  component_cross_covariance <- vector("list", max_lag + 1L)
  component_cross_covariance[[1]] <- moments$component_covariance
  if (max_lag >= 1L) {
    for (lag in seq_len(max_lag)) {
      history_cross_covariance <- complete_stationary_state_block_covariance(
        Phi = model_solved$model$Phi,
        Vw = Vw,
        left_lags = history_lags,
        right_lags = lag + history_lags
      )
      cross_covariance <- affine_exponential_gaussian_cross_covariance(
        alpha = coefficients$alpha,
        A = coefficients$A,
        beta = coefficients$beta,
        B = coefficients$B,
        gaussian_mean = moments$joint_state_mean,
        gaussian_covariance = moments$joint_state_covariance,
        gaussian_cross_covariance = history_cross_covariance
      )
      component_cross_covariance[[lag + 1L]] <- cross_covariance
      autocovariance[lag + 1L] <- as.numeric(
        t(weights) %*% cross_covariance %*% weights
      )
    }
  }
  names(component_cross_covariance) <- paste0("lag_", 0:max_lag)
  list(
    autocorrelation_table = data.frame(
      lag = 0:max_lag,
      autocovariance = autocovariance,
      autocorrelation = autocovariance / autocovariance[1],
      row.names = NULL
    ),
    component_cross_covariance = component_cross_covariance,
    quarterly_moments = moments,
    cashflow_name = moments$cashflow_name
  )
}

compute_complete_budget_surplus_autocorrelation <- function(model_solved,
                                                             max_lag = 20L) {
  compute_complete_affine_exponential_autocorrelation(
    model_solved = model_solved,
    moments = compute_complete_budget_surplus_moments(model_solved),
    max_lag = max_lag
  )
}

compute_complete_budget_redemption_autocorrelation <- function(
    model_solved,
    max_lag = 20L) {
  compute_complete_affine_exponential_autocorrelation(
    model_solved = model_solved,
    moments = compute_complete_budget_redemption_moments(model_solved),
    max_lag = max_lag
  )
}

compute_complete_budget_interest_expense_autocorrelation <- function(
    model_solved,
    max_lag = 20L) {
  compute_complete_affine_exponential_autocorrelation(
    model_solved = model_solved,
    moments = compute_complete_budget_interest_expense_moments(model_solved),
    max_lag = max_lag
  )
}

aggregate_complete_budget_cashflow_moments <- function(autocorrelation_result,
                                                        periods = 4L) {
  # Moments of the sum of `periods` consecutive quarterly cash-flow ratios:
  # Var(sum s_t) = q gamma(0) + 2 sum_{k=1}^{q-1} (q-k) gamma(k).
  periods <- as.integer(periods)
  if (length(periods) != 1L || is.na(periods) || periods < 1L) {
    stop("periods must be one positive integer.", call. = FALSE)
  }
  table <- autocorrelation_result$autocorrelation_table
  if (max(table$lag) < periods - 1L) {
    stop("The autocorrelation result must include lags through periods - 1.",
         call. = FALSE)
  }
  gamma <- table$autocovariance[match(0:(periods - 1L), table$lag)]
  aggregate_variance <- periods * gamma[1]
  if (periods > 1L) {
    aggregate_variance <- aggregate_variance +
      2 * sum((periods - seq_len(periods - 1L)) * gamma[-1])
  }
  quarterly_mean <- autocorrelation_result$quarterly_moments$mean
  list(
    periods = periods,
    mean = periods * quarterly_mean,
    variance = aggregate_variance,
    sd = sqrt(aggregate_variance),
    mean_percent_gdp = 100 * periods * quarterly_mean,
    sd_percent_gdp = 100 * sqrt(aggregate_variance)
  )
}

decompose_complete_budget_interest_expense_moments <- function(
    autocorrelation_result,
    periods = 4L) {
  # Decompose a multi-quarter interest-expense sum into nominal and ILB
  # components. The covariance matrix of the component sums is
  #   q C(0) + sum_{k=1}^{q-1} (q-k) [C(k) + C(k)'],
  # where C(k) contains cross-covariances between the primitive
  # affine-times-exponential-affine cash-flow terms at dates t and t+k.
  periods <- as.integer(periods)
  if (length(periods) != 1L || is.na(periods) || periods < 1L) {
    stop("periods must be one positive integer.", call. = FALSE)
  }
  moments <- autocorrelation_result$quarterly_moments
  component_table <- moments$component_table
  cross_covariance <- autocorrelation_result$component_cross_covariance
  if (length(cross_covariance) < periods) {
    stop("The autocorrelation result must include lags through periods - 1.",
         call. = FALSE)
  }
  required_instruments <- c("nominal", "ilb")
  if (is.null(component_table$instrument) ||
      !all(required_instruments %in% component_table$instrument)) {
    stop("Interest-expense components must identify nominal and ILB terms.",
         call. = FALSE)
  }

  aggregate_component_covariance <- periods * cross_covariance[[1L]]
  if (periods > 1L) {
    for (lag in seq_len(periods - 1L)) {
      lag_covariance <- cross_covariance[[lag + 1L]]
      aggregate_component_covariance <- aggregate_component_covariance +
        (periods - lag) * (lag_covariance + t(lag_covariance))
    }
  }

  group_weights <- vapply(required_instruments, function(instrument_name) {
    moments$cashflow_weights *
      as.numeric(component_table$instrument == instrument_name)
  }, numeric(length(moments$cashflow_weights)))
  colnames(group_weights) <- required_instruments
  group_mean <- periods * as.numeric(
    t(group_weights) %*% moments$component_mean
  )
  group_covariance <- t(group_weights) %*%
    aggregate_component_covariance %*% group_weights
  group_covariance <- (group_covariance + t(group_covariance)) / 2
  group_variance <- pmax(diag(group_covariance), 0)
  total_weights <- rowSums(group_weights)
  total_mean <- sum(group_mean)
  total_variance <- as.numeric(
    t(total_weights) %*% aggregate_component_covariance %*% total_weights
  )
  if (total_variance < 0 && total_variance > -1e-12) {
    total_variance <- 0
  }
  if (!is.finite(total_variance) || total_variance < 0) {
    stop("Computed aggregate interest-expense variance is invalid.",
         call. = FALSE)
  }
  covariance_nominal_ilb <- group_covariance["nominal", "ilb"]
  correlation_nominal_ilb <- if (all(group_variance > 0)) {
    covariance_nominal_ilb / sqrt(prod(group_variance))
  } else {
    NA_real_
  }
  variance_contribution <- c(
    nominal = group_variance["nominal"] + covariance_nominal_ilb,
    ilb = group_variance["ilb"] + covariance_nominal_ilb
  )

  instrument_table <- data.frame(
    instrument = c(required_instruments, "total"),
    mean = c(group_mean, total_mean),
    variance = c(group_variance, total_variance),
    sd = sqrt(c(group_variance, total_variance)),
    mean_percent_gdp = 100 * c(group_mean, total_mean),
    sd_percent_gdp = 100 * sqrt(c(group_variance, total_variance)),
    variance_contribution = c(variance_contribution, total_variance),
    variance_contribution_share = if (total_variance > 0) {
      c(variance_contribution / total_variance, 1)
    } else {
      c(NA_real_, NA_real_, NA_real_)
    },
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  list(
    periods = periods,
    instrument_table = instrument_table,
    instrument_covariance = group_covariance,
    covariance_nominal_ilb = covariance_nominal_ilb,
    correlation_nominal_ilb = correlation_nominal_ilb,
    aggregate_component_covariance = aggregate_component_covariance
  )
}

aggregate_complete_budget_surplus_moments <- function(autocorrelation_result,
                                                       periods = 4L) {
  # Backward-compatible name retained for the required-primary-surplus code.
  aggregate_complete_budget_cashflow_moments(
    autocorrelation_result,
    periods = periods
  )
}

make_empty_measurement_block <- function(n_state) {
  list(
    names = character(0),
    mu = numeric(0),
    G = matrix(0, nrow = 0, ncol = n_state),
    sd = numeric(0)
  )
}

# Structural model fields describe demand at given prices. All observable
# holdings and net-risk calculations use these effective equilibrium loadings.
complete_private_PH_coefficients <- function(model_solved) {
  model <- model_solved$model
  H <- model$H
  slopes <- model$private_price_slopes
  if (is.null(slopes)) slopes <- rep(0, 2 * H)
  if (length(slopes) != 2 * H || any(!is.finite(slopes)) || any(slopes < 0)) {
    stop("private_price_slopes must contain 2H finite nonnegative entries.")
  }
  out <- list()
  for (instrument in c("dollar", "pi")) {
    rows <- if (instrument == "dollar") seq_len(H) else H + seq_len(H)
    A <- model[[paste0("mathcalA_", instrument, "_P")]]
    B <- model[[paste0("mathcalB_", instrument, "_P")]]
    if (any(slopes[rows] > 0)) {
      A <- A - sweep(model_solved[[paste0("A_", instrument)]], 1, slopes[rows], `*`)
      B <- B - matrix(slopes[rows] * as.numeric(model_solved[[paste0("B_", instrument)]]), H, 1)
    }
    out[[paste0("A_", instrument)]] <- A
    out[[paste0("B_", instrument)]] <- B
  }
  out
}

add_complete_prices_of_risk <- function(model_solved) {
  # The covariance-based SDF is first expressed in the arbitrageurs' units.
  # Convert its innovation loading to nominal and fully real units.
  model <- model_solved$model
  Sigma <- model$Sigma
  inflation_deflation <- inflation_deflation_weight(model)
  inflation_loading <- tcrossprod(rep(1, nrow(model_solved$Theta)),
                                  as.numeric(model$mu_pi1))
  Theta_adjusted <- model_solved$Theta - inflation_deflation * inflation_loading
  kappa <- as.numeric(model_solved$kappa)
  
  private <- complete_private_PH_coefficients(model_solved)
  net_B <- rbind(
    model$mathcalB_dollar_G - private$B_dollar,
    model$mathcalB_pi_G - private$B_pi
  )
  net_A <- rbind(
    model$mathcalA_dollar_G - private$A_dollar,
    model$mathcalA_pi_G - private$A_pi
  )
  
  eta0_adjusted <- -model$gamma * crossprod(Theta_adjusted, kappa * net_B)
  eta1_real <- -model$gamma * crossprod(Theta_adjusted, kappa * net_A)
  eta0_nominal <- eta0_adjusted - inflation_deflation * model$mu_pi1
  eta0_real <- eta0_adjusted + (1 - inflation_deflation) * model$mu_pi1
  eta1_nominal <- eta1_real
  
  rownames(eta0_real) <- rownames(Sigma)
  rownames(eta1_real) <- rownames(Sigma)
  rownames(eta0_nominal) <- rownames(Sigma)
  rownames(eta1_nominal) <- rownames(Sigma)
  colnames(eta1_real) <- rownames(Sigma)
  colnames(eta1_nominal) <- rownames(Sigma)
  
  model_solved$Theta_star <- model_solved$Theta - inflation_loading
  model_solved$Theta_adjusted <- Theta_adjusted
  model_solved$prices_of_risk <- list(
    eta0 = eta0_nominal,
    eta1 = eta1_nominal,
    eta0_nominal = eta0_nominal,
    eta1_nominal = eta1_nominal,
    eta0_real = eta0_real,
    eta1_real = eta1_real,
    kappa = kappa
  )
  
  model_solved
}

make_beta_maturity_profile <- function(H, theta1, theta2) {
  if (theta1 <= 0 || theta2 <= 0) {
    stop("Beta-profile parameters must be strictly positive.", call. = FALSE)
  }
  x <- seq_len(H) / (H + 1)
  profile <- x^(theta1 - 1) * (1 - x)^(theta2 - 1)
  profile / sum(profile)
}

normalize_complete_positive <- function(x) {
  x <- pmax(as.numeric(x), 0)
  x / sum(x)
}

make_zero_sum_tilt <- function(shape) {
  h <- seq_along(shape)
  tilt <- shape * (h - sum(h * shape))
  tilt / sum(abs(tilt))
}

complete_spec_add_missing_private_dynamics <- function(spec) {
  if (is.null(spec$private$kappa)) {
    spec$private$kappa <- c(dollar = 0, pi = 0)
  }
  if (is.null(spec$private$xi_pi)) {
    spec$private$xi_pi <- 0
  }
  # Retired private-demand experiments: macro-dependent total demand and a
  # yield-slope-dependent demand tilt. This is unrelated to the current
  # government maturity factor's estimated cross-sectional curvature.
  spec$private$macro_demand <- NULL
  spec$private$slope_tilt <- NULL
  spec
}

complete_spec_add_missing_government_macro <- function(spec) {
  gov_names <- c("d", "M", "pi")
  if (is.null(spec$gov$macro_r)) {
    spec$gov$macro_r <- stats::setNames(rep(0, length(gov_names)), gov_names)
  } else if (is.null(names(spec$gov$macro_r))) {
    names(spec$gov$macro_r) <- gov_names[seq_along(spec$gov$macro_r)]
  }
  if (is.null(spec$gov$macro_pi)) {
    spec$gov$macro_pi <- stats::setNames(rep(0, length(gov_names)), gov_names)
  } else if (is.null(names(spec$gov$macro_pi))) {
    names(spec$gov$macro_pi) <- gov_names[seq_along(spec$gov$macro_pi)]
  }
  spec$gov$macro_r <- spec$gov$macro_r[gov_names]
  spec$gov$macro_pi <- spec$gov$macro_pi[gov_names]
  # Retired experiment: an additional slope loading in debt dynamics.
  spec$gov$macro_S <- NULL
  spec
}

# Joint normalization sum(diag(Upsilon_P)) = price_sensitivity.
# The factor 1/2 imposes a common response profile for the two instruments.
complete_private_price_profile <- function(spec) {
  if (!is.null(spec$private$price_sensitivity_profile)) {
    return(spec$private$price_sensitivity_profile)
  }
  shape <- spec$private$price_sensitivity_beta
  x <- seq_len(spec$H) / (spec$H + 1)
  log_profile <- (shape[["theta1"]] - 1) * log(x) +
    (shape[["theta2"]] - 1) * log1p(-x)
  # Log-space normalization remains well behaved for concentrated beta shapes.
  profile <- exp(log_profile - max(log_profile))
  profile <- profile / sum(profile)
  rep(profile / 2, 2)
}

complete_spec_add_missing_fields <- function(spec) {
  spec <- complete_spec_add_missing_private_dynamics(spec)
  spec$inflation_deflation <- inflation_deflation_weight(spec)
  if (!is.null(spec$gdp_growth$rho)) {
    growth <- spec$gdp_growth
    if (length(growth$intercept) != 1L || !is.finite(growth$intercept) ||
        length(growth$rho) != 1L || !is.finite(growth$rho) || abs(growth$rho) >= 1 ||
        !is.numeric(growth$beta) || anyDuplicated(names(growth$beta)) ||
        !setequal(names(growth$beta), c("L", "S", "pi")) ||
        any(!is.finite(growth$beta))) {
      stop("GDP growth requires a finite intercept, a stationary AR coefficient and L, S, pi loadings.",
           call. = FALSE)
    }
    spec$state_names <- union(spec$state_names, "g")
  }
  # Upsilon_P has its own beta shape, shared by nominal and indexed bonds.
  # A supplied 2H profile overrides the beta shape (fixed-profile experiments).
  if (is.null(spec$private[["price_sensitivity"]])) spec$private[["price_sensitivity"]] <- 0
  if (is.null(spec$private$price_sensitivity_beta)) {
    spec$private$price_sensitivity_beta <- c(theta1 = 1.2, theta2 = 3)
  }
  shape <- spec$private$price_sensitivity_beta
  if (!is.numeric(shape) || length(shape) != 2 ||
      !all(c("theta1", "theta2") %in% names(shape)) ||
      any(!is.finite(shape)) || any(shape <= 0)) {
    stop("private$price_sensitivity_beta requires positive finite theta1 and theta2.")
  }
  scale <- spec$private[["price_sensitivity"]]
  profile <- complete_private_price_profile(spec)
  if (!is.numeric(scale) || length(scale) != 1L || !is.finite(scale) || scale < 0) {
    stop("private$price_sensitivity must be a finite nonnegative scalar.")
  }
  if (!is.numeric(profile) || length(profile) != 2 * spec$H ||
      any(!is.finite(profile)) || any(profile < 0) || abs(sum(profile) - 1) > 1e-10) {
    stop("private$price_sensitivity_profile must have 2H nonnegative finite entries summing to one.")
  }

  spec <- complete_spec_add_missing_government_macro(spec)
  if (is.null(spec$macro$gamma_L)) {
    # Preserve the old restriction exactly when loading legacy estimates.
    spec$macro$gamma_L <- 1 - spec$macro$phi_pi
  }
  if (!is.null(spec$inflation_trend)) {
    trend <- spec$inflation_trend
    if (!is.numeric(trend$lambda) || length(trend$lambda) != 1L ||
        !is.finite(trend$lambda) || !is.numeric(trend$rho_z) ||
        length(trend$rho_z) != 1L || !is.finite(trend$rho_z) || abs(trend$rho_z) >= 1) {
      stop("The inflation trend requires a finite loading and a stationary gap.",
           call. = FALSE)
    }
  }
  if (is.null(spec$private$lambda_P_pi_fixed)) {
    H <- spec$H
    # Neutral migration/default for specifications predating the fixed-profile
    # baseline. Empirical runs replace this with the observed average TIPS
    # schedule in update_complete_spec_from_prelim_issuance().
    h <- seq_len(H)
    spec$private$lambda_P_pi_fixed <-
      normalize_complete_positive(exp(-0.5 * ((h - 22) / 7)^2))
  }
  # Remove the retired, weakly identified private-ILB beta parameterization.
  spec$private$lambda_P_pi_beta <- NULL
  if (!is.null(spec$gov$lambda_spec) &&
      identical(spec$gov$lambda_spec$mode, "debt_only")) {
    if (is.null(spec$gov$lambda_spec$maturity_curvature)) {
      # Specifications saved before the one-curvature parameterization migrate
      # to the nested linear tilt, kappa_M = 1.
      spec$gov$lambda_spec$maturity_curvature <- 1
    }
    if (is.null(spec$gov$lambda_spec$maturity_curvature_bounds)) {
      spec$gov$lambda_spec$maturity_curvature_bounds <- c(0.25, 4)
    }
    # Migrate saved debt-only specifications to the scale/indexation
    # decomposition used in the paper. Do this only once: unconditional-mean
    # counterfactuals deliberately move bar_ell_G_M or bar_ell_G_pi while
    # holding these loading matrices fixed.
    loading_parameterization <-
      spec$gov$lambda_spec$loading_parameterization
    needs_scale_indexation_migration <-
      !identical(loading_parameterization, "scale_maturity_indexation")
    if (needs_scale_indexation_migration &&
        !is.null(spec$gov$lambda_nom) && !is.null(spec$gov$lambda_tips)) {
      tips_profile <- spec$gov$lambda_spec$tips_profile
      if (is.null(tips_profile)) {
        tips_profile <- spec$gov$lambda_tips[, "pi"]
      }
      tips_profile <- normalize_complete_positive(tips_profile)
      if (is.null(spec$gov$lambda_spec$tips_share)) {
        old_bar_d <- spec$gov$bar[["d"]]
        old_bar_pi <- spec$gov$bar[["pi"]]
        inferred_share <- if (is.finite(old_bar_d) && old_bar_d > 0 &&
                              is.finite(old_bar_pi) && old_bar_pi > 0) {
          old_bar_pi / old_bar_d
        } else {
          sum(spec$gov$lambda_tips[, "d"])
        }
        spec$gov$lambda_spec$tips_share <-
          pmin(pmax(inferred_share, 0), 1)
      }
      nominal_profile <- normalize_complete_positive(spec$gov$lambda_nom[, "d"])
      tips_share <- spec$gov$lambda_spec$tips_share
      spec$gov$lambda_nom[, "d"] <- (1 - tips_share) * nominal_profile
      spec$gov$lambda_tips[, "d"] <- tips_share * tips_profile
      spec$gov$lambda_nom[, "pi"] <- -tips_profile
      spec$gov$lambda_tips[, "pi"] <- tips_profile
      spec$gov$bar[["pi"]] <- 0
    }
    spec$gov$lambda_spec$loading_parameterization <-
      "scale_maturity_indexation"
  }
  spec
}

load_complete_model_result <- function(
    model_file = "Results/model/complete_best_model.Rda",
    fallback_model_file = "Results/model/complete_model_estimation.Rda") {
  candidate_files <- unique(c(model_file, fallback_model_file))
  candidate_files <- candidate_files[!is.na(candidate_files) &
                                       nzchar(candidate_files)]
  existing_files <- candidate_files[file.exists(candidate_files)]
  if (!length(existing_files)) {
    stop("Could not find an estimated complete-model file. Tried: ",
         paste(candidate_files, collapse = ", "), call. = FALSE)
  }

  selected_file <- existing_files[[1L]]
  result_environment <- new.env(parent = emptyenv())
  load(selected_file, envir = result_environment)

  if (exists("spec_best", envir = result_environment, inherits = FALSE)) {
    spec_name <- "spec_best"
    objective_name <- "objective_best"
  } else if (exists("spec_hat", envir = result_environment,
                    inherits = FALSE)) {
    spec_name <- "spec_hat"
    objective_name <- "objective_hat"
  } else {
    stop("No spec_best or spec_hat object found in ", selected_file,
         call. = FALSE)
  }

  objective <- if (exists(objective_name, envir = result_environment,
                          inherits = FALSE)) {
    get(objective_name, envir = result_environment)
  } else {
    NA_real_
  }

  list(
    model_file = selected_file,
    spec = complete_spec_add_missing_fields(
      get(spec_name, envir = result_environment)
    ),
    objective = objective,
    environment = result_environment
  )
}

make_complete_model_default_spec <- function(H = 120L, freq = 4) {
  state_names <- c(
    "L", "S", "C", "pi",
    "d_G", "ell_G_M", "ell_G_pi",
    "d_P_dollar", "d_P_pi"
  )

  list(
    H = H,
    freq = freq,
    state_names = state_names,
    pi_bar_ann = 0.02,
    real_rate_bar_ann = 0.01,
    macro = list(
      phi_L = 0.97,
      phi_S = 0.70,
      phi_C = 0.60,
      phi_SC = 0.05,
      phi_pi = 0.60,
      gamma_L = 0.40,
      gamma_S = 0.05,
      gamma_C = -0.02
    ),
    gdp_growth = list(
      mu_y0 = 0.005,
      mu_y1 = c(L = 0, S = 0, C = 0, pi = 0)
    ),
    gov = list(
      rho = c(d = 0.97, M = 0.90, pi = 0.90),
      bar = c(d = 0.68, M = 0, pi = 0),
      macro_r = c(d = 0, M = 0, pi = 0),
      macro_pi = c(d = 0, M = 0, pi = 0)
    ),
    private = list(
      share = 2 / 3,
      rho = c(dollar = 0.95, pi = 0.95),
      kappa = c(dollar = 0.00, pi = 0.00),
      xi_pi = 0.00,
      price_sensitivity = 0,
      price_sensitivity_beta = c(theta1 = 1.2, theta2 = 3),
      price_sensitivity_profile = NULL,
      lambda_P_dollar_beta = c(theta1 = 1.2, theta2 = 3.0),
      # Placeholder fixed profile for standalone examples. Empirical runs
      # replace it with the average observed TIPS maturity distribution.
      lambda_P_pi_fixed = normalize_complete_positive(
        exp(-0.5 * ((seq_len(H) - 22) / 7)^2)
      )
    ),
    state_sd = c(
      L = 0.0010,
      S = 0.0010,
      C = 0.0010,
      pi = 0.0010,
      d_G = 0.0050,
      ell_G_M = 0.0030,
      ell_G_pi = 0.0030,
      d_P_dollar = 0.0040,
      d_P_pi = 0.0040
    ),
    gamma = 5,
    inflation_deflation = 1
  )
}

complete_government_indexation_offset <- function(spec) {
  offset <- spec$gov$indexation_offset
  if (is.null(offset)) return(numeric(spec$H))
  if (!is.numeric(offset) || length(offset) != spec$H || any(!is.finite(offset))) {
    stop("The government indexation offset must contain one finite value per maturity.")
  }
  as.numeric(offset)
}

complete_government_supply_intercepts <- function(spec) {
  indexation <- complete_government_indexation_offset(spec)
  maturity <- spec$gov$maturity_offset
  if (is.null(maturity)) maturity <- list(nominal = numeric(spec$H),
                                          ilb = numeric(spec$H))
  valid <- vapply(maturity[c("nominal", "ilb")], function(x) {
    is.numeric(x) && length(x) == spec$H && all(is.finite(x)) &&
      abs(sum(x)) <= 1e-10
  }, logical(1))
  if (!all(valid)) {
    stop("Government maturity offsets must be finite and sum to zero for each instrument.")
  }
  list(nominal = maturity$nominal - indexation,
       ilb = maturity$ilb + indexation)
}

make_complete_model_from_spec <- function(spec) {
  spec <- complete_spec_add_missing_fields(spec)
  H <- spec$H
  freq <- spec$freq
  state_names <- spec$state_names
  n <- length(state_names)

  pi_bar <- spec$pi_bar_ann / freq
  real_rate_bar <- spec$real_rate_bar_ann / freq
  delta_0 <- pi_bar + real_rate_bar

  macro <- spec$macro
  gov <- spec$gov
  private <- spec$private

  h <- seq_len(H)
  if (!is.null(spec$gov$lambda_nom) || !is.null(spec$gov$lambda_tips)) {
    if (is.null(spec$gov$lambda_nom) || is.null(spec$gov$lambda_tips)) {
      stop("Provide both spec$gov$lambda_nom and spec$gov$lambda_tips, or neither.",
           call. = FALSE)
    }
    lambda_nom_G <- as.matrix(spec$gov$lambda_nom)
    lambda_tips_G <- as.matrix(spec$gov$lambda_tips)
    if (any(dim(lambda_nom_G) != c(H, 3)) || any(dim(lambda_tips_G) != c(H, 3))) {
      stop("Government loading matrices must be H x 3.", call. = FALSE)
    }
    required_loading_cols <- c("d", "M", "pi")
    if (!all(required_loading_cols %in% colnames(lambda_nom_G)) ||
        !all(required_loading_cols %in% colnames(lambda_tips_G))) {
      stop("Government loading matrices must have columns d, M, and pi.",
           call. = FALSE)
    }
    lambda_nom_G <- lambda_nom_G[, required_loading_cols, drop = FALSE]
    lambda_tips_G <- lambda_tips_G[, required_loading_cols, drop = FALSE]
  } else {
    shape_dollar <- normalize_complete_positive(exp(-0.04 * (h - 1)))
    shape_pi <- normalize_complete_positive(exp(-0.5 * ((h - 22) / 7)^2))
    tilt_dollar <- make_zero_sum_tilt(shape_dollar)
    tilt_pi <- make_zero_sum_tilt(shape_pi)

    lambda_nom_G <- cbind(
      d = 0.85 * shape_dollar,
      M = tilt_dollar,
      pi = -shape_pi
    )
    lambda_tips_G <- cbind(
      d = 0.15 * shape_pi,
      M = tilt_pi,
      pi = shape_pi
    )
  }

  rho_G_d <- gov$rho[["d"]]
  rho_G_M <- gov$rho[["M"]]
  rho_G_pi <- gov$rho[["pi"]]
  psi_G_r <- gov$macro_r[c("d", "M", "pi")]
  psi_G_pi <- gov$macro_pi[c("d", "M", "pi")]
  rho_P_dollar <- private$rho[["dollar"]]
  rho_P_pi <- private$rho[["pi"]]
  kappa_P_dollar <- private$kappa[["dollar"]]
  kappa_P_pi <- private$kappa[["pi"]]
  xi_P <- private$xi_pi

  bar_d_G <- gov$bar[["d"]]
  bar_ell_G_M <- gov$bar[["M"]]
  bar_ell_G_pi <- gov$bar[["pi"]]
  gov_bar <- c(d = bar_d_G, M = bar_ell_G_M, pi = bar_ell_G_pi)
  supply_intercepts <- complete_government_supply_intercepts(spec)
  bar_s_G_dollar <- sum(lambda_nom_G %*% gov_bar + supply_intercepts$nominal)
  bar_s_G_pi <- sum(lambda_tips_G %*% gov_bar + supply_intercepts$ilb)
  bar_d_P_dollar <- private$share * bar_s_G_dollar
  bar_d_P_pi <- private$share * bar_s_G_pi

  Phi <- matrix(0, n, n, dimnames = list(state_names, state_names))
  mu <- rep(0, n)
  names(mu) <- state_names
  
  Phi["L", "L"] <- macro$phi_L
  Phi["S", "S"] <- macro$phi_S
  Phi["S", "C"] <- macro$phi_SC
  Phi["C", "C"] <- macro$phi_C
  trend <- spec$inflation_trend
  if (is.null(trend)) {
    Phi["pi", "L"] <- macro$gamma_L
    Phi["pi", "S"] <- macro$gamma_S
    Phi["pi", "C"] <- macro$gamma_C
    Phi["pi", "pi"] <- macro$phi_pi
  } else {
    # Express the gap AR(1) in the existing state coordinates (L, pi).
    Phi["pi", "L"] <- trend$lambda * (macro$phi_L - trend$rho_z)
    Phi["pi", "pi"] <- trend$rho_z
  }
  
  Phi["d_G", "d_G"] <- rho_G_d
  Phi["d_G", "L"] <- Phi["d_G", "L"] + psi_G_r[["d"]]
  Phi["d_G", "S"] <- Phi["d_G", "S"] + psi_G_r[["d"]]
  Phi["d_G", "pi"] <- Phi["d_G", "pi"] + psi_G_pi[["d"]]
  Phi["ell_G_M", "ell_G_M"] <- rho_G_M
  Phi["ell_G_M", "L"] <- Phi["ell_G_M", "L"] + psi_G_r[["M"]]
  Phi["ell_G_M", "S"] <- Phi["ell_G_M", "S"] + psi_G_r[["M"]]
  Phi["ell_G_M", "pi"] <- Phi["ell_G_M", "pi"] + psi_G_pi[["M"]]
  Phi["ell_G_pi", "ell_G_pi"] <- rho_G_pi
  Phi["ell_G_pi", "L"] <- Phi["ell_G_pi", "L"] + psi_G_r[["pi"]]
  Phi["ell_G_pi", "S"] <- Phi["ell_G_pi", "S"] + psi_G_r[["pi"]]
  Phi["ell_G_pi", "pi"] <- Phi["ell_G_pi", "pi"] + psi_G_pi[["pi"]]
  Phi["d_P_dollar", "d_P_dollar"] <- rho_P_dollar - kappa_P_dollar
  Phi["d_P_dollar", "d_P_pi"] <- -kappa_P_dollar
  Phi["d_P_dollar", "d_G"] <- kappa_P_dollar * private$share
  Phi["d_P_dollar", "pi"] <- -xi_P
  Phi["d_P_pi", "d_P_dollar"] <- -kappa_P_pi
  Phi["d_P_pi", "d_P_pi"] <- rho_P_pi - kappa_P_pi
  Phi["d_P_pi", "d_G"] <- kappa_P_pi * private$share
  Phi["d_P_pi", "pi"] <- xi_P
  
  mu["pi"] <- (1 - Phi["pi", "pi"]) * pi_bar
  mu["d_G"] <- (1 - rho_G_d) * bar_d_G
  mu["ell_G_M"] <- (1 - rho_G_M) * bar_ell_G_M
  mu["ell_G_pi"] <- (1 - rho_G_pi) * bar_ell_G_pi
  mu["d_G"] <- mu["d_G"] - psi_G_pi[["d"]] * pi_bar
  mu["ell_G_M"] <- mu["ell_G_M"] - psi_G_pi[["M"]] * pi_bar
  mu["ell_G_pi"] <- mu["ell_G_pi"] - psi_G_pi[["pi"]] * pi_bar
  mu["d_P_dollar"] <- (1 - rho_P_dollar) * bar_d_P_dollar + xi_P * pi_bar
  mu["d_P_pi"] <- (1 - rho_P_pi) * bar_d_P_pi - xi_P * pi_bar
  growth <- spec$gdp_growth
  growth_is_state <- !is.null(growth$rho)
  if (growth_is_state) {
    # The preliminary regression uses inflation in levels.
    mu["g"] <- growth$intercept
    Phi["g", "g"] <- growth$rho
    Phi["g", names(growth$beta)] <- growth$beta
  }
  
  debt <- spec$debt_transition
  state_sd <- spec$state_sd[state_names]
  if (!is.null(debt)) {
    state_sd[["C"]] <- debt$curvature_sd
    state_sd[["d_G"]] <- debt$innovation_sd
  }
  if (any(!is.finite(state_sd)) || any(state_sd <= 0)) {
    stop("spec$state_sd must contain positive values for all states.",
         call. = FALSE)
  }
  Sigma <- diag(state_sd^2, nrow = n, ncol = n)
  dimnames(Sigma) <- list(state_names, state_names)
  if (!is.null(trend)) {
    # Actual inflation inherits the level innovation in addition to the gap
    # innovation. state_sd["pi"] is the standard deviation of the latter.
    Sigma["pi", "L"] <- Sigma["L", "pi"] <- trend$lambda * Sigma["L", "L"]
    Sigma["pi", "pi"] <- Sigma["pi", "pi"] + trend$lambda^2 * Sigma["L", "L"]
  }

  a1 <- rep(0, n)
  names(a1) <- state_names
  a1[c("L", "S")] <- -1
  b1 <- -delta_0
  
  mu_pi1 <- rep(0, n)
  names(mu_pi1) <- state_names
  mu_pi1["pi"] <- 1
  
  mu_y1 <- rep(0, n)
  names(mu_y1) <- state_names
  mu_y0 <- growth$mu_y0
  if (growth_is_state) {
    mu_y0 <- 0
    mu_y1["g"] <- 1
  } else if (!is.null(growth$mu_y1)) {
    input_mu_y1 <- growth$mu_y1
    if (!is.null(names(input_mu_y1))) {
      unknown_names <- setdiff(names(input_mu_y1), state_names)
      if (length(unknown_names) > 0) {
        stop("Unknown state name(s) in spec$gdp_growth$mu_y1: ",
             paste(unknown_names, collapse = ", "), call. = FALSE)
      }
      mu_y1[names(input_mu_y1)] <- input_mu_y1
    } else if (length(input_mu_y1) == n) {
      mu_y1 <- input_mu_y1
      names(mu_y1) <- state_names
    } else {
      stop("spec$gdp_growth$mu_y1 must be named or have length equal to the number of states.",
           call. = FALSE)
    }
  }

  if (!is.null(debt)) {
    macro_names <- c("L", "S", "C", "pi")
    if (growth_is_state) macro_names <- c(macro_names, "g")
    if (any(mu_y1[setdiff(state_names, macro_names)] != 0)) {
      stop("The calibrated debt transition requires growth driven by the macro block.",
           call. = FALSE)
    }
    macro_mean <- drop(solve(diag(length(macro_names)) - Phi[macro_names, macro_names],
                             mu[macro_names]))
    names(macro_mean) <- macro_names
    current <- -debt$growth_weight * mu_y1
    current[names(debt$current)] <- current[names(debt$current)] + debt$current
    lagged <- setNames(numeric(n), state_names)
    lagged[names(debt$lagged)] <- debt$lagged
    lagged[c("d_G", "ell_G_M", "ell_G_pi")] <- drop(
      crossprod(debt$carry$nominal, lambda_nom_G) +
        crossprod(debt$carry$tips, lambda_tips_G)
    )
    lagged[["d_G"]] <- lagged[["d_G"]] + debt$rho0
    if (!is.null(debt$fixed_persistence)) {
      # Hold the total debt coefficient fixed even when the carry profile moves.
      lagged[["d_G"]] <- debt$fixed_persistence
    }
    if (abs(lagged[["d_G"]]) >= 1) {
      stop("The calibrated debt transition has nonstationary total persistence.",
           call. = FALSE)
    }
    Phi["d_G", ] <- lagged + drop(current %*% Phi)
    means <- c(macro_mean, d_G = bar_d_G, ell_G_M = bar_ell_G_M, ell_G_pi = bar_ell_G_pi)
    mu[["d_G"]] <- bar_d_G - sum(Phi["d_G", names(means)] * means)
    shock_map <- diag(n)
    dimnames(shock_map) <- list(state_names, state_names)
    shock_map["d_G", ] <- shock_map["d_G", ] + current
    Sigma <- shock_map %*% Sigma %*% t(shock_map)
    rho_G_d <- Phi["d_G", "d_G"]
  }

  lambda_P_dollar <- make_beta_maturity_profile(
    H,
    theta1 = private$lambda_P_dollar_beta[["theta1"]],
    theta2 = private$lambda_P_dollar_beta[["theta2"]]
  )
  if (length(private$lambda_P_pi_fixed) != H ||
      any(!is.finite(private$lambda_P_pi_fixed)) ||
      any(private$lambda_P_pi_fixed < 0) ||
      sum(private$lambda_P_pi_fixed) <= 0) {
    stop("private$lambda_P_pi_fixed must be a nonnegative length-H profile ",
         "with positive mass.", call. = FALSE)
  }
  lambda_P_pi <- normalize_complete_positive(private$lambda_P_pi_fixed)
  
  mathcalB_dollar_G <- supply_intercepts$nominal
  mathcalB_pi_G <- supply_intercepts$ilb
  
  mathcalA_dollar_G <- matrix(0, H, n, dimnames = list(NULL, state_names))
  mathcalA_pi_G <- matrix(0, H, n, dimnames = list(NULL, state_names))
  
  mathcalA_dollar_G[, "d_G"] <- lambda_nom_G[, "d"]
  mathcalA_pi_G[, "d_G"] <- lambda_tips_G[, "d"]
  mathcalA_dollar_G[, "ell_G_M"] <- lambda_nom_G[, "M"]
  mathcalA_pi_G[, "ell_G_M"] <- lambda_tips_G[, "M"]
  mathcalA_dollar_G[, "ell_G_pi"] <- lambda_nom_G[, "pi"]
  mathcalA_pi_G[, "ell_G_pi"] <- lambda_tips_G[, "pi"]
  
  mathcalB_dollar_P <- rep(0, H)
  mathcalB_pi_P <- rep(0, H)
  
  mathcalA_dollar_P <- matrix(0, H, n, dimnames = list(NULL, state_names))
  mathcalA_pi_P <- matrix(0, H, n, dimnames = list(NULL, state_names))
  
  mathcalA_dollar_P[, "d_P_dollar"] <- lambda_P_dollar
  mathcalA_pi_P[, "d_P_pi"] <- lambda_P_pi
  
  model <- list(
    mu = matrix(mu, ncol = 1),
    Phi = Phi,
    Sigma = Sigma,
    mu_pi0 = 0,
    mu_pi1 = matrix(mu_pi1, ncol = 1),
    mu_y0 = mu_y0,
    mu_y1 = matrix(mu_y1, ncol = 1),
    H = H,
    mathcalA_dollar_G = mathcalA_dollar_G,
    mathcalA_pi_G = mathcalA_pi_G,
    mathcalA_dollar_P = mathcalA_dollar_P,
    mathcalA_pi_P = mathcalA_pi_P,
    mathcalB_dollar_G = matrix(mathcalB_dollar_G, ncol = 1),
    mathcalB_pi_G = matrix(mathcalB_pi_G, ncol = 1),
    mathcalB_dollar_P = matrix(mathcalB_dollar_P, ncol = 1),
    mathcalB_pi_P = matrix(mathcalB_pi_P, ncol = 1),
    private_price_slopes = spec$private[["price_sensitivity"]] *
      complete_private_price_profile(spec),
    gamma = spec$gamma,
    inflation_deflation = spec$inflation_deflation,
    log_return_covariance = isTRUE(spec$log_return_covariance),
    a1 = matrix(a1, ncol = 1),
    b1 = b1,
    settings = list(
      freq = freq,
      pi_bar_ann = spec$pi_bar_ann,
      real_rate_bar_ann = spec$real_rate_bar_ann,
      pi_bar = pi_bar,
      real_rate_bar = real_rate_bar,
      bar_d_G = bar_d_G,
      bar_ell_G_M = bar_ell_G_M,
      bar_ell_G_pi = bar_ell_G_pi,
      bar_s_G_dollar = bar_s_G_dollar,
      bar_s_G_pi = bar_s_G_pi,
      bar_d_P_dollar = bar_d_P_dollar,
      bar_d_P_pi = bar_d_P_pi,
      private_PH_share = private$share,
      rho_G = c(d = rho_G_d, M = rho_G_M, pi = rho_G_pi),
      psi_G_r = psi_G_r,
      psi_G_pi = psi_G_pi,
      rho_P = c(dollar = rho_P_dollar, pi = rho_P_pi),
      kappa_P = c(dollar = kappa_P_dollar, pi = kappa_P_pi),
      xi_P = xi_P,
      lambda_P_dollar_beta = private$lambda_P_dollar_beta,
      lambda_P_pi_fixed = private$lambda_P_pi_fixed,
      gdp_growth = spec$gdp_growth,
      spec = spec
    )
  )
  
  check_complete_model_restrictions(model)
  model
}

make_complete_model_example <- function(H = 120L, freq = 4) {
  make_complete_model_from_spec(make_complete_model_default_spec(H = H, freq = freq))
}

solve_complete_model <- function(model,
                                 use_eh_only = TRUE,
                                 tol = 1e-7,
                                 max_iter = 500,
                                 damping = 1,
                                 verbose = FALSE,
                                 accelerate = isTRUE(model$log_return_covariance),
                                 init = NULL) {
  initializer <- if (exists("initialize_ph_bonds_eh", mode = "function")) {
    initialize_ph_bonds_eh
  } else {
    initialize_ph_bonds_eh_basicR
  }
  if (isTRUE(use_eh_only)) {
    model_solved <- initializer(model)
  } else {
    if (is.null(init)) init <- initializer(model)
    args <- list(model = model, init = init, tol = tol, max_iter = max_iter,
                 damping = damping, verbose = verbose)
    if (exists("solve_ph_bonds_cpp_eigen", mode = "function")) {
      model_solved <- do.call(solve_ph_bonds_cpp_eigen, c(args, list(accelerate = accelerate)))
    } else {
      model_solved <- do.call(solve_ph_bonds, args)
    }
  }
  
  model_solved$model <- model
  if (!isTRUE(model_solved$converged) && !isTRUE(use_eh_only)) {
    return(model_solved)
  }
  model_solved <- if (exists("compute_iota_specs_cpp", mode = "function")) {
    compute_iota_specs_cpp(model_solved)
  } else {
    compute_iota_specs(model_solved)
  }
  add_complete_prices_of_risk(model_solved)
}

check_complete_model_restrictions <- function(model, tol = 1e-8) {
  lambda_P_dollar <- model$mathcalA_dollar_P[, "d_P_dollar"]
  lambda_P_pi <- model$mathcalA_pi_P[, "d_P_pi"]
  
  checks <- c(
    lambda_P_dollar_sum = sum(lambda_P_dollar),
    lambda_P_pi_sum = sum(lambda_P_pi),
    lambda_P_dollar_min = min(lambda_P_dollar),
    lambda_P_pi_min = min(lambda_P_pi),
    lambda_P_cross = sum(abs(model$mathcalA_dollar_P[, "d_P_pi"])) +
      sum(abs(model$mathcalA_pi_P[, "d_P_dollar"])),
    gov_total_d = sum(model$mathcalA_dollar_G[, "d_G"]) +
      sum(model$mathcalA_pi_G[, "d_G"]),
    gov_dollar_M = sum(model$mathcalA_dollar_G[, "ell_G_M"]),
    gov_pi_M = sum(model$mathcalA_pi_G[, "ell_G_M"]),
    gov_total_pi = sum(model$mathcalA_dollar_G[, "ell_G_pi"]) +
      sum(model$mathcalA_pi_G[, "ell_G_pi"]),
    gov_pi_pi = sum(model$mathcalA_pi_G[, "ell_G_pi"])
  )
  
  if (abs(checks["lambda_P_dollar_sum"] - 1) > tol ||
      abs(checks["lambda_P_pi_sum"] - 1) > tol ||
      checks["lambda_P_dollar_min"] <= 0 ||
      checks["lambda_P_pi_min"] <= 0 ||
      abs(checks["lambda_P_cross"]) > tol ||
      abs(checks["gov_total_d"] - 1) > tol ||
      abs(checks["gov_dollar_M"]) > tol ||
      abs(checks["gov_pi_M"]) > tol ||
      abs(checks["gov_total_pi"]) > tol ||
      abs(checks["gov_pi_pi"] - 1) > tol) {
    stop("Model restrictions are not satisfied.", call. = FALSE)
  }
  
  invisible(checks)
}

make_measurement_block <- function(names, mu, G, sd) {
  rownames(G) <- names
  names(mu) <- names
  names(sd) <- names
  list(names = names, mu = mu, G = G, sd = sd)
}

select_measurement_sd <- function(meas_sd, row_names, default = NULL) {
  if (length(row_names) == 0) {
    return(numeric(0))
  }
  if (!is.null(names(meas_sd))) {
    out <- meas_sd[row_names]
  } else if (length(meas_sd) == 1) {
    out <- rep(meas_sd, length(row_names))
  } else if (length(meas_sd) == length(row_names)) {
    out <- meas_sd
  } else if (!is.null(default)) {
    out <- rep(default, length(row_names))
  } else {
    stop("Measurement standard deviations are not conformable with rows: ",
         paste(row_names, collapse = ", "), call. = FALSE)
  }
  names(out) <- row_names
  out
}

stack_measurement_blocks <- function(blocks, state_names) {
  blocks <- blocks[lengths(lapply(blocks, `[[`, "names")) > 0]
  if (length(blocks) == 0) {
    return(make_empty_measurement_block(length(state_names)))
  }
  
  G <- do.call(rbind, lapply(blocks, `[[`, "G"))
  colnames(G) <- state_names
  
  mu <- unlist(lapply(blocks, `[[`, "mu"), use.names = TRUE)
  sd <- unlist(lapply(blocks, `[[`, "sd"), use.names = TRUE)
  
  list(names = rownames(G), mu = mu, G = G, sd = sd)
}

make_inflation_measurement <- function(model_solved,
                                       obs_name = "inflation",
                                       meas_sd = 0.001) {
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  
  G <- matrix(0, nrow = 1, ncol = n_aug)
  G[1, seq_len(n)] <- model_solved$model$mu_pi1
  
  make_measurement_block(
    names = obs_name,
    mu = model_solved$model$mu_pi0,
    G = G,
    sd = meas_sd
  )
}

make_short_rate_measurement <- function(model_solved,
                                        obs_name = "r_short",
                                        meas_sd = 0.001) {
  if (is.null(obs_name) || length(obs_name) == 0) {
    return(make_empty_measurement_block(2 * length(model_solved$model$mu)))
  }
  
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  
  G <- matrix(0, nrow = 1, ncol = n_aug)
  G[1, seq_len(n)] <- -model_solved$model$a1
  
  make_measurement_block(
    names = obs_name,
    mu = -model_solved$model$b1,
    G = G,
    sd = meas_sd
  )
}

make_gdp_growth_measurement <- function(model_solved,
                                        obs_name = "dy",
                                        meas_sd = 0.002) {
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  
  G <- matrix(0, nrow = 1, ncol = n_aug)
  G[1, seq_len(n)] <- model_solved$model$mu_y1
  
  make_measurement_block(
    names = obs_name,
    mu = model_solved$model$mu_y0,
    G = G,
    sd = meas_sd
  )
}

make_yield_measurement <- function(model_solved,
                                   dollar = c(y_dollar_h4 = 4L,
                                              y_dollar_h8 = 8L,
                                              y_dollar_h20 = 20L,
                                              y_dollar_h40 = 40L,
                                              y_dollar_h80 = 80L,
                                              y_dollar_h120 = 120L),
                                   pi = c(y_pi_h20 = 20L,
                                          y_pi_h40 = 40L,
                                          y_pi_h80 = 80L),
                                   meas_sd = 0.001) {
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  rows <- list()
  mu <- numeric(0)
  
  add_yield_rows <- function(spec, A, B) {
    out <- list(G = matrix(0, nrow = length(spec), ncol = n_aug),
                mu = numeric(length(spec)))
    for (i in seq_along(spec)) {
      h <- as.integer(spec[[i]])
      out$mu[i] <- -as.numeric(B[h]) / h
      out$G[i, seq_len(n)] <- -A[h, ] / h
    }
    rownames(out$G) <- names(spec)
    names(out$mu) <- names(spec)
    out
  }
  
  if (length(dollar) > 0) {
    z <- add_yield_rows(dollar, model_solved$A_dollar, model_solved$B_dollar)
    rows[[length(rows) + 1]] <- z$G
    mu <- c(mu, z$mu)
  }
  if (length(pi) > 0) {
    z <- add_yield_rows(pi, model_solved$A_pi, model_solved$B_pi)
    rows[[length(rows) + 1]] <- z$G
    mu <- c(mu, z$mu)
  }
  
  if (length(rows) == 0) {
    return(make_empty_measurement_block(n_aug))
  }
  
  G <- do.call(rbind, rows)
  row_names <- rownames(G)
  make_measurement_block(
    names = row_names,
    mu = mu,
    G = G,
    sd = select_measurement_sd(meas_sd, row_names)
  )
}

make_survey_measurement <- function(model_solved,
                                    inflation = c(CPI1_quarterly = 4L,
                                                  CPI10_quarterly = 40L),
                                    dollar_yields = c(BILL1_quarterly = 4L,
                                                       BILL10_quarterly = 40L),
                                    gdp_growth = c(RGDP1_quarterly = 4L,
                                                   RGDP10_quarterly = 40L),
                                    meas_sd = 0.001) {
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  h_vec <- unique(as.integer(c(inflation, dollar_yields, gdp_growth)))
  
  if (length(h_vec) == 0) {
    return(make_empty_measurement_block(n_aug))
  }
  
  h_obj <- calc_mu_Phi_h_cpp(
    mu = matrix(model_solved$model$mu, ncol = 1),
    Phi = model_solved$model$Phi,
    Hvector = h_vec
  )
  
  idx_h <- function(h) which(h_vec == as.integer(h))
  c_pi <- matrix(model_solved$model$mu_pi1, nrow = 1)
  c_r <- matrix(-model_solved$model$a1, nrow = 1)
  r0 <- -model_solved$model$b1
  c_y <- matrix(model_solved$model$mu_y1, nrow = 1)
  y0 <- model_solved$model$mu_y0
  
  rows <- list()
  mu <- numeric(0)
  
  if (length(inflation) > 0) {
    G <- matrix(0, nrow = length(inflation), ncol = n_aug)
    this_mu <- numeric(length(inflation))
    for (i in seq_along(inflation)) {
      h <- as.integer(inflation[[i]])
      j <- idx_h(h)
      G[i, seq_len(n)] <- (c_pi %*% h_obj$Phi_h[, , j]) / h
      this_mu[i] <- model_solved$model$mu_pi0 +
        as.numeric(c_pi %*% h_obj$mu_h[, j]) / h
    }
    rownames(G) <- names(inflation)
    names(this_mu) <- names(inflation)
    rows[[length(rows) + 1]] <- G
    mu <- c(mu, this_mu)
  }
  
  if (length(dollar_yields) > 0) {
    G <- matrix(0, nrow = length(dollar_yields), ncol = n_aug)
    this_mu <- numeric(length(dollar_yields))
    for (i in seq_along(dollar_yields)) {
      h <- as.integer(dollar_yields[[i]])
      j <- idx_h(h)
      G[i, seq_len(n)] <- (c_r %*% h_obj$Phi_h[, , j]) / h
      this_mu[i] <- r0 + as.numeric(c_r %*% h_obj$mu_h[, j]) / h
    }
    rownames(G) <- names(dollar_yields)
    names(this_mu) <- names(dollar_yields)
    rows[[length(rows) + 1]] <- G
    mu <- c(mu, this_mu)
  }
  
  if (length(gdp_growth) > 0) {
    G <- matrix(0, nrow = length(gdp_growth), ncol = n_aug)
    this_mu <- numeric(length(gdp_growth))
    for (i in seq_along(gdp_growth)) {
      h <- as.integer(gdp_growth[[i]])
      j <- idx_h(h)
      G[i, seq_len(n)] <- (c_y %*% h_obj$Phi_h[, , j]) / h
      this_mu[i] <- y0 + as.numeric(c_y %*% h_obj$mu_h[, j]) / h
    }
    rownames(G) <- names(gdp_growth)
    names(this_mu) <- names(gdp_growth)
    rows[[length(rows) + 1]] <- G
    mu <- c(mu, this_mu)
  }
  
  G <- do.call(rbind, rows)
  row_names <- rownames(G)
  make_measurement_block(
    names = row_names,
    mu = mu,
    G = G,
    sd = select_measurement_sd(meas_sd, row_names)
  )
}

make_gov_debt_measurement <- function(model_solved,
                                      total_name = "d_total_obs",
                                      pi_name = "d_tips_obs",
                                      meas_sd = 0.001) {
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  
  names_vec <- c(total_name, pi_name)
  G <- matrix(0, nrow = 2, ncol = n_aug)
  mu <- numeric(2)
  
  B_dollar <- as.numeric(model_solved$model$mathcalB_dollar_G)
  B_pi <- as.numeric(model_solved$model$mathcalB_pi_G)
  A_dollar <- model_solved$model$mathcalA_dollar_G
  A_pi <- model_solved$model$mathcalA_pi_G
  
  mu[1] <- sum(B_dollar) + sum(B_pi)
  G[1, seq_len(n)] <- colSums(A_dollar + A_pi)
  mu[2] <- sum(B_pi)
  G[2, seq_len(n)] <- colSums(A_pi)
  
  rownames(G) <- names_vec
  names(mu) <- names_vec
  make_measurement_block(
    names = names_vec,
    mu = mu,
    G = G,
    sd = select_measurement_sd(meas_sd, names_vec)
  )
}

make_gov_issuance_measurement <- function(model_solved,
                                          dollar = NULL,
                                          pi = NULL,
                                          meas_sd = 0.001) {
  if (is.null(model_solved$iota_specs)) {
    model_solved <- compute_iota_specs(model_solved)
  }
  
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  H <- model_solved$model$H
  
  if (is.null(dollar)) {
    dollar <- stats::setNames(seq_len(H), paste0("iota_dollar_h", seq_len(H)))
  }
  if (is.null(pi)) {
    pi <- stats::setNames(seq_len(H), paste0("iota_pi_h", seq_len(H)))
  }
  
  rows <- list()
  mu <- numeric(0)
  
  add_iota_rows <- function(spec, B, C, D) {
    G <- matrix(0, nrow = length(spec), ncol = n_aug)
    this_mu <- numeric(length(spec))
    for (i in seq_along(spec)) {
      h <- as.integer(spec[[i]])
      h <- h[h >= 1L & h <= length(B)]
      if (length(h) == 0) {
        next
      }
      this_mu[i] <- sum(B[h])
      G[i, seq_len(n)] <- colSums(C[h, , drop = FALSE])
      G[i, n + seq_len(n)] <- colSums(D[h, , drop = FALSE])
    }
    rownames(G) <- names(spec)
    names(this_mu) <- names(spec)
    list(G = G, mu = this_mu)
  }
  
  if (length(dollar) > 0) {
    z <- add_iota_rows(
      dollar,
      model_solved$iota_specs$nominal$B_iota_dollar_G,
      model_solved$iota_specs$nominal$C_iota_dollar_G,
      model_solved$iota_specs$nominal$D_iota_dollar_G
    )
    rows[[length(rows) + 1]] <- z$G
    mu <- c(mu, z$mu)
  }
  
  if (length(pi) > 0) {
    z <- add_iota_rows(
      pi,
      model_solved$iota_specs$ilb$B_iota_pi_G,
      model_solved$iota_specs$ilb$C_iota_pi_G,
      model_solved$iota_specs$ilb$D_iota_pi_G
    )
    rows[[length(rows) + 1]] <- z$G
    mu <- c(mu, z$mu)
  }
  
  if (length(rows) == 0) {
    return(make_empty_measurement_block(n_aug))
  }
  
  G <- do.call(rbind, rows)
  row_names <- rownames(G)
  make_measurement_block(
    names = row_names,
    mu = mu,
    G = G,
    sd = select_measurement_sd(meas_sd, row_names)
  )
}

make_private_PH_holdings_measurement <- function(model_solved,
                                                 buckets,
                                                 holdings = NULL,
                                                 meas_sd = 0.001) {
  n <- length(model_solved$model$mu)
  n_aug <- 2 * n
  
  if (is.null(holdings) || length(holdings) == 0) {
    return(make_empty_measurement_block(n_aug))
  }
  
  private <- complete_private_PH_coefficients(model_solved)
  B_dollar <- private$B_dollar
  B_pi <- private$B_pi
  A_dollar <- private$A_dollar
  A_pi <- private$A_pi
  
  G <- matrix(0, nrow = length(holdings), ncol = n_aug)
  mu <- numeric(length(holdings))
  rownames(G) <- names(holdings)
  names(mu) <- names(holdings)
  
  add_instrument <- function(row, h, B, A) {
    h <- h[h >= 1L & h <= nrow(A)]
    if (length(h) == 0) {
      return()
    }
    mu[row] <<- mu[row] + sum(B[h])
    G[row, seq_len(n)] <<- G[row, seq_len(n)] + colSums(A[h, , drop = FALSE])
  }
  
  for (i in seq_along(holdings)) {
    obs_type <- holdings[[i]]
    if (obs_type == "S" || obs_type == "L") {
      h <- buckets[[obs_type]]
      add_instrument(i, h, B_dollar, A_dollar)
      add_instrument(i, h, B_pi, A_pi)
    } else if (obs_type == "dollar") {
      add_instrument(i, seq_len(nrow(A_dollar)), B_dollar, A_dollar)
    } else if (obs_type == "pi") {
      add_instrument(i, seq_len(nrow(A_pi)), B_pi, A_pi)
    } else {
      stop("Unknown private PH holding measurement type: ", obs_type,
           call. = FALSE)
    }
  }
  
  make_measurement_block(
    names = rownames(G),
    mu = mu,
    G = G,
    sd = select_measurement_sd(meas_sd, rownames(G))
  )
}

build_SS_complete <- function(Y,
                              model_solved,
                              measurement_config,
                              meas_sd) {
  transition <- make_complete_transition(model_solved)
  init <- make_complete_initial_distribution(model_solved)
  
  state_names <- make_complete_state_names(model_solved)$augmented
  n_state <- length(state_names)
  T_obs <- nrow(Y)
  
  blocks <- list(
    inflation = make_inflation_measurement(
      model_solved,
      obs_name = measurement_config$inflation,
      meas_sd = meas_sd[measurement_config$inflation]
    ),
    short_rate = make_short_rate_measurement(
      model_solved,
      obs_name = measurement_config$short_rate,
      meas_sd = meas_sd[measurement_config$short_rate]
    ),
    gdp_growth = make_gdp_growth_measurement(
      model_solved,
      obs_name = measurement_config$gdp_growth,
      meas_sd = meas_sd[measurement_config$gdp_growth]
    ),
    yields = make_yield_measurement(
      model_solved,
      dollar = measurement_config$yields_dollar,
      pi = measurement_config$yields_pi,
      meas_sd = meas_sd
    ),
    surveys = make_survey_measurement(
      model_solved,
      inflation = measurement_config$surveys_inflation,
      dollar_yields = measurement_config$surveys_dollar_yields,
      gdp_growth = measurement_config$surveys_gdp_growth,
      meas_sd = meas_sd
    ),
    gov_debt = make_gov_debt_measurement(
      model_solved,
      total_name = measurement_config$debt_total,
      pi_name = measurement_config$debt_pi,
      meas_sd = meas_sd[c(measurement_config$debt_total,
                          measurement_config$debt_pi)]
    ),
    issuance = make_gov_issuance_measurement(
      model_solved,
      dollar = measurement_config$issuance_dollar,
      pi = measurement_config$issuance_pi,
      meas_sd = meas_sd
    ),
    private_PH_holdings = make_private_PH_holdings_measurement(
      model_solved,
      buckets = measurement_config$private_PH_buckets,
      holdings = measurement_config$private_PH_holdings,
      meas_sd = meas_sd
    )
  )
  
  obs <- stack_measurement_blocks(blocks, state_names)
  missing_rows <- setdiff(colnames(Y), obs$names)
  if (length(missing_rows) > 0) {
    stop("No measurement equation for: ", paste(missing_rows, collapse = ", "),
         call. = FALSE)
  }
  
  obs_order <- match(colnames(Y), obs$names)
  G <- obs$G[obs_order, , drop = FALSE]
  mu_obs <- obs$mu[obs_order]
  sd_obs <- obs$sd[obs_order]
  
  if (any(!is.finite(sd_obs)) || any(sd_obs <= 0)) {
    stop("All measurement standard deviations must be positive and finite.",
         call. = FALSE)
  }
  
  colnames(G) <- state_names
  rownames(G) <- colnames(Y)
  
  list(
    H = transition$H,
    N = transition$N,
    G = G,
    M = diag(sd_obs, nrow = ncol(Y), ncol = ncol(Y)),
    Sigma_0 = init$Sigma_0,
    rho_0 = matrix(init$rho_0, ncol = 1),
    mu_t = matrix(rep(mu_obs, each = T_obs), nrow = T_obs, byrow = FALSE),
    nu_t = matrix(rep(transition$nu, each = T_obs), nrow = T_obs, byrow = FALSE),
    measurement_blocks = blocks,
    measurement_names = colnames(Y),
    state_names = state_names,
    Ew = init$Ew,
    Vw = init$Vw
  )
}
