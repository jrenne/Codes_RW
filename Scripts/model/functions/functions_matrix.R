
inflation_deflation_weight <- function(spec) {
  weight <- spec[["inflation_deflation"]]
  if (is.null(weight)) return(1)
  if (!is.numeric(weight) || length(weight) != 1L || !is.finite(weight) ||
      weight < 0 || weight > 1) {
    stop("inflation_deflation must be a finite scalar in [0, 1].", call. = FALSE)
  }
  as.numeric(weight)
}

solve_ph_bonds <- function(model,
                           init = NULL,
                           tol = 1e-10,
                           max_iter = 1000,
                           damping = 1,
                           verbose = TRUE) {
  mu       <- model$mu
  Phi      <- model$Phi
  Sigma    <- model$Sigma
  mu_pi0   <- model$mu_pi0
  mu_pi1   <- model$mu_pi1
  inflation_deflation <- inflation_deflation_weight(model)
  log_return_covariance <- isTRUE(model$log_return_covariance)
  H        <- model$H
  mathcalA_dollar_G <- model$mathcalA_dollar_G
  mathcalB_dollar_G <- model$mathcalB_dollar_G
  mathcalA_dollar_P <- model$mathcalA_dollar_P
  mathcalB_dollar_P <- model$mathcalB_dollar_P
  mathcalA_pi_G <- model$mathcalA_pi_G
  mathcalB_pi_G <- model$mathcalB_pi_G
  mathcalA_pi_P <- model$mathcalA_pi_P
  mathcalB_pi_P <- model$mathcalB_pi_P
  gamma    <- model$gamma
  a1       <- model$a1
  b1       <- model$b1
  
  mathcalB <- c(mathcalB_dollar_G - mathcalB_dollar_P,
                mathcalB_pi_G - mathcalB_pi_P)
  
  mathcalA <- rbind(mathcalA_dollar_G - mathcalA_dollar_P,
                    mathcalA_pi_G - mathcalA_pi_P)
  
  # Convention:
  # B^$_{t,1} = exp(b1 + a1' w_t)
  # hence the short nominal gross return is exp(-b1 - a1' w_t)
  
  n <- length(mu)
  N <- 2 * H
  deflation_loading <- tcrossprod(rep(1, N), inflation_deflation * as.numeric(mu_pi1))

  price_slopes <- model$private_price_slopes
  if (is.null(price_slopes)) price_slopes <- rep(0, N)
  if (!is.numeric(price_slopes) || length(price_slopes) != N ||
      any(!is.finite(price_slopes)) || any(price_slopes < 0)) {
    stop("private_price_slopes must contain 2H finite nonnegative entries.")
  }
  elastic <- any(price_slopes > 0)
  base_mathcalA <- mathcalA
  base_mathcalB <- mathcalB
  
  if (!is.numeric(damping) || length(damping) != 1 || damping <= 0 || damping > 1) {
    stop("`damping` must belong to (0, 1].")
  }
  if (!is.numeric(tol) || length(tol) != 1 || tol <= 0) {
    stop("`tol` must be a strictly positive scalar.")
  }
  if (!is.numeric(max_iter) || length(max_iter) != 1 || max_iter < 1) {
    stop("`max_iter` must be a positive integer.")
  }
  
  # ============================================================
  # 1. Unconditional moments of the state vector
  # ============================================================
  Id_n  <- diag(n)
  Id_n2 <- diag(n^2)
  
  Ew <- solve(Id_n - Phi, mu)
  Vw <- matrix(solve(Id_n2 - kronecker(Phi, Phi), as.vector(Sigma)), nrow = n, ncol = n)
  
  # ============================================================
  # 2. Helpers
  # ============================================================
  vec_diag_quad <- function(X, S) {
    # returns diag(X S X')
    rowSums((X %*% S) * X)
  }

  shift_maturities_down <- function(X) {
    X <- as.matrix(X)
    rbind(
      matrix(0, nrow = 1, ncol = ncol(X)),
      X[seq_len(nrow(X) - 1), , drop = FALSE]
    )
  }

  solve_maturity_difference <- function(rhs) {
    -apply(as.matrix(rhs), 2, cumsum)
  }
  
  build_CDT <- function(A_dollar, B_dollar, A_pi, B_pi) {
    C_dollar <- as.vector(shift_maturities_down(B_dollar) - B_dollar)
    C_pi <- as.vector(
      shift_maturities_down(B_pi) - B_pi + mu_pi0 * rep(1, H)
    )
    
    D_dollar <- -A_dollar
    D_pi     <- -A_pi
    
    Theta_dollar <- shift_maturities_down(A_dollar)
    Theta_pi <- shift_maturities_down(A_pi) +
      matrix(1, H, 1) %*% matrix(mu_pi1, 1, n)
    
    C     <- c(C_dollar, C_pi)
    D     <- rbind(D_dollar, D_pi)
    Theta <- rbind(Theta_dollar, Theta_pi)
    
    list(
      C = C,
      D = D,
      Theta = Theta,
      C_dollar = C_dollar,
      C_pi = C_pi,
      D_dollar = D_dollar,
      D_pi = D_pi,
      Theta_dollar = Theta_dollar,
      Theta_pi = Theta_pi
    )
  }
  
  gross_return_means <- function(C, D, Theta) {
    C_star     <- C - inflation_deflation * mu_pi0
    Theta_star <- Theta - deflation_loading
    
    X <- D + Theta_star %*% Phi
    
    term1 <- C_star
    term2 <- as.vector(Theta_star %*% mu)
    term3 <- as.vector(X %*% Ew)
    term4 <- 0.5 * vec_diag_quad(X, Vw)
    term5 <- 0.5 * vec_diag_quad(Theta_star, Sigma)
    
    exp(term1 + term2 + term3 + term4 + term5)
  }
  
  update_CD <- function(Theta, covariance_weights, materialize_M = FALSE) {
    if (elastic) {
      mathcalA <- base_mathcalA + sweep(rbind(A_dollar, A_pi), 1, price_slopes, `*`)
      mathcalB <- base_mathcalB + price_slopes * c(B_dollar, B_pi)
    }

    Theta_star <- Theta - deflation_loading
    
    weighted_Theta <- sweep(Theta_star, 1, covariance_weights, `*`)
    risk_left <- sweep(weighted_Theta, 2L, weighted_Theta[1L, ], `-`) %*% Sigma
    weighted_mathcalB <- covariance_weights * mathcalB
    weighted_mathcalA <- sweep(mathcalA, 1, covariance_weights, `*`)
    
    diag_term <- vec_diag_quad(Theta_star, Sigma)
    
    C_new <- rep(-b1, N) -
      as.vector(Theta %*% mu) -
      0.5 * (diag_term - diag_term[1L]) +
      gamma * as.vector(
        risk_left %*% (t(Theta_star) %*% weighted_mathcalB)
      )
    
    D_new <- matrix(rep(-a1, each = N), nrow = N, ncol = n) -
      Theta %*% Phi +
      gamma * risk_left %*% (t(Theta_star) %*% weighted_mathcalA)
    
    out <- list(C = C_new, D = D_new)
    if (isTRUE(materialize_M)) {
      out$M <- risk_left %*% t(weighted_Theta)
    }
    out
  }
  
  recover_AB <- function(C, D) {
    C_dollar_new <- C[1:H]
    C_pi_new     <- C[(H + 1):(2 * H)]
    
    D_dollar_new <- D[1:H, , drop = FALSE]
    D_pi_new     <- D[(H + 1):(2 * H), , drop = FALSE]
    
    A_dollar_new <- -D_dollar_new
    A_pi_new     <- -D_pi_new
    
    B_dollar_new <- as.vector(solve_maturity_difference(C_dollar_new))
    B_pi_new <- as.vector(
      solve_maturity_difference(C_pi_new - mu_pi0 * rep(1, H))
    )
    
    list(
      A_dollar = A_dollar_new,
      B_dollar = B_dollar_new,
      A_pi = A_pi_new,
      B_pi = B_pi_new,
      Ew = Ew, Vw = Vw
    )
  }
  
  # ============================================================
  # 3. Initialization
  #    If init is NULL, use zeros.
  #    In practice, you may want to replace this with an
  #    expectations-hypothesis initialization.
  # ============================================================
  if (is.null(init)) {
    init <- initialize_ph_bonds_eh(model)
  } else {
    required_init <- c("A_dollar", "B_dollar", "A_pi", "B_pi")
    missing_init <- setdiff(required_init, names(init))
    if (length(missing_init) > 0) {
      stop("Missing entries in `init`: ", paste(missing_init, collapse = ", "))
    }
  }
  
  A_dollar <- init$A_dollar
  B_dollar <- init$B_dollar
  A_pi     <- init$A_pi
  B_pi     <- init$B_pi
  
  if (!is.matrix(A_dollar) || any(dim(A_dollar) != c(H, n))) {
    stop("`init$A_dollar` must be an H x n matrix.")
  }
  if (!is.numeric(B_dollar) || length(B_dollar) != H) {
    stop("`init$B_dollar` must be a numeric vector of length H.")
  }
  if (!is.matrix(A_pi) || any(dim(A_pi) != c(H, n))) {
    stop("`init$A_pi` must be an H x n matrix.")
  }
  if (!is.numeric(B_pi) || length(B_pi) != H) {
    stop("`init$B_pi` must be a numeric vector of length H.")
  }
  
  # ============================================================
  # 4. Fixed-point iteration
  # ============================================================
  iter <- 0
  err <- Inf
  converged <- FALSE
  err_path <- numeric(0)
  
  while (iter < max_iter && err > tol) {
    iter <- iter + 1
    
    old_par <- c(as.vector(A_dollar), B_dollar, as.vector(A_pi), B_pi)
    
    cdt <- build_CDT(A_dollar, B_dollar, A_pi, B_pi)
    covariance_weights <- if (log_return_covariance) rep(1, N) else
      gross_return_means(cdt$C, cdt$D, cdt$Theta)
    upd <- update_CD(cdt$Theta, covariance_weights)
    ab <- recover_AB(upd$C, upd$D)
    
    proposed <- c(as.vector(ab$A_dollar), ab$B_dollar, as.vector(ab$A_pi), ab$B_pi)
    err <- max(abs(proposed - old_par))
    if (!is.finite(err)) {
      if (elastic) stop("Non-finite price-sensitive equilibrium iteration.")
      err <- Inf
      err_path <- c(err_path, err)
      break
    }
    err_path <- c(err_path, err)
    
    A_dollar <- damping * ab$A_dollar + (1 - damping) * A_dollar
    B_dollar <- damping * ab$B_dollar + (1 - damping) * B_dollar
    A_pi     <- damping * ab$A_pi     + (1 - damping) * A_pi
    B_pi     <- damping * ab$B_pi     + (1 - damping) * B_pi
    
    if (verbose && (iter == 1 || iter %% 10 == 0 || err <= tol)) {
      cat("Iteration:", iter, " | error:", format(err, digits = 6), "\n")
    }
  }
  
  converged <- (err <= tol)
  
  # ============================================================
  # 5. Final objects
  # ============================================================
  cdt_final <- build_CDT(A_dollar, B_dollar, A_pi, B_pi)
  mean_gross_return <- gross_return_means(cdt_final$C, cdt_final$D, cdt_final$Theta)
  covariance_weights <- if (log_return_covariance) rep(1, N) else mean_gross_return
  upd_final <- update_CD(
    cdt_final$Theta,
    covariance_weights,
    materialize_M = TRUE
  )
  
  list(
    A_dollar = A_dollar,
    B_dollar = B_dollar,
    A_pi = A_pi,
    B_pi = B_pi,
    C = cdt_final$C,
    D = cdt_final$D,
    Theta = cdt_final$Theta,
    C_dollar = cdt_final$C_dollar,
    C_pi = cdt_final$C_pi,
    D_dollar = cdt_final$D_dollar,
    D_pi = cdt_final$D_pi,
    Theta_dollar = cdt_final$Theta_dollar,
    Theta_pi = cdt_final$Theta_pi,
    kappa = covariance_weights,
    mean_gross_return = mean_gross_return,
    M = upd_final$M,
    Ew = Ew,
    Vw = Vw,
    iter = iter,
    error = err,
    error_path = err_path,
    converged = converged,
    model = model
  )
}


initialize_ph_bonds_eh_basicR <- function(model) {
  # ============================================================
  # Expectations-hypothesis initialization for
  # (A_dollar, B_dollar, A_pi, B_pi)
  # ============================================================
  required_names <- c("mu", "Phi", "Sigma", "mu_pi0", "mu_pi1", "H", "a1", "b1")
  missing_names <- setdiff(required_names, names(model))
  if (length(missing_names) > 0) {
    stop("Missing entries in `model`: ", paste(missing_names, collapse = ", "))
  }
  
  mu     <- model$mu
  Phi    <- model$Phi
  Sigma  <- model$Sigma
  mu_pi0 <- model$mu_pi0
  mu_pi1 <- model$mu_pi1
  H      <- model$H
  a1     <- model$a1
  b1     <- model$b1
  
  # Convention:
  # B^$_{t,1} = exp(b1 + a1' w_t)
  # hence the short nominal gross return is exp(-b1 - a1' w_t)
  
  n <- length(mu)
  
  if (!is.numeric(mu) || length(mu) != n) {
    stop("`mu` must be a numeric vector.")
  }
  if (!is.matrix(Phi) || any(dim(Phi) != c(n, n))) {
    stop("`Phi` must be an n x n matrix.")
  }
  if (!is.matrix(Sigma) || any(dim(Sigma) != c(n, n))) {
    stop("`Sigma` must be an n x n matrix.")
  }
  if (!is.numeric(mu_pi0) || length(mu_pi0) != 1) {
    stop("`mu_pi0` must be a scalar.")
  }
  if (!is.numeric(mu_pi1) || length(mu_pi1) != n) {
    stop("`mu_pi1` must be a numeric vector of length n.")
  }
  if (!is.numeric(H) || length(H) != 1 || H < 1 || H != as.integer(H)) {
    stop("`H` must be a positive integer.")
  }
  if (!is.numeric(a1) || length(a1) != n) {
    stop("`a1` must be a numeric vector of length n.")
  }
  if (!is.numeric(b1) || length(b1) != 1) {
    stop("`b1` must be a scalar.")
  }
  
  A_dollar <- matrix(0, nrow = H, ncol = n)
  B_dollar <- numeric(H)
  A_pi     <- matrix(0, nrow = H, ncol = n)
  B_pi     <- numeric(H)
  
  # Boundary conditions at h = 0:
  # a_0^$ = 0, b_0^$ = 0, a_0^pi = 0, b_0^pi = 0
  a_dollar_prev <- rep(0, n)
  b_dollar_prev <- 0
  a_pi_prev     <- rep(0, n)
  b_pi_prev     <- 0
  
  for (h in 1:H) {
    # ---------- Nominal bonds ----------
    a_dollar_h <- a1 + t(Phi) %*% a_dollar_prev
    a_dollar_h <- as.vector(a_dollar_h)
    
    b_dollar_h <- b1 +
      b_dollar_prev +
      as.numeric(crossprod(a_dollar_prev, mu)) +
      0.5 * as.numeric(crossprod(a_dollar_prev, Sigma %*% a_dollar_prev))
    
    A_dollar[h, ] <- a_dollar_h
    B_dollar[h]   <- b_dollar_h
    
    # ---------- Real bonds ----------
    a_pi_prev_tilt <- a_pi_prev + mu_pi1
    
    a_pi_h <- a1 + t(Phi) %*% a_pi_prev_tilt
    a_pi_h <- as.vector(a_pi_h)
    
    b_pi_h <- b1 +
      mu_pi0 +
      b_pi_prev +
      as.numeric(crossprod(a_pi_prev_tilt, mu)) +
      0.5 * as.numeric(crossprod(a_pi_prev_tilt, Sigma %*% a_pi_prev_tilt))
    
    A_pi[h, ] <- a_pi_h
    B_pi[h]   <- b_pi_h
    
    # Update recursion
    a_dollar_prev <- a_dollar_h
    b_dollar_prev <- b_dollar_h
    a_pi_prev     <- a_pi_h
    b_pi_prev     <- b_pi_h
  }
  
  B_dollar <- matrix(B_dollar,ncol=1)
  B_pi     <- matrix(B_pi,ncol=1)
  
  list(
    A_dollar = A_dollar,
    B_dollar = B_dollar,
    A_pi = A_pi,
    B_pi = B_pi
  )
}

compute_iota_specs <- function(model_solved) {
  model <- model_solved$model
  Ew <- model_solved$Ew
  if (is.null(Ew)) Ew <- solve(diag(nrow(model$Phi)) - model$Phi, model$mu)

  issuance <- function(suffix, growth_intercept, growth_loading) {
    A <- model_solved[[paste0("A_", suffix)]]
    B <- as.numeric(model_solved[[paste0("B_", suffix)]])
    supply_loadings <- model[[paste0("mathcalA_", suffix, "_G")]]
    supply_intercepts <- as.numeric(model[[paste0("mathcalB_", suffix, "_G")]])
    age <- function(values) c(values[-1L], 0)
    age_rows <- function(values) rbind(values[-1L, , drop = FALSE], 0)

    log_price_mean <- B + drop(A %*% Ew)
    mean_supply <- supply_intercepts + drop(supply_loadings %*% Ew)
    mean_log_adjustment <- log_price_mean - age(log_price_mean) -
      (growth_intercept + sum(growth_loading * Ew))
    carry <- exp(mean_log_adjustment)
    weight <- carry * age(mean_supply)

    intercept <- supply_intercepts - carry * age(supply_intercepts) -
      weight * (B - age(B) - growth_intercept - mean_log_adjustment)
    current <- supply_loadings - weight * sweep(A, 2L, growth_loading, "-")
    lagged <- -carry * age_rows(supply_loadings) + weight * age_rows(A)

    stats::setNames(
      list(intercept, current, lagged, mean_log_adjustment, mean_supply),
      c(paste0(c("B", "C", "D"), "_iota_", suffix, "_G"),
        paste0("E_", suffix), paste0("sbar_", suffix, "_G"))
    )
  }

  model_solved$iota_specs <- list(
    nominal = issuance("dollar", model$mu_y0 + model$mu_pi0, model$mu_y1 + model$mu_pi1),
    ilb = issuance("pi", model$mu_y0, model$mu_y1)
  )
  model_solved
}

prepare_RE_NK3eq <- function(model) {
  # ============================================================
  # Baseline 3-equation New-Keynesian model
  #
  # State vector:
  # w_t = (x_t, x_{t-1}, pi_t, r_t, rstar_t, pistar_t)'
  #
  # Structural form:
  # H w_t = c + L w_{t-1} + F E_t(w_{t+1}) + G eps_t
  #
  # Solver form:
  # w_t = mu + Phi w_{t-1} + Psi0 E_t(w_{t+1}) + Psi1 E_{t-1}(w_t) + xi_t
  # xi_t = Sigma12 %*% eps_t
  #
  # Returned objects are exactly those needed by solve_RE_cpp():
  #   mu, Phi, Psi0, Psi1, Sigma12
  # ============================================================
  
  # ---------- 1. Read parameters ----------
  alpha_x       <- model$alpha_x
  alpha_r       <- model$alpha_r
  beta_pi       <- model$beta_pi
  kappa_x       <- model$kappa_x
  rho_r         <- model$rho_r
  phi_pi        <- model$phi_pi
  phi_x         <- model$phi_x
  rho_rstar     <- model$rho_rstar
  rho_pistar    <- model$rho_pistar
  mu_rstar      <- model$mu_rstar
  mu_pistar     <- model$mu_pistar
  sigma_x       <- model$sigma_x
  sigma_pi      <- model$sigma_pi
  sigma_r       <- model$sigma_r
  sigma_rstar   <- model$sigma_rstar
  sigma_pistar  <- model$sigma_pistar
  
  # ---------- 2. Basic checks ----------
  required_pars <- c(
    "alpha_x", "alpha_r", "beta_pi", "kappa_x",
    "rho_r", "phi_pi", "phi_x",
    "rho_rstar", "rho_pistar",
    "mu_rstar", "mu_pistar",
    "sigma_x", "sigma_pi", "sigma_r", "sigma_rstar", "sigma_pistar"
  )
  
  missing_pars <- setdiff(required_pars, names(model))
  if (length(missing_pars) > 0) {
    stop("Missing parameters in 'model': ",
         paste(missing_pars, collapse = ", "))
  }
  
  n <- 6L
  
  # ---------- 3. Build structural matrices ----------
  # State vector:
  # 1 x_t
  # 2 x_{t-1}
  # 3 pi_t
  # 4 r_t
  # 5 r*_t
  # 6 pi*_t
  
  H <- matrix(0, n, n)
  L <- matrix(0, n, n)
  F <- matrix(0, n, n)
  c_vec <- matrix(0, n, 1)
  G <- matrix(0, n, 5)
  
  # ----- IS curve -----
  # x_t = alpha_x E_t x_{t+1} + (1-alpha_x)x_{t-1}
  #       - alpha_r(r_t - E_t pi_{t+1} - r*_t) + sigma_x eps_t^x
  #
  # => x_t - (1-alpha_x)x_{t-1} + alpha_r r_t - alpha_r r*_t
  #    = alpha_x E_t x_{t+1} + alpha_r E_t pi_{t+1} + sigma_x eps_t^x
  H[1, ] <- c(1, -(1 - alpha_x), 0, alpha_r, -alpha_r, 0)
  # no lag term on RHS because x_{t-1} is itself in w_t
  L[1, ] <- c(0, 0, 0, 0, 0, 0)
  F[1, ] <- c(alpha_x, 0, alpha_r, 0, 0, 0)
  G[1, ] <- c(sigma_x, 0, 0, 0, 0)
  
  # ----- Lag identity for x_{t-1} -----
  # [w_t]_2 = [w_{t-1}]_1
  H[2, ] <- c(0, 1, 0, 0, 0, 0)
  L[2, ] <- c(1, 0, 0, 0, 0, 0)
  F[2, ] <- c(0, 0, 0, 0, 0, 0)
  G[2, ] <- c(0, 0, 0, 0, 0)
  
  # ----- Phillips curve -----
  # pi_t = beta_pi E_t pi_{t+1} + (1-beta_pi)pi_{t-1} + kappa_x x_t + sigma_pi eps_t^pi
  #
  # Since pi_{t-1} = [w_{t-1}]_3:
  # -kappa_x x_t + pi_t = (1-beta_pi)pi_{t-1} + beta_pi E_t pi_{t+1} + sigma_pi eps_t^pi
  H[3, ] <- c(-kappa_x, 0, 1, 0, 0, 0)
  L[3, ] <- c(0, 0, 1 - beta_pi, 0, 0, 0)
  F[3, ] <- c(0, 0, beta_pi, 0, 0, 0)
  G[3, ] <- c(0, sigma_pi, 0, 0, 0)
  
  # ----- Taylor rule -----
  # r_t = rho_r r_{t-1}
  #       + (1-rho_r)(r*_t + pi*_t + phi_pi(pi_t-pi*_t) + phi_x x_t)
  #       + sigma_r eps_t^r
  #
  # => -(1-rho_r)phi_x x_t - (1-rho_r)phi_pi pi_t + r_t
  #    -(1-rho_r)r*_t -(1-rho_r)(1-phi_pi)pi*_t
  #    = rho_r r_{t-1} + sigma_r eps_t^r
  H[4, ] <- c(
    -(1 - rho_r) * phi_x,
    0,
    -(1 - rho_r) * phi_pi,
    1,
    -(1 - rho_r),
    -(1 - rho_r) * (1 - phi_pi)
  )
  L[4, ] <- c(0, 0, 0, rho_r, 0, 0)
  F[4, ] <- c(0, 0, 0, 0, 0, 0)
  G[4, ] <- c(0, 0, sigma_r, 0, 0)
  
  # ----- Natural rate process -----
  # r*_t = (1-rho_rstar)mu_rstar + rho_rstar r*_{t-1} + sigma_rstar eps_t^{r*}
  H[5, ] <- c(0, 0, 0, 0, 1, 0)
  L[5, ] <- c(0, 0, 0, 0, rho_rstar, 0)
  F[5, ] <- c(0, 0, 0, 0, 0, 0)
  c_vec[5, 1] <- (1 - rho_rstar) * mu_rstar
  G[5, ] <- c(0, 0, 0, sigma_rstar, 0)
  
  # ----- Inflation target process -----
  # pi*_t = (1-rho_pistar)mu_pistar + rho_pistar pi*_{t-1} + sigma_pistar eps_t^{pi*}
  H[6, ] <- c(0, 0, 0, 0, 0, 1)
  L[6, ] <- c(0, 0, 0, 0, 0, rho_pistar)
  F[6, ] <- c(0, 0, 0, 0, 0, 0)
  c_vec[6, 1] <- (1 - rho_pistar) * mu_pistar
  G[6, ] <- c(0, 0, 0, 0, sigma_pistar)
  
  # ---------- 4. Convert to solver form ----------
  Hinv <- solve(H)
  
  mu    <- Hinv %*% c_vec
  Phi   <- Hinv %*% L
  Psi0  <- Hinv %*% F
  Psi1  <- matrix(0, n, n)
  Sigma12 <- Hinv %*% G
  
  # ---------- 5. Some diagnostics ----------
  Sigma_xi <- Sigma12 %*% t(Sigma12)
  
  state_names <- c("x", "x_lag", "pi", "r", "rstar", "pistar")
  shock_names <- c("eps_x", "eps_pi", "eps_r", "eps_rstar", "eps_pistar")
  
  colnames(H) <- state_names
  rownames(H) <- state_names
  
  colnames(L) <- state_names
  rownames(L) <- state_names
  
  colnames(F) <- state_names
  rownames(F) <- state_names
  
  colnames(Phi) <- state_names
  rownames(Phi) <- state_names
  
  colnames(Psi0) <- state_names
  rownames(Psi0) <- state_names
  
  colnames(Psi1) <- state_names
  rownames(Psi1) <- state_names
  
  colnames(G) <- shock_names
  rownames(G) <- state_names
  
  colnames(Sigma12) <- shock_names
  rownames(Sigma12) <- state_names
  
  rownames(c_vec) <- state_names
  rownames(mu) <- state_names
  rownames(Sigma_xi) <- state_names
  colnames(Sigma_xi) <- state_names
  
  # ---------- 6. Return ----------
  out <- list(
    mu = mu,
    Phi = Phi,
    Psi0 = Psi0,
    Psi1 = Psi1,
    Sigma12 = Sigma12,
    H = H,
    L = L,
    F = F,
    G = G,
    c = c_vec,
    Sigma_xi = Sigma_xi,
    state_names = state_names,
    shock_names = shock_names
  )
  
  return(out)
}


simulate_RE_NK3eq <- function(sol, T, w0 = NULL, shocks = NULL, burnin = 0) {
  # ============================================================
  # Simulate the solved RE model
  #
  # Law of motion:
  # w_t = mu_tilde + Phi_tilde w_{t-1} + Sigma12_tilde eps_t
  #
  # Inputs
  # ------
  # sol    : output of solve_RE_cpp()
  # T      : number of kept simulated observations
  # w0     : optional initial state vector (6 x 1 or length 6)
  #          default = unconditional mean if it exists
  # shocks : optional matrix of shocks, dimension (T + burnin) x k
  #          if NULL, shocks are drawn as iid N(0, I_k)
  # burnin : number of initial observations discarded
  #
  # Output
  # ------
  # A list with:
  #   states      : simulated state matrix, dimension T x 6
  #   shocks      : shocks actually used, dimension T x k
  #   states_full : full simulation including burnin
  #   state_names : names of state variables
  # ============================================================
  
  # ---------- 1. Extract solved objects ----------
  mu <- sol$mu_tilde
  Phi <- sol$Phi_tilde
  Sigma12 <- sol$Sigma12_tilde
  
  # Force matrix format
  mu <- as.matrix(mu)
  Phi <- as.matrix(Phi)
  Sigma12 <- as.matrix(Sigma12)
  
  n <- nrow(Phi)
  k <- ncol(Sigma12)
  TT <- T + burnin
  
  if (ncol(Phi) != n) stop("Phi_tilde must be square.")
  if (nrow(mu) != n) stop("mu_tilde has incompatible dimension.")
  if (ncol(mu) != 1) mu <- matrix(mu, nrow = n, ncol = 1)
  if (nrow(Sigma12) != n) stop("Sigma12_tilde has incompatible number of rows.")
  
  # ---------- 2. Initial condition ----------
  # Default: unconditional mean wbar = (I - Phi)^(-1) mu
  if (is.null(w0)) {
    I_n <- diag(n)
    w0 <- tryCatch(
      solve(I_n - Phi, mu),
      error = function(e) matrix(0, n, 1)
    )
  } else {
    w0 <- as.matrix(w0)
    if (length(w0) != n) stop("w0 must have length ", n, ".")
    w0 <- matrix(w0, nrow = n, ncol = 1)
  }
  
  # ---------- 3. Shock matrix ----------
  if (is.null(shocks)) {
    shocks <- matrix(rnorm(TT * k), nrow = TT, ncol = k)
  } else {
    shocks <- as.matrix(shocks)
    if (nrow(shocks) != TT) {
      stop("shocks must have ", TT, " rows (T + burnin).")
    }
    if (ncol(shocks) != k) {
      stop("shocks must have ", k, " columns.")
    }
  }
  
  # ---------- 4. Simulate ----------
  W <- matrix(NA_real_, nrow = TT, ncol = n)
  w_prev <- w0
  
  for (t in 1:TT) {
    eps_t <- matrix(shocks[t, ], ncol = 1)
    w_t <- mu + Phi %*% w_prev + Sigma12 %*% eps_t
    W[t, ] <- as.numeric(w_t)
    w_prev <- w_t
  }
  
  # ---------- 5. Keep post-burnin sample ----------
  W_keep <- W[(burnin + 1):TT, , drop = FALSE]
  E_keep <- shocks[(burnin + 1):TT, , drop = FALSE]
  
  state_names <- c("x", "x_lag", "pi", "r", "rstar", "pistar")
  shock_names <- c("eps_x", "eps_pi", "eps_r", "eps_rstar", "eps_pistar")
  
  colnames(W) <- state_names
  colnames(W_keep) <- state_names
  colnames(E_keep) <- shock_names
  
  # ---------- 6. Convenient data frame ----------
  sim_df <- data.frame(
    t = 1:T,
    x      = W_keep[, 1],
    x_lag  = W_keep[, 2],
    pi     = W_keep[, 3],
    r      = W_keep[, 4],
    rstar  = W_keep[, 5],
    pistar = W_keep[, 6]
  )
  
  return(list(
    states = W_keep,
    shocks = E_keep,
    states_full = W,
    sim_df = sim_df,
    state_names = state_names,
    shock_names = shock_names,
    w0 = w0
  ))
}


inv_logistic_bounded <- function(x, lower, upper) {
  if (any(x <= lower) || any(x >= upper)) {
    stop("All parameter values must satisfy lower < value < upper.")
  }
  log((x - lower) / (upper - x))
}

logistic_bounded <- function(z, lower, upper) {
  lower + (upper - lower) / (1 + exp(-z))
}

make_param_matrix <- function(model) {
  # model is the named list of initial parameter values
  
  par_names <- names(model)
  par_values <- unlist(model, use.names = TRUE)
  
  lower <- c(
    alpha_x      = 0.001,
    alpha_r      = 0.001,
    beta_pi      = 0.001,
    kappa_x      = 0.001,
    rho_r        = 0.001,
    phi_pi       = 0.001,
    phi_x        = 0.001,
    rho_rstar    = 0.9,
    rho_pistar   = 0.9,
    mu_rstar     = -0.050,
    mu_pistar    = -0.050,
    sigma_x      = 0.0001,
    sigma_pi     = 0.0001,
    sigma_r      = 0.0001,
    sigma_rstar  = 0.0001,
    sigma_pistar = 0.0001
  )
  
  upper <- c(
    alpha_x      = 0.95,
    alpha_r      = 1.000,
    beta_pi      = 0.99,
    kappa_x      = 1.000,
    rho_r        = 0.99,
    phi_pi       = 3.000,
    phi_x        = 3.000,
    rho_rstar    = 0.99,
    rho_pistar   = 0.99,
    mu_rstar     = 0.050,
    mu_pistar    = 0.100,
    sigma_x      = 0.05,
    sigma_pi     = 0.05,
    sigma_r      = 0.05,
    sigma_rstar  = 0.05,
    sigma_pistar = 0.05
  )
  
  lower <- lower[par_names]
  upper <- upper[par_names]
  
  value_tilde <- inv_logistic_bounded(
    x = par_values,
    lower = lower,
    upper = upper
  )
  
  param_matrix <- cbind(
    value = par_values,
    lower = lower,
    upper = upper,
    value_tilde = value_tilde
  )
  
  return(param_matrix)
}



logistic_fct <- function(mean_over_H, # mean of loadings across maturities
                         location, # location of inflexion point
                         start, # value for h=1
                         slope, # gradient at inflexion point
                         H # max maturity
                         ){
  
  hgrid <- 1:H
  aux1 <- exp(slope*(hgrid-location))/(1+exp(slope*(hgrid-location))) - .5
  aux2 <- exp(slope*(1-location))/(1+exp(slope*(1-location))) - .5
  b <- (mean_over_H - start)/(1/H * sum(aux1) - aux2)
  
  a <- start - b * aux2
  
  loadings  <- a + b * aux1
  
  return(loadings)
}
