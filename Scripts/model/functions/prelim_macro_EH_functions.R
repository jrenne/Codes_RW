# ==============================================================================
# Preliminary macro block estimated with expectations-hypothesis nominal yields
#
# State:
#   m_t = (L_t, S_t, C_t, pi_t)'
#
# Observations:
#   dy_t        = mu_y0 + mu_y1' m_t + measurement error
#   inflation_t = pi_t + measurement error
#   y^$_{t,h}   = -B^$_h / h - A^$_h m_t / h + measurement error
#   surveys      = model-implied average future inflation and GDP growth
#
# Role in the complete-model workflow:
#   The resulting .Rda file is not the final model. It is a preliminary
#   macro calibration/initialization block. Later, its pars_hat object should be
#   translated into make_complete_model_default_spec(), mainly through
#   spec$macro, spec$gdp_growth, spec$state_sd, and short-rate/inflation means.
#
# GDP-growth discipline:
#   The benchmark run uses RGDP1 to discipline the expected path of GDP growth;
#   the generic helper also supports RGDP10 when requested. The optional
#   constrain_dy_variance argument is kept only as a robustness device.
#
# Units:
#   all rates and growth rates are quarterly decimals.
# ==============================================================================

library(optimx)

source("Scripts/model/functions/functions_matrix.R")
source("Scripts/model/functions/macro_dynamics_parameterization.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")
Rcpp::sourceCpp("Scripts/model/functions/functions_kalman.cpp")

yield_column_from_quarters <- function(prefix, h, freq = 4) {
  if (h %% freq != 0) {
    stop("Yield data columns are annual maturities; requested h = ", h,
         " quarters is not an integer number of years.", call. = FALSE)
  }
  sprintf("%s%02d", prefix, h / freq)
}

load_prelim_macro_EH_data <- function(file = "Data/macro_data.Rda",
                                      yield_maturities =
                                        c(4L, 8L, 20L, 40L, 80L, 120L),
                                      tips_yield_maturities = c(20L, 40L, 80L),
                                      inflation_forecast_horizons = c(CPI1_quarterly = 4L,
                                                                      CPI10_quarterly = 40L),
                                      gdp_growth_forecast_horizons = c(RGDP1_quarterly = 4L,
                                                                       RGDP10_quarterly = 40L),
                                      first_date = NULL,
                                      last_date = NULL,
                                      remove_covid_gdp_outliers = TRUE,
                                      covid_gdp_outlier_dates = as.Date(c("2020-04-01", "2020-07-01")),
                                      freq = 4) {
  env <- new.env(parent = emptyenv())
  load(file, envir = env)
  DATA <- env$DATA
  DATA$date <- as.Date(DATA$date)
  
  yield_cols <- vapply(
    yield_maturities,
    yield_column_from_quarters,
    character(1),
    prefix = "SVENY",
    freq = freq
  )
  tips_yield_cols <- vapply(
    tips_yield_maturities,
    yield_column_from_quarters,
    character(1),
    prefix = "TIPSY",
    freq = freq
  )
  missing_cols <- setdiff(c("date", "dy", "pi", "DTB3", yield_cols), colnames(DATA))
  if (length(missing_cols) > 0) {
    stop("Missing column(s) in ", file, ": ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  missing_tips_cols <- setdiff(tips_yield_cols, colnames(DATA))
  if (length(missing_tips_cols) > 0) {
    message("Missing TIPS yield column(s): ",
            paste(missing_tips_cols, collapse = ", "),
            ". Corresponding observations will be NaN.")
  }
  
  inflation_forecast_columns <- c(
    CPI1_quarterly = "CPI1",
    CPI10_quarterly = "CPI10"
  )
  inflation_forecast_names <- names(inflation_forecast_horizons)
  missing_inflation_forecast <- setdiff(
    inflation_forecast_columns[inflation_forecast_names],
    colnames(DATA)
  )
  if (length(missing_inflation_forecast) > 0) {
    message("Missing inflation forecast column(s): ",
            paste(missing_inflation_forecast, collapse = ", "),
            ". Corresponding observations will be NaN.")
  }
  
  gdp_growth_forecast_columns <- c(
    RGDP1_quarterly = "RGDP1",
    RGDP10_quarterly = "RGDP10"
  )
  gdp_growth_forecast_names <- names(gdp_growth_forecast_horizons)
  missing_gdp_growth_forecast <- setdiff(
    gdp_growth_forecast_columns[gdp_growth_forecast_names],
    colnames(DATA)
  )
  if (length(missing_gdp_growth_forecast) > 0) {
    message("Missing GDP-growth forecast column(s): ",
            paste(missing_gdp_growth_forecast, collapse = ", "),
            ". Corresponding observations will be NaN.")
  }
  
  keep <- complete.cases(DATA[, c("date", "dy", "pi", "DTB3", yield_cols)])
  if (!is.null(first_date)) {
    keep <- keep & DATA$date >= as.Date(first_date)
  }
  if (!is.null(last_date)) {
    keep <- keep & DATA$date <= as.Date(last_date)
  }
  if (remove_covid_gdp_outliers) {
    keep <- keep & !(DATA$date %in% covid_gdp_outlier_dates)
  }
  
  DATA <- DATA[keep, , drop = FALSE]
  
  tips_matrix <- matrix(NaN, nrow = nrow(DATA), ncol = length(tips_yield_maturities))
  colnames(tips_matrix) <- paste0("y_pi_h", tips_yield_maturities)
  for (j in seq_along(tips_yield_maturities)) {
    if (tips_yield_cols[j] %in% colnames(DATA)) {
      tips_matrix[, j] <- DATA[[tips_yield_cols[j]]] / freq / 100
    }
  }
  
  inflation_forecast_matrix <- matrix(
    NaN,
    nrow = nrow(DATA),
    ncol = length(inflation_forecast_horizons)
  )
  colnames(inflation_forecast_matrix) <- inflation_forecast_names
  for (j in seq_along(inflation_forecast_names)) {
    data_col <- inflation_forecast_columns[[inflation_forecast_names[j]]]
    if (!is.null(data_col) && data_col %in% colnames(DATA)) {
      inflation_forecast_matrix[, j] <- DATA[[data_col]] / freq / 100
    }
  }
  
  gdp_growth_forecast_matrix <- matrix(
    NaN,
    nrow = nrow(DATA),
    ncol = length(gdp_growth_forecast_horizons)
  )
  colnames(gdp_growth_forecast_matrix) <- gdp_growth_forecast_names
  for (j in seq_along(gdp_growth_forecast_names)) {
    data_col <- gdp_growth_forecast_columns[[gdp_growth_forecast_names[j]]]
    if (!is.null(data_col) && data_col %in% colnames(DATA)) {
      gdp_growth_forecast_matrix[, j] <- DATA[[data_col]] / freq / 100
    }
  }
  
  Y <- cbind(
    dy = DATA$dy,
    inflation = DATA$pi,
    r_short = DATA$DTB3 / freq / 100,
    sapply(yield_cols, function(col) DATA[[col]] / freq / 100),
    tips_matrix,
    inflation_forecast_matrix,
    gdp_growth_forecast_matrix
  )
  colnames(Y) <- c(
    "dy",
    "inflation",
    "r_short",
    paste0("y_dollar_h", yield_maturities),
    paste0("y_pi_h", tips_yield_maturities),
    inflation_forecast_names,
    gdp_growth_forecast_names
  )
  Y[is.na(Y)] <- NaN
  
  list(
    Y = as.matrix(Y),
    dates = DATA$date,
    yield_maturities = as.integer(yield_maturities),
    tips_yield_maturities = as.integer(tips_yield_maturities),
    inflation_forecast_horizons = inflation_forecast_horizons,
    gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
    yield_columns = yield_cols,
    tips_yield_columns = tips_yield_cols,
    units = c(dy = "quarterly_decimal",
              inflation = "quarterly_decimal",
              r_short = "quarterly_decimal",
              stats::setNames(rep("quarterly_decimal", length(yield_maturities)),
                              paste0("y_dollar_h", yield_maturities)),
              stats::setNames(rep("quarterly_decimal", length(tips_yield_maturities)),
                              paste0("y_pi_h", tips_yield_maturities)),
              stats::setNames(rep("quarterly_decimal", length(inflation_forecast_horizons)),
                              inflation_forecast_names),
              stats::setNames(rep("quarterly_decimal", length(gdp_growth_forecast_horizons)),
                              gdp_growth_forecast_names))
  )
}

pack_theta_prelim_macro_EH <- function(pars,
                                       macro_phi_bounds = c(-0.995, 0.995),
                                       macro_phi_S_upper = Inf,
                                       macro_phi_C_upper = Inf,
                                       macro_phi_pi_upper = Inf) {
  c(
    pack_macro_dynamics_params(
      pars,
      phi_bounds = macro_phi_bounds,
      phi_S_upper = macro_phi_S_upper,
      phi_C_upper = macro_phi_C_upper,
      phi_pi_upper = macro_phi_pi_upper
    ),
    pars$pi_bar,
    pars$delta_0,
    pars$mu_y0,
    pars$mu_y1,
    log(pars$state_sd)
  )
}

unpack_theta_prelim_macro_EH <- function(theta,
                                         macro_phi_bounds = c(-0.995, 0.995),
                                         macro_phi_S_upper = Inf,
                                         macro_phi_C_upper = Inf,
                                         macro_phi_pi_upper = Inf) {
  if (length(theta) != 19) {
    stop("theta must have length 19.", call. = FALSE)
  }
  state_names <- c("L", "S", "C", "pi")
  macro <- unpack_macro_dynamics_params(
    theta[1:8],
    phi_bounds = macro_phi_bounds,
    phi_S_upper = macro_phi_S_upper,
    phi_C_upper = macro_phi_C_upper,
    phi_pi_upper = macro_phi_pi_upper
  )
  
  c(
    macro,
    list(
    pi_bar = theta[9],
    delta_0 = theta[10],
    mu_y0 = theta[11],
    mu_y1 = stats::setNames(theta[11 + seq_along(state_names)], state_names),
    state_sd = stats::setNames(exp(theta[16:19]), state_names)
    )
  )
}

make_initial_theta_prelim_macro_EH <- function(Y,
                                               macro_phi_bounds = c(-0.995, 0.995),
                                               macro_phi_S_upper = Inf,
                                               macro_phi_C_upper = Inf,
                                               macro_phi_pi_upper = Inf) {
  pi_bar <- mean(Y[, "inflation"], na.rm = TRUE)
  dy_bar <- mean(Y[, "dy"], na.rm = TRUE)
  y1 <- if ("r_short" %in% colnames(Y)) {
    mean(Y[, "r_short"], na.rm = TRUE)
  } else if ("y_dollar_h4" %in% colnames(Y)) {
    mean(Y[, "y_dollar_h4"], na.rm = TRUE)
  } else {
    mean(Y[, grep("^y_dollar", colnames(Y))[1]], na.rm = TRUE)
  }
  
  pars <- list(
    phi_L = 0.97,
    phi_S = 0.70,
    phi_C = 0.60,
    phi_SC = 0.05,
    phi_pi = 0.60,
    gamma_L = 0.40,
    gamma_S = 0.05,
    gamma_C = -0.02,
    pi_bar = pi_bar,
    delta_0 = y1,
    mu_y0 = dy_bar,
    mu_y1 = c(L = 0, S = 1, C = 1, pi = 0),
    state_sd = c(L = 0.003, S = 0.003, C = 0.003, pi = 0.003)
  )
  pack_theta_prelim_macro_EH(
    pars,
    macro_phi_bounds = macro_phi_bounds,
    macro_phi_S_upper = macro_phi_S_upper,
    macro_phi_C_upper = macro_phi_C_upper,
    macro_phi_pi_upper = macro_phi_pi_upper
  )
}

make_prelim_macro_fixed_bars <- function(Y,
                                         use_inflation = TRUE,
                                         use_short_rate = TRUE,
                                         inflation_anchor_name = "inflation",
                                         inflation_target_ann = NULL,
                                         short_rate_target_ann = NULL,
                                         freq = 4) {
  out <- list(pi_bar = NULL, delta_0 = NULL)
  if (isTRUE(use_inflation) && !is.null(inflation_target_ann) &&
      is.finite(inflation_target_ann)) {
    out$pi_bar <- inflation_target_ann / freq
  } else if (isTRUE(use_inflation) && inflation_anchor_name %in% colnames(Y)) {
    pi_bar <- mean(Y[, inflation_anchor_name], na.rm = TRUE)
    if (is.finite(pi_bar)) {
      out$pi_bar <- pi_bar
    }
  }
  if (isTRUE(use_short_rate) && !is.null(short_rate_target_ann) &&
      is.finite(short_rate_target_ann)) {
    out$delta_0 <- short_rate_target_ann / freq
  } else if (isTRUE(use_short_rate) && "r_short" %in% colnames(Y)) {
    delta_0 <- mean(Y[, "r_short"], na.rm = TRUE)
    if (is.finite(delta_0)) {
      out$delta_0 <- delta_0
    }
  }
  out
}

apply_prelim_macro_fixed_bars <- function(theta, fixed_bars = NULL) {
  if (is.null(fixed_bars)) {
    return(theta)
  }
  theta <- as.numeric(theta)
  if (!is.null(fixed_bars$pi_bar) && is.finite(fixed_bars$pi_bar)) {
    theta[9] <- fixed_bars$pi_bar
  }
  if (!is.null(fixed_bars$delta_0) && is.finite(fixed_bars$delta_0)) {
    theta[10] <- fixed_bars$delta_0
  }
  theta
}

make_prelim_macro_EH_model <- function(theta,
                                       H = 40,
                                       dy_variance_target = NULL,
                                       dy_meas_sd = 0,
                                       macro_phi_bounds = c(-0.995, 0.995),
                                       macro_phi_S_upper = Inf,
                                       macro_phi_C_upper = Inf,
                                       macro_phi_pi_upper = Inf,
                                       fixed_bars = NULL) {
  theta <- apply_prelim_macro_fixed_bars(theta, fixed_bars)
  pars <- unpack_theta_prelim_macro_EH(
    theta,
    macro_phi_bounds = macro_phi_bounds,
    macro_phi_S_upper = macro_phi_S_upper,
    macro_phi_C_upper = macro_phi_C_upper,
    macro_phi_pi_upper = macro_phi_pi_upper
  )
  state_names <- c("L", "S", "C", "pi")
  n <- length(state_names)
  
  Phi <- matrix(0, n, n, dimnames = list(state_names, state_names))
  Phi["L", "L"] <- pars$phi_L
  Phi["S", "S"] <- pars$phi_S
  Phi["S", "C"] <- pars$phi_SC
  Phi["C", "C"] <- pars$phi_C
  Phi["pi", "L"] <- pars$gamma_L
  Phi["pi", "S"] <- pars$gamma_S
  Phi["pi", "C"] <- pars$gamma_C
  Phi["pi", "pi"] <- pars$phi_pi
  
  if (max(Mod(eigen(Phi, only.values = TRUE)$values)) >= 0.999) {
    return(NULL)
  }
  
  mu <- rep(0, n)
  names(mu) <- state_names
  mu["pi"] <- (1 - pars$phi_pi) * pars$pi_bar
  
  Sigma <- diag(pars$state_sd^2, nrow = n, ncol = n)
  dimnames(Sigma) <- list(state_names, state_names)
  
  if (!is.null(dy_variance_target)) {
    Vw <- matrix(
      solve(diag(n^2) - kronecker(Phi, Phi), as.vector(Sigma)),
      nrow = n,
      ncol = n
    )
    raw_mu_y1 <- pars$mu_y1
    target_signal_var <- dy_variance_target - dy_meas_sd^2
    raw_signal_var <- as.numeric(t(raw_mu_y1) %*% Vw %*% raw_mu_y1)
    
    if (!is.finite(target_signal_var) || target_signal_var <= 0) {
      stop("The dy variance target must exceed the dy measurement-error variance.",
           call. = FALSE)
    }
    if (!is.finite(raw_signal_var) || raw_signal_var <= 0) {
      return(NULL)
    }
    
    pars$mu_y1_raw <- raw_mu_y1
    pars$mu_y1_scale <- sqrt(target_signal_var / raw_signal_var)
    pars$mu_y1 <- pars$mu_y1_scale * raw_mu_y1
  } else {
    pars$mu_y1_raw <- pars$mu_y1
    pars$mu_y1_scale <- 1
  }
  
  a1 <- rep(0, n)
  names(a1) <- state_names
  a1[c("L", "S")] <- -1
  
  mu_pi1 <- rep(0, n)
  names(mu_pi1) <- state_names
  mu_pi1["pi"] <- 1
  
  list(
    mu = matrix(mu, ncol = 1),
    Phi = Phi,
    Sigma = Sigma,
    mu_pi0 = 0,
    mu_pi1 = matrix(mu_pi1, ncol = 1),
    mu_y0 = pars$mu_y0,
    mu_y1 = matrix(pars$mu_y1, ncol = 1),
    H = H,
    a1 = matrix(a1, ncol = 1),
    b1 = -pars$delta_0,
    parameters = pars
  )
}

build_SS_prelim_macro_EH <- function(Y,
                                     theta,
                                     yield_maturities,
                                     tips_yield_maturities = integer(0),
                                     inflation_forecast_horizons = integer(0),
                                     gdp_growth_forecast_horizons = integer(0),
                                     meas_sd,
                                     H = max(yield_maturities),
                                     constrain_dy_variance = TRUE,
                                     macro_phi_bounds = c(-0.995, 0.995),
                                     macro_phi_S_upper = Inf,
                                     macro_phi_C_upper = Inf,
                                     macro_phi_pi_upper = Inf,
                                     fixed_bars = NULL) {
  dy_variance_target <- if (constrain_dy_variance) {
    stats::var(Y[, "dy"], na.rm = TRUE)
  } else {
    NULL
  }
  
  model <- make_prelim_macro_EH_model(
    theta,
    H = H,
    dy_variance_target = dy_variance_target,
    dy_meas_sd = meas_sd[["dy"]],
    macro_phi_bounds = macro_phi_bounds,
    macro_phi_S_upper = macro_phi_S_upper,
    macro_phi_C_upper = macro_phi_C_upper,
    macro_phi_pi_upper = macro_phi_pi_upper,
    fixed_bars = fixed_bars
  )
  if (is.null(model)) {
    return(NULL)
  }
  
  bonds <- initialize_ph_bonds_eh(model)
  n <- length(model$mu)
  state_names <- rownames(model$Phi)
  T_obs <- nrow(Y)
  
  G <- matrix(0, nrow = ncol(Y), ncol = n)
  rownames(G) <- colnames(Y)
  colnames(G) <- state_names
  mu_obs <- numeric(ncol(Y))
  names(mu_obs) <- colnames(Y)
  
  G["dy", ] <- model$mu_y1
  mu_obs["dy"] <- model$mu_y0
  
  G["inflation", ] <- model$mu_pi1
  mu_obs["inflation"] <- model$mu_pi0

  G["r_short", ] <- -model$a1
  mu_obs["r_short"] <- -model$b1
  
  for (h in yield_maturities) {
    obs_name <- paste0("y_dollar_h", h)
    G[obs_name, ] <- -bonds$A_dollar[h, ] / h
    mu_obs[obs_name] <- -as.numeric(bonds$B_dollar[h]) / h
  }
  
  for (h in tips_yield_maturities) {
    obs_name <- paste0("y_pi_h", h)
    if (obs_name %in% rownames(G)) {
      G[obs_name, ] <- -bonds$A_pi[h, ] / h
      mu_obs[obs_name] <- -as.numeric(bonds$B_pi[h]) / h
    }
  }
  
  if (length(inflation_forecast_horizons) > 0) {
    h_vec <- unique(as.integer(inflation_forecast_horizons))
    h_obj <- calc_mu_Phi_h_cpp(
      mu = matrix(model$mu, ncol = 1),
      Phi = model$Phi,
      Hvector = h_vec
    )
    idx_h <- function(h) which(h_vec == as.integer(h))
    c_pi <- matrix(model$mu_pi1, nrow = 1)
    
    for (obs_name in names(inflation_forecast_horizons)) {
      h <- as.integer(inflation_forecast_horizons[[obs_name]])
      if (obs_name %in% rownames(G)) {
        j <- idx_h(h)
        G[obs_name, ] <- (c_pi %*% h_obj$Phi_h[, , j]) / h
        mu_obs[obs_name] <- model$mu_pi0 +
          as.numeric(c_pi %*% h_obj$mu_h[, j]) / h
      }
    }
  }
  
  if (length(gdp_growth_forecast_horizons) > 0) {
    h_vec <- unique(as.integer(gdp_growth_forecast_horizons))
    h_obj <- calc_mu_Phi_h_cpp(
      mu = matrix(model$mu, ncol = 1),
      Phi = model$Phi,
      Hvector = h_vec
    )
    idx_h <- function(h) which(h_vec == as.integer(h))
    c_y <- matrix(model$mu_y1, nrow = 1)
    
    for (obs_name in names(gdp_growth_forecast_horizons)) {
      h <- as.integer(gdp_growth_forecast_horizons[[obs_name]])
      if (obs_name %in% rownames(G)) {
        j <- idx_h(h)
        G[obs_name, ] <- (c_y %*% h_obj$Phi_h[, , j]) / h
        mu_obs[obs_name] <- model$mu_y0 +
          as.numeric(c_y %*% h_obj$mu_h[, j]) / h
      }
    }
  }
  
  sd_obs <- meas_sd[colnames(Y)]
  if (any(!is.finite(sd_obs)) || any(sd_obs <= 0)) {
    stop("meas_sd must contain positive values for all columns of Y.",
         call. = FALSE)
  }
  
  init <- make_prelim_macro_initial_distribution(model)
  
  list(
    H = model$Phi,
    N = t(chol(model$Sigma)),
    G = G,
    M = diag(sd_obs, nrow = ncol(Y), ncol = ncol(Y)),
    Sigma_0 = init$Sigma_0,
    rho_0 = matrix(init$rho_0, ncol = 1),
    mu_t = matrix(rep(mu_obs, each = T_obs), nrow = T_obs, byrow = FALSE),
    nu_t = matrix(rep(as.numeric(model$mu), each = T_obs), nrow = T_obs, byrow = FALSE),
    model = model,
    bonds = bonds,
    measurement_names = colnames(Y),
    state_names = state_names
  )
}

make_prelim_macro_initial_distribution <- function(model) {
  mu <- as.numeric(model$mu)
  Phi <- model$Phi
  Sigma <- model$Sigma
  n <- length(mu)
  
  Ew <- as.numeric(solve(diag(n) - Phi, mu))
  Vw <- matrix(
    solve(diag(n^2) - kronecker(Phi, Phi), as.vector(Sigma)),
    nrow = n,
    ncol = n
  )
  Vw <- 0.5 * (Vw + t(Vw))
  names(Ew) <- names(model$mu)
  
  list(rho_0 = Ew, Sigma_0 = Vw)
}

loglik_prelim_macro_EH <- function(theta,
                                   Y,
                                   yield_maturities,
                                   tips_yield_maturities = integer(0),
                                   inflation_forecast_horizons = integer(0),
                                   gdp_growth_forecast_horizons = integer(0),
                                   meas_sd,
                                   H = max(c(yield_maturities, tips_yield_maturities)),
                                   constrain_dy_variance = TRUE,
                                   macro_phi_bounds = c(-0.995, 0.995),
                                   macro_phi_S_upper = Inf,
                                   macro_phi_C_upper = Inf,
                                   macro_phi_pi_upper = Inf,
                                   fixed_bars = NULL) {
  theta <- apply_prelim_macro_fixed_bars(theta, fixed_bars)
  StateSpace <- tryCatch(
    build_SS_prelim_macro_EH(
      Y = Y,
      theta = theta,
      yield_maturities = yield_maturities,
      tips_yield_maturities = tips_yield_maturities,
      inflation_forecast_horizons = inflation_forecast_horizons,
      gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
      meas_sd = meas_sd,
      H = H,
      constrain_dy_variance = constrain_dy_variance,
      macro_phi_bounds = macro_phi_bounds,
      macro_phi_S_upper = macro_phi_S_upper,
      macro_phi_C_upper = macro_phi_C_upper,
      macro_phi_pi_upper = macro_phi_pi_upper,
      fixed_bars = fixed_bars
    ),
    error = function(e) NULL
  )
  if (is.null(StateSpace)) {
    return(1e12)
  }
  
  out <- tryCatch(
    KF_filter_cpp(as.matrix(Y), StateSpace),
    error = function(e) NULL
  )
  if (is.null(out) || !is.finite(out$loglik)) {
    return(1e12)
  }
  
  -out$loglik
}

estimate_prelim_macro_EH <- function(theta_init,
                                     Y,
                                     yield_maturities,
                                     tips_yield_maturities = integer(0),
                                     inflation_forecast_horizons = integer(0),
                                     gdp_growth_forecast_horizons = integer(0),
                                     meas_sd,
                                     H = max(c(yield_maturities, tips_yield_maturities)),
                                     constrain_dy_variance = TRUE,
                                     macro_phi_bounds = c(-0.995, 0.995),
                                     macro_phi_S_upper = Inf,
                                     macro_phi_C_upper = Inf,
                                     macro_phi_pi_upper = Inf,
                                     fixed_bars = NULL,
                                     estimate = TRUE,
                                     nb_loops = 1,
                                     methods = c("nlminb"),
                                     maxit = c(nlminb = 300)) {
  theta <- theta_init
  theta <- apply_prelim_macro_fixed_bars(theta, fixed_bars)
  optim_history <- list()
  
  if (!estimate || nb_loops <= 0) {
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
      
      value_before <- loglik_prelim_macro_EH(
        theta,
        Y = Y,
        yield_maturities = yield_maturities,
        tips_yield_maturities = tips_yield_maturities,
        inflation_forecast_horizons = inflation_forecast_horizons,
        gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
        meas_sd = meas_sd,
        H = H,
        constrain_dy_variance = constrain_dy_variance,
        macro_phi_bounds = macro_phi_bounds,
        macro_phi_S_upper = macro_phi_S_upper,
        macro_phi_C_upper = macro_phi_C_upper,
        macro_phi_pi_upper = macro_phi_pi_upper,
        fixed_bars = fixed_bars
      )
      message("Starting ", method, " with maxit = ", method_maxit,
              "; current objective = ", round(value_before, 4))
      
      res.optim <- optimx(
        par = theta,
        fn = loglik_prelim_macro_EH,
        Y = Y,
        yield_maturities = yield_maturities,
        tips_yield_maturities = tips_yield_maturities,
        inflation_forecast_horizons = inflation_forecast_horizons,
        gdp_growth_forecast_horizons = gdp_growth_forecast_horizons,
        meas_sd = meas_sd,
        H = H,
        constrain_dy_variance = constrain_dy_variance,
        macro_phi_bounds = macro_phi_bounds,
        macro_phi_S_upper = macro_phi_S_upper,
        macro_phi_C_upper = macro_phi_C_upper,
        macro_phi_pi_upper = macro_phi_pi_upper,
        fixed_bars = fixed_bars,
        method = method,
        control = list(trace = TRUE, maxit = method_maxit, kkt = FALSE)
      )
      
      value <- suppressWarnings(as.numeric(res.optim$value[1]))
      message("--- Objective after ", method, ": ", round(value, 4), " ---")
      theta <- c(as.matrix(res.optim)[seq_along(theta)])
      theta <- apply_prelim_macro_fixed_bars(theta, fixed_bars)
      optim_history[[length(optim_history) + 1]] <- res.optim
    }
  }
  
  list(theta = theta, optim_history = optim_history)
}

make_prelim_macro_meas_sd <- function(Y,
                                      sd_dy = 0.002,
                                      sd_inflation = 0.001,
                                      sd_short_rate = 0.001,
                                      sd_yields = 0.001,
                                      sd_tips_yields = 0.0015,
                                      sd_inflation_forecasts = 0.001,
                                      sd_gdp_growth_forecasts = 0.002,
                                      sd_dy_floor_share = 0.25) {
  sd_dy_floor <- sd_dy_floor_share * stats::sd(Y[, "dy"], na.rm = TRUE)
  sd_dy_used <- max(sd_dy, sd_dy_floor, na.rm = TRUE)
  
  out <- c(
    dy = sd_dy_used,
    inflation = sd_inflation,
    r_short = sd_short_rate,
    stats::setNames(rep(sd_yields, sum(grepl("^y_dollar", colnames(Y)))),
                    grep("^y_dollar", colnames(Y), value = TRUE)),
    stats::setNames(rep(sd_tips_yields, sum(grepl("^y_pi", colnames(Y)))),
                    grep("^y_pi", colnames(Y), value = TRUE)),
    stats::setNames(rep(sd_inflation_forecasts,
                        sum(colnames(Y) %in% c("CPI1_quarterly", "CPI10_quarterly"))),
                    colnames(Y)[colnames(Y) %in% c("CPI1_quarterly", "CPI10_quarterly")]),
    stats::setNames(rep(sd_gdp_growth_forecasts,
                        sum(colnames(Y) %in% c("RGDP1_quarterly", "RGDP10_quarterly"))),
                    colnames(Y)[colnames(Y) %in% c("RGDP1_quarterly", "RGDP10_quarterly")])
  )
  out[colnames(Y)]
}

plot_prelim_macro_EH_fit <- function(Y,
                                     dates,
                                     KF_out,
                                     output_file = "Results/figures/model/prelim_macro_EH_fit.pdf",
                                     type = c("predicted", "updated")) {
  type <- match.arg(type)
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 11, height = 8.5)
  on.exit(dev.off(), add = TRUE)
  
  n_panels <- ncol(Y)
  n_rows <- ceiling(n_panels / 2)
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  par(mfrow = c(n_rows, 2), mar = c(3, 3, 2, 1))
  
  for (j in seq_len(ncol(Y))) {
    y_data <- Y[, j]
    y_fit <- fitted[, j]
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    
    plot(dates, y_data, type = "l", lwd = 1.5, col = "black",
         xlab = "", ylab = "",
         main = paste0(colnames(Y)[j], " (", type, ")"),
         ylim = yy)
    lines(dates, y_fit, lwd = 1.5, col = "red")
    abline(h = 0, col = "gray80", lty = 3)
    legend("topright", legend = c("data", type),
           col = c("black", "red"), lty = 1, lwd = 1.5, bty = "n")
  }
  
  invisible(output_file)
}

plot_prelim_macro_EH_yield_loadings <- function(StateSpace,
                                                freq = 4,
                                                maturity_max = NULL,
                                                main = "Preliminary macro EH yield loadings") {
  bonds <- StateSpace$bonds
  if (is.null(bonds$A_dollar) || is.null(bonds$A_pi)) {
    stop("StateSpace must contain EH bond loadings in StateSpace$bonds.",
         call. = FALSE)
  }
  
  H <- nrow(bonds$A_dollar)
  if (is.null(maturity_max)) {
    maturity_max <- H
  }
  maturities <- seq_len(min(H, maturity_max))
  x_years <- maturities / freq
  
  nominal_loadings <- -bonds$A_dollar[maturities, , drop = FALSE] / maturities
  real_loadings <- -bonds$A_pi[maturities, , drop = FALSE] / maturities
  colnames(nominal_loadings) <- StateSpace$state_names
  colnames(real_loadings) <- StateSpace$state_names
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  par(mfrow = c(1, 2), mar = c(4.2, 4.4, 3.2, 1.2), oma = c(0, 0, 2, 0),
      las = 1, cex = 1.05)
  
  plot_one <- function(loadings, title) {
    yy <- range(loadings, na.rm = TRUE)
    matplot(x_years, loadings, type = "l", lty = 1:4, lwd = 2,
            col = c("black", "darkgray", "gray45", "gray70"),
            xlab = "Maturity (years)",
            ylab = "Yield loading",
            main = title,
            ylim = yy,
            panel.first = grid(col = "gray90"))
    abline(h = 0, col = "gray80", lty = 3)
    legend("topright", legend = colnames(loadings),
           col = c("black", "darkgray", "gray45", "gray70"),
           lty = 1:4, lwd = 2, bty = "n")
  }
  
  plot_one(nominal_loadings, "Nominal yields")
  plot_one(real_loadings, "Real yields")
  mtext(main, outer = TRUE, cex = 1.2, font = 2)
  
  list(
    maturities = maturities,
    nominal_loadings = nominal_loadings,
    real_loadings = real_loadings
  )
}
