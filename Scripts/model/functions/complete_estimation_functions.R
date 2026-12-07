# ==============================================================================
# Complete PH model: estimation, diagnostics, and counterfactual helpers
#
# This file contains wrappers around the complete state-space model, including
# parameter transformations, likelihood penalties, blockwise estimation,
# diagnostic plots, and post-estimation counterfactuals. The private-PH block
# includes:
#   - gamma: arbitrageur risk aversion;
#   - private$share: average private PH share of government debt;
#   - optionally private rho parameters;
#   - private error-correction and inflation-tilt parameters;
#   - private shock standard deviations;
#   - nominal private maturity-profile beta-shape parameters.
# The private ILB profile is fixed to the empirical average TIPS schedule.
#
# Parameters are transformed so optimizers can move freely on R.
# ==============================================================================

library(optimx)

source("Scripts/model/functions/complete_model_functions.R")
source("Scripts/model/functions/complete_data_functions.R")
source("Scripts/model/functions/government_loading_functions.R")
source("Scripts/model/functions/macro_dynamics_parameterization.R")

logit <- function(p) log(p / (1 - p))
inv_logit <- function(x) 1 / (1 + exp(-x))

pack_bounded <- function(x, bounds) {
  z <- (x - bounds[1]) / diff(bounds)
  z <- pmin(pmax(z, 1e-8), 1 - 1e-8)
  logit(z)
}

unpack_bounded <- function(x, bounds) {
  bounds[1] + diff(bounds) * inv_logit(x)
}

normalize_complete_estimate_blocks <- function(estimate_blocks) {
  if (is.null(estimate_blocks) || length(estimate_blocks) == 0) {
    return(character(0))
  }
  # Bundle blocks are user-facing shortcuts. The optimizer only sees the
  # expanded atomic blocks listed in `valid` below.
  aliases <- list(
    private_PH = c("arbitrage", "private_share", "private_rho",
                   "private_error_correction", "private_inflation_tilt",
                   "private_shocks", "private_loadings"),
    private_dynamics = c("private_rho", "private_error_correction",
                         "private_inflation_tilt", "private_shocks"),
    government = c("government_rho", "government_shocks",
                   "government_macro", "government_loadings"),
    government_dynamics = c("government_rho", "government_macro",
                            "government_shocks"),
    government_issuance = "government_loadings",
    # GDP growth is estimated in the preliminary macro system and then held
    # fixed in the complete equilibrium estimation.  Jointly freeing its
    # loadings creates a near scale indeterminacy with the latent macro shocks
    # (very large mu_y1 paired with very small state innovations).
    macro = c("macro_dynamics", "macro_shocks")
  )
  out <- unlist(lapply(estimate_blocks, function(block) {
    if (block %in% names(aliases)) aliases[[block]] else block
  }), use.names = FALSE)
  valid <- c(
    "arbitrage", "inflation_deflation", "private_share", "private_rho", "private_shocks",
    "private_error_correction", "private_inflation_tilt",
    "private_price_sensitivity", "private_price_shape", "private_loadings", "macro_dynamics", "macro_shocks",
    "government_rho", "debt_persistence", "government_macro", "government_shocks",
    "government_loadings",
    "gdp_growth", "inflation_trend", "curvature_shock"
  )
  unknown <- setdiff(out, valid)
  if (length(unknown) > 0) {
    stop("Unknown complete-model estimate block(s): ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  unique(out)
}

complete_parameter_block_map <- function(spec = NULL) {
  yield_dynamics <- c("macro$phi_L", "macro$phi_S", "macro$phi_C", "macro$phi_SC")
  inflation_dynamics <- if (is.null(spec$inflation_trend)) {
    c("macro$phi_pi", "macro$gamma_L", "macro$gamma_S", "macro$gamma_C")
  }
  blocks <- list(
    private_PH = c("arbitrage", "private_share", "private_rho",
                   "private_error_correction", "private_inflation_tilt",
                   "private_shocks", "private_loadings"),
    private_dynamics = c("private_rho", "private_error_correction",
                         "private_inflation_tilt", "private_shocks"),
    government = c("government_rho", "government_shocks",
                   "government_macro", "government_loadings"),
    government_dynamics = c("government_rho", "government_macro",
                            "government_shocks"),
    government_issuance = "government_loadings",
    # The GDP-growth equation is refreshed from the preliminary macro estimate
    # but is deliberately not re-estimated jointly with the equilibrium block.
    macro = c("macro_dynamics", "macro_shocks"),
    arbitrage = "gamma",
    inflation_deflation = "inflation_deflation",
    debt_persistence = "debt_transition$fixed_persistence",
    private_share = "private$share",
    private_price_sensitivity = "private$price_sensitivity",
    private_price_shape = c("private$price_sensitivity_beta[theta1]",
                            "private$price_sensitivity_beta[theta2]"),
    private_rho = c("private$rho[dollar]", "private$rho[pi]"),
    private_error_correction = c("private$kappa[dollar]", "private$kappa[pi]"),
    private_inflation_tilt = "private$xi_pi",
    private_shocks = c("state_sd[d_P_dollar]", "state_sd[d_P_pi]"),
    private_loadings = c(
      "private$lambda_P_dollar_beta[theta1]",
      "private$lambda_P_dollar_beta[theta2]"
    ),
    macro_dynamics = c(yield_dynamics, inflation_dynamics),
    inflation_trend = c("inflation_trend$lambda", "inflation_trend$rho_z"),
    macro_shocks = c("state_sd[L]", "state_sd[S]", "state_sd[C]", "state_sd[pi]"),
    curvature_shock = if (is.null(spec$debt_transition)) "state_sd[C]" else
      "debt_transition$curvature_sd",
    government_rho = c("gov$rho[d]", "gov$rho[M]", "gov$rho[pi]"),
    government_macro = c(
      "gov$macro_r[d]", "gov$macro_r[M]", "gov$macro_r[pi]",
      "gov$macro_pi[d]", "gov$macro_pi[M]", "gov$macro_pi[pi]"
    ),
    government_shocks = c("state_sd[d_G]", "state_sd[ell_G_M]", "state_sd[ell_G_pi]"),
    government_loadings = c(
      "nominal gov debt-level profile at piecewise knots",
      "one monotone maturity-tilt curvature parameter",
      paste0("government debt scales nominal debt and TIPS at their benchmark ",
             "shares; the zero-mean pi tilt is a maturity-matched swap")
    ),
    gdp_growth = c("gdp_growth$mu_y0", "gdp_growth$mu_y1")
  )
  if (!is.null(spec$debt_transition)) {
    blocks$macro_shocks <- setdiff(blocks$macro_shocks, "state_sd[C]")
    blocks$government_rho <- setdiff(blocks$government_rho, "gov$rho[d]")
    blocks$government_macro <- blocks$government_macro[!endsWith(blocks$government_macro, "[d]")]
    blocks$government_shocks <- setdiff(blocks$government_shocks, "state_sd[d_G]")
  }
  blocks
}

pack_complete_government_loadings <- function(spec) {
  if (is.null(spec$gov$lambda_nom) || is.null(spec$gov$lambda_tips)) {
    stop("Cannot estimate government_loadings: spec$gov$lambda_nom and ",
         "spec$gov$lambda_tips are missing.", call. = FALSE)
  }
  if (is.null(spec$gov$lambda_spec)) {
    stop("Cannot estimate government_loadings without spec$gov$lambda_spec. ",
         "Run/load the preliminary government issuance block first.",
         call. = FALSE)
  }
  theta <- pack_lambdas_with_TIPS_mode(
    lambda_nom = spec$gov$lambda_nom,
    lambda_tips = spec$gov$lambda_tips,
    lambda_spec = spec$gov$lambda_spec
  )
  stats::setNames(theta, sprintf("gov_loading_%03d", seq_along(theta)))
}

pack_theta_complete <- function(spec,
                                estimate_blocks,
                                share_bounds = c(0.05, 0.95),
                                rho_bounds = c(0.50, 0.995),
                                kappa_bounds = c(0.00, 0.50),
                                xi_bounds = c(-20, 20),
                                macro_phi_bounds = c(-0.995, 0.995),
                                macro_phi_S_upper = Inf,
                                macro_phi_C_upper = Inf,
                                macro_phi_pi_upper = Inf,
                                gov_rho_bounds = rho_bounds) {
  spec <- complete_spec_add_missing_fields(spec)
  estimate_blocks <- normalize_complete_estimate_blocks(estimate_blocks)
  theta <- numeric(0)
  
  add <- function(x) {
    theta <<- c(theta, x)
  }
  
  if ("arbitrage" %in% estimate_blocks) {
    add(c(log_gamma = log(spec$gamma)))
  }
  if ("inflation_deflation" %in% estimate_blocks) {
    weight <- spec$inflation_deflation
    # A free logit coefficient needs a start away from the fixed endpoints.
    if (weight %in% c(0, 1)) weight <- 0.1 + 0.8 * weight
    add(c(logit_inflation_deflation = pack_bounded(weight, c(0, 1))))
  }
  if ("private_price_shape" %in% estimate_blocks) {
    if (spec$private[["price_sensitivity"]] <= 0 ||
        !is.null(spec$private$price_sensitivity_profile)) {
      stop("Estimating private_price_shape requires positive sensitivity and no fixed profile override.")
    }
    add(c(log_private_price_theta1 = log(spec$private$price_sensitivity_beta[["theta1"]]),
          log_private_price_theta2 = log(spec$private$price_sensitivity_beta[["theta2"]])))
  }
  if ("private_price_sensitivity" %in% estimate_blocks) {
    if (spec$private[["price_sensitivity"]] <= 0) {
      stop("Estimating private_price_sensitivity requires a positive starting value; keep zero fixed for the benchmark.")
    }
    add(c(log_private_price_sensitivity = log(spec$private[["price_sensitivity"]])))
  }
  if ("private_share" %in% estimate_blocks) {
    add(c(logit_private_share = pack_bounded(spec$private$share, share_bounds)))
  }
  if ("private_rho" %in% estimate_blocks) {
    add(c(
      logit_rho_P_dollar = pack_bounded(spec$private$rho[["dollar"]], rho_bounds),
      logit_rho_P_pi = pack_bounded(spec$private$rho[["pi"]], rho_bounds)
    ))
  }
  if ("private_error_correction" %in% estimate_blocks) {
    if (is.null(spec$private$kappa)) spec$private$kappa <- c(dollar = 0, pi = 0)
    add(c(
      logit_kappa_P_dollar = pack_bounded(spec$private$kappa[["dollar"]], kappa_bounds),
      logit_kappa_P_pi = pack_bounded(spec$private$kappa[["pi"]], kappa_bounds)
    ))
  }
  if ("private_inflation_tilt" %in% estimate_blocks) {
    if (is.null(spec$private$xi_pi)) spec$private$xi_pi <- 0
    add(c(logit_xi_P = pack_bounded(spec$private$xi_pi, xi_bounds)))
  }
  if ("private_shocks" %in% estimate_blocks) {
    add(c(
      log_sd_d_P_dollar = log(spec$state_sd[["d_P_dollar"]]),
      log_sd_d_P_pi = log(spec$state_sd[["d_P_pi"]])
    ))
  }
  if ("private_loadings" %in% estimate_blocks) {
    add(c(
      log_lambda_P_dollar_theta1 = log(spec$private$lambda_P_dollar_beta[["theta1"]]),
      log_lambda_P_dollar_theta2 = log(spec$private$lambda_P_dollar_beta[["theta2"]])
    ))
  }
  if ("macro_dynamics" %in% estimate_blocks) {
    add(pack_macro_dynamics_params(
      spec$macro,
      phi_bounds = macro_phi_bounds,
      phi_S_upper = macro_phi_S_upper,
      phi_C_upper = macro_phi_C_upper,
      phi_pi_upper = macro_phi_pi_upper,
      include_inflation = is.null(spec$inflation_trend)
    ))
  }
  if ("inflation_trend" %in% estimate_blocks) {
    if (is.null(spec$inflation_trend)) {
      stop("The inflation_trend block requires a trend specification.", call. = FALSE)
    }
    gap_bounds <- macro_param_effective_bounds(macro_phi_bounds, macro_phi_pi_upper)
    add(c(inflation_lambda = spec$inflation_trend$lambda,
          logit_rho_z = macro_param_pack_bounded(spec$inflation_trend$rho_z, gap_bounds)))
  }
  if ("macro_shocks" %in% estimate_blocks) {
    states <- c("L", "S", "pi")
    if (is.null(spec$debt_transition) && !"curvature_shock" %in% estimate_blocks) {
      states <- c("L", "S", "C", "pi")
    }
    add(setNames(log(spec$state_sd[states]), paste0("log_sd_", states)))
  }
  if ("curvature_shock" %in% estimate_blocks) {
    curvature_sd <- if (is.null(spec$debt_transition)) spec$state_sd[["C"]] else
      spec$debt_transition$curvature_sd
    add(c(log_sd_C = log(curvature_sd)))
  }
  if ("government_rho" %in% estimate_blocks) {
    values <- c(
      logit_rho_G_d = pack_bounded(spec$gov$rho[["d"]], gov_rho_bounds),
      logit_rho_G_M = pack_bounded(spec$gov$rho[["M"]], gov_rho_bounds),
      logit_rho_G_pi = pack_bounded(spec$gov$rho[["pi"]], gov_rho_bounds)
    )
    add(if (is.null(spec$debt_transition)) values else values[-1L])
  }
  if ("debt_persistence" %in% estimate_blocks) {
    if (is.null(spec$debt_transition)) {
      stop("The debt_persistence block requires a reference debt transition.")
    }
    persistence <- spec$debt_transition$fixed_persistence
    if (is.null(persistence)) {
      persistence <- make_complete_model_from_spec(spec)$Phi["d_G", "d_G"]
    }
    add(c(log_debt_reversion = log1p(-persistence)))
  }
  if ("government_macro" %in% estimate_blocks) {
    values <- c(
      psi_G_r_d = spec$gov$macro_r[["d"]],
      psi_G_r_M = spec$gov$macro_r[["M"]],
      psi_G_r_pi = spec$gov$macro_r[["pi"]],
      psi_G_pi_d = spec$gov$macro_pi[["d"]],
      psi_G_pi_M = spec$gov$macro_pi[["M"]],
      psi_G_pi_pi = spec$gov$macro_pi[["pi"]]
    )
    add(if (is.null(spec$debt_transition)) values else values[!endsWith(names(values), "_d")])
  }
  if ("government_shocks" %in% estimate_blocks) {
    states <- if (is.null(spec$debt_transition)) c("d_G", "ell_G_M", "ell_G_pi") else c("ell_G_M", "ell_G_pi")
    add(setNames(log(spec$state_sd[states]), paste0("log_sd_", states)))
  }
  if ("government_loadings" %in% estimate_blocks) {
    add(pack_complete_government_loadings(spec))
  }
  if ("gdp_growth" %in% estimate_blocks) {
    growth <- spec$gdp_growth
    if (!is.null(growth$rho)) {
      add(c(
        gdp_intercept = growth$intercept,
        atanh_gdp_rho = atanh(growth$rho),
        stats::setNames(growth$beta, paste0("gdp_beta_", names(growth$beta))),
        log_sd_g = log(spec$state_sd[["g"]])
      ))
    } else {
      mu_y1 <- growth$mu_y1
      if (is.null(names(mu_y1))) {
        names(mu_y1) <- names(spec$state_sd)[seq_along(mu_y1)]
      }
      add(c(mu_y0 = growth$mu_y0,
            stats::setNames(mu_y1, paste0("mu_y1_", names(mu_y1)))))
    }
  }
  
  theta
}

update_complete_spec <- function(theta,
                                 base_spec,
                                 estimate_blocks,
                                 share_bounds = c(0.05, 0.95),
                                 rho_bounds = c(0.50, 0.995),
                                 kappa_bounds = c(0.00, 0.50),
                                 xi_bounds = c(-20, 20),
                                 macro_phi_bounds = c(-0.995, 0.995),
                                 macro_phi_S_upper = Inf,
                                 macro_phi_C_upper = Inf,
                                 macro_phi_pi_upper = Inf,
                                 gov_rho_bounds = rho_bounds) {
  base_spec <- complete_spec_add_missing_fields(base_spec)
  spec <- base_spec
  theta_names <- names(theta)
  if (is.null(theta_names)) {
    theta_names <- names(pack_theta_complete(
      base_spec,
      estimate_blocks = estimate_blocks,
      share_bounds = share_bounds,
      rho_bounds = rho_bounds,
      kappa_bounds = kappa_bounds,
      xi_bounds = xi_bounds,
      macro_phi_bounds = macro_phi_bounds,
      macro_phi_S_upper = macro_phi_S_upper,
      macro_phi_C_upper = macro_phi_C_upper,
      macro_phi_pi_upper = macro_phi_pi_upper,
      gov_rho_bounds = gov_rho_bounds
    ))
  }
  theta <- as.numeric(theta)
  names(theta) <- theta_names
  
  val <- function(name) theta[[name]]
  
  if ("log_gamma" %in% theta_names) {
    spec$gamma <- exp(val("log_gamma"))
  }
  if ("logit_inflation_deflation" %in% theta_names) {
    spec$inflation_deflation <- unpack_bounded(val("logit_inflation_deflation"), c(0, 1))
  }
  if ("log_debt_reversion" %in% theta_names) {
    spec$debt_transition$fixed_persistence <- -expm1(val("log_debt_reversion"))
  }
  if ("log_private_price_theta1" %in% theta_names) {
    spec$private$price_sensitivity_beta[["theta1"]] <- exp(val("log_private_price_theta1"))
    spec$private$price_sensitivity_beta[["theta2"]] <- exp(val("log_private_price_theta2"))
  }
  if ("log_private_price_sensitivity" %in% theta_names) {
    spec$private[["price_sensitivity"]] <- exp(val("log_private_price_sensitivity"))
  }
  if ("logit_private_share" %in% theta_names) {
    spec$private$share <- unpack_bounded(val("logit_private_share"), share_bounds)
  }
  if ("logit_rho_P_dollar" %in% theta_names) {
    spec$private$rho[["dollar"]] <- unpack_bounded(val("logit_rho_P_dollar"), rho_bounds)
    spec$private$rho[["pi"]] <- unpack_bounded(val("logit_rho_P_pi"), rho_bounds)
  }
  if ("logit_kappa_P_dollar" %in% theta_names) {
    spec$private$kappa[["dollar"]] <- unpack_bounded(val("logit_kappa_P_dollar"), kappa_bounds)
    spec$private$kappa[["pi"]] <- unpack_bounded(val("logit_kappa_P_pi"), kappa_bounds)
  }
  if ("logit_xi_P" %in% theta_names) {
    spec$private$xi_pi <- unpack_bounded(val("logit_xi_P"), xi_bounds)
  }
  if ("log_sd_d_P_dollar" %in% theta_names) {
    spec$state_sd[["d_P_dollar"]] <- exp(val("log_sd_d_P_dollar"))
    spec$state_sd[["d_P_pi"]] <- exp(val("log_sd_d_P_pi"))
  }
  if ("log_lambda_P_dollar_theta1" %in% theta_names) {
    spec$private$lambda_P_dollar_beta[["theta1"]] <- exp(val("log_lambda_P_dollar_theta1"))
    spec$private$lambda_P_dollar_beta[["theta2"]] <- exp(val("log_lambda_P_dollar_theta2"))
  }
  if ("logit_phi_L" %in% theta_names) {
    include_inflation <- is.null(base_spec$inflation_trend)
    macro <- unpack_macro_dynamics_params(
      theta[theta_names %in% names(pack_macro_dynamics_params(
        base_spec$macro,
        phi_bounds = macro_phi_bounds,
        phi_S_upper = macro_phi_S_upper,
        phi_C_upper = macro_phi_C_upper,
        phi_pi_upper = macro_phi_pi_upper,
        include_inflation = include_inflation
      ))],
      phi_bounds = macro_phi_bounds,
      phi_S_upper = macro_phi_S_upper,
      phi_C_upper = macro_phi_C_upper,
      phi_pi_upper = macro_phi_pi_upper,
      include_inflation = include_inflation
    )
    spec$macro[names(macro)] <- macro
  }
  if ("inflation_lambda" %in% theta_names) {
    bounds <- macro_param_effective_bounds(macro_phi_bounds, macro_phi_pi_upper)
    spec$inflation_trend <- list(
      lambda = val("inflation_lambda"),
      rho_z = macro_param_unpack_bounded(val("logit_rho_z"), bounds)
    )
  }
  for (state_name in c("L", "S", "C", "pi", "d_G", "ell_G_M", "ell_G_pi")) {
    theta_name <- paste0("log_sd_", state_name)
    if (theta_name %in% theta_names) {
      spec$state_sd[[state_name]] <- exp(val(theta_name))
    }
  }
  if ("log_sd_C" %in% theta_names && !is.null(spec$debt_transition)) {
    spec$debt_transition$curvature_sd <- spec$state_sd[["C"]]
  }
  for (factor in c("d", "M", "pi")) {
    rho <- paste0("logit_rho_G_", factor)
    rate <- paste0("psi_G_r_", factor)
    inflation <- paste0("psi_G_pi_", factor)
    if (rho %in% theta_names) spec$gov$rho[[factor]] <- unpack_bounded(val(rho), gov_rho_bounds)
    if (rate %in% theta_names) spec$gov$macro_r[[factor]] <- val(rate)
    if (inflation %in% theta_names) spec$gov$macro_pi[[factor]] <- val(inflation)
  }
  gov_loading_names <- grep("^gov_loading_", theta_names, value = TRUE)
  if (length(gov_loading_names) > 0) {
    if (is.null(spec$gov$lambda_spec)) {
      stop("Cannot update government_loadings without spec$gov$lambda_spec.",
           call. = FALSE)
    }
    lambdas <- unpack_lambdas_with_TIPS(
      theta_lambda = theta[gov_loading_names],
      H = spec$H,
      lambda_spec = spec$gov$lambda_spec
    )
    spec$gov$lambda_nom <- lambdas$lambda_nom
    spec$gov$lambda_tips <- lambdas$lambda_tips
    if (!is.null(lambdas$maturity_curvature)) {
      spec$gov$lambda_spec$maturity_curvature <-
        lambdas$maturity_curvature
    }
  }
  if ("gdp_intercept" %in% theta_names) {
    beta_names <- c("L", "S", "pi")
    spec$gdp_growth <- list(
      intercept = val("gdp_intercept"),
      rho = tanh(val("atanh_gdp_rho")),
      beta = stats::setNames(theta[paste0("gdp_beta_", beta_names)], beta_names)
    )
    spec$state_sd[["g"]] <- exp(val("log_sd_g"))
  } else if ("mu_y0" %in% theta_names) {
    spec$gdp_growth$mu_y0 <- val("mu_y0")
    y_names <- grep("^mu_y1_", theta_names, value = TRUE)
    if (length(y_names) > 0) {
      state_names <- sub("^mu_y1_", "", y_names)
      spec$gdp_growth$mu_y1 <- stats::setNames(theta[y_names], state_names)
    }
  }
  
  spec
}

pack_theta_private_PH <- function(spec,
                                  estimate_share = TRUE,
                                  estimate_rho = TRUE,
                                  estimate_kappa = TRUE,
                                  estimate_xi = TRUE,
                                  share_bounds = c(0.05, 0.95),
                                  rho_bounds = c(0.50, 0.995),
                                  kappa_bounds = c(0.00, 0.50),
                                  xi_bounds = c(-20, 20)) {
  estimate_blocks <- c("arbitrage", "private_shocks", "private_loadings")
  if (isTRUE(estimate_share)) estimate_blocks <- c(estimate_blocks, "private_share")
  if (isTRUE(estimate_rho)) estimate_blocks <- c(estimate_blocks, "private_rho")
  if (isTRUE(estimate_kappa)) estimate_blocks <- c(estimate_blocks, "private_error_correction")
  if (isTRUE(estimate_xi)) estimate_blocks <- c(estimate_blocks, "private_inflation_tilt")
  pack_theta_complete(
    spec = spec,
    estimate_blocks = estimate_blocks,
    share_bounds = share_bounds,
    rho_bounds = rho_bounds,
    kappa_bounds = kappa_bounds,
    xi_bounds = xi_bounds
  )
}

update_spec_private_PH <- function(theta,
                                   base_spec,
                                   estimate_share = TRUE,
                                   estimate_rho = TRUE,
                                   estimate_kappa = TRUE,
                                   estimate_xi = TRUE,
                                   share_bounds = c(0.05, 0.95),
                                   rho_bounds = c(0.50, 0.995),
                                   kappa_bounds = c(0.00, 0.50),
                                   xi_bounds = c(-20, 20)) {
  estimate_blocks <- c("arbitrage", "private_shocks", "private_loadings")
  if (isTRUE(estimate_share)) estimate_blocks <- c(estimate_blocks, "private_share")
  if (isTRUE(estimate_rho)) estimate_blocks <- c(estimate_blocks, "private_rho")
  if (isTRUE(estimate_kappa)) estimate_blocks <- c(estimate_blocks, "private_error_correction")
  if (isTRUE(estimate_xi)) estimate_blocks <- c(estimate_blocks, "private_inflation_tilt")
  update_complete_spec(
    theta = theta,
    base_spec = base_spec,
    estimate_blocks = estimate_blocks,
    share_bounds = share_bounds,
    rho_bounds = rho_bounds,
    kappa_bounds = kappa_bounds,
    xi_bounds = xi_bounds
  )
}

fit_complete_yield_proxies <- function(inputs) {
  Y <- as.matrix(inputs$Y)
  config <- inputs$measurement_config
  yields <- names(config$yields_dollar)
  columns <- c(yields, config$short_rate)
  if (length(yields) < 2L || !all(columns %in% colnames(Y)) ||
      !all(inputs$obs$units[columns] %in% "quarterly_decimal")) {
    stop("The yield proxies require nominal yields and the short rate in quarterly decimals.",
         call. = FALSE)
  }
  dates <- as.Date(inputs$obs$dates)
  quarter <- 4L * as.integer(format(dates, "%Y")) +
    (as.integer(format(dates, "%m")) - 1L) %/% 3L
  if (length(quarter) != nrow(Y) || anyNA(quarter) || is.unsorted(quarter, strictly = TRUE)) {
    stop("The preliminary estimations require one observation per quarter in date order.",
         call. = FALSE)
  }

  curve <- Y[, yields, drop = FALSE]
  complete_curve <- rowSums(is.finite(curve)) == ncol(curve)
  short_rate <- Y[complete_curve, config$short_rate]
  if (sum(is.finite(short_rate)) <= 3L) {
    stop("Too few complete yield curves with a short-rate observation.", call. = FALSE)
  }
  pca <- stats::prcomp(curve[complete_curve, , drop = FALSE], rank. = 2L)
  rate_fit <- stats::lm(short_rate ~ PC1 + PC2, data = as.data.frame(pca$x),
                        subset = is.finite(short_rate))
  rate_coef <- stats::coef(rate_fit)
  if (any(!is.finite(rate_coef)) || any(abs(rate_coef[-1L]) < sqrt(.Machine$double.eps))) {
    stop("The first two yield components cannot be normalized on the short rate.", call. = FALSE)
  }
  factors <- matrix(NA_real_, nrow(Y), 2L, dimnames = list(NULL, c("L", "S")))
  factors[complete_curve, ] <- sweep(pca$x, 2L, rate_coef[-1L], `*`)

  list(
    factors = factors,
    dates = dates,
    previous = match(quarter - 1L, quarter),
    short_rate_coefficients = rate_coef,
    short_rate_rmse = sqrt(mean(stats::residuals(rate_fit)^2)),
    pca_center = pca$center,
    pca_rotation = pca$rotation
  )
}

fit_complete_debt_transition <- function(inputs, H,
                                         proxies = fit_complete_yield_proxies(inputs),
                                         persistence_bounds = c(0.50, 0.995)) {
  config <- inputs$measurement_config
  Y <- inputs$Y
  dates <- proxies$dates
  previous <- proxies$previous
  macro <- load_complete_macro_data(inputs$obs$source_files[["macro"]])
  issuance <- load_complete_issuance_data(inputs$obs$source_files[["issuance"]])
  stock_rows <- match(dates, issuance$dates)
  stock <- list(nominal = issuance$schedule_dollar[stock_rows, seq_len(H), drop = FALSE],
                tips = issuance$schedule_pi[stock_rows, seq_len(H), drop = FALSE])
  stock_ok <- complete.cases(stock$nominal, stock$tips)
  reference_stock <- lapply(stock, function(s) colMeans(s[stock_ok, , drop = FALSE]))
  debt_mean <- sum(unlist(reference_stock))
  debt <- Y[, config$debt_total]
  if (!is.finite(debt_mean) || debt_mean <= 0 ||
      max(abs(rowSums(stock$nominal + stock$tips) - debt), na.rm = TRUE) > 1e-8) {
    stop("The reference debt schedules must agree with observed total debt.", call. = FALSE)
  }

  nominal_yields <- Y[, names(config$yields_dollar), drop = FALSE]
  pca_rows <- complete.cases(nominal_yields)
  if (ncol(nominal_yields) < 3L) stop("Debt calibration requires three nominal yield factors.")
  pca <- stats::prcomp(nominal_yields[pca_rows, , drop = FALSE], rank. = 3L)
  curvature <- rep(NA_real_, length(dates))
  # Set the sign by the largest loading, then preserve that convention in the latent state.
  rotation <- pca$rotation[, 3L]
  curvature[pca_rows] <- pca$x[, 3L] * sign(rotation[which.max(abs(rotation))])
  curvature_fit <- stats::lm(curvature ~ curvature[previous], na.action = stats::na.exclude)
  slope <- proxies$factors[, "S"]
  slope_fit <- stats::lm(slope ~ slope[previous] + curvature[previous])
  curvature_sd <- stats::sigma(curvature_fit)
  curvature_direction <- sign(stats::coef(slope_fit)[["curvature[previous]"]])
  if (!is.finite(curvature_sd) || curvature_sd <= 0 || !is.finite(curvature_direction) ||
      curvature_direction == 0) {
    stop("The preliminary data do not identify a curvature scale and orientation.")
  }
  inflation <- Y[, config$inflation]
  # Growth exclusions in the measurement equation do not erase realized GDP growth.
  growth <- macro$dy[match(dates, macro$date)]
  factors <- cbind(proxies$factors, C = curvature, pi = inflation)
  design <- cbind(intercept = 1, factors)

  curve_env <- new.env()
  sys.source("Scripts/figures/functions/functions_charts.R", envir = curve_env)
  project_prices <- function(curve) {
    discount <- curve_env$make_gsw_discount_function(macro, curve)
    maturity <- seq_len(max(4L, H))
    log_prices <- t(vapply(seq_along(dates), function(t) {
      log(discount(dates[t], maturity))
    }, numeric(length(maturity))))
    usable <- complete.cases(design, log_prices)
    fit <- stats::lm.fit(design[usable, , drop = FALSE], log_prices[usable, , drop = FALSE])
    coefficients <- cbind(0, fit$coefficients) # h = 0 has unit price.
    if (any(!is.finite(coefficients))) stop("Could not project the ", curve, " reference curve.")
    if (curve == "nominal") {
      coefficients[, 2L] <- -c(proxies$short_rate_coefficients[["(Intercept)"]], 1, 1, 0, 0)
      # Interpolate zero yields between the observed three-month and one-year anchors.
      for (h in intersect(2:3, seq_len(H))) {
        share <- (h - 1) / 3
        coefficients[, h + 1L] <- h * ((1 - share) * coefficients[, 2L] +
                                         share * coefficients[, 5L] / 4)
      }
    }
    list(coefficients = coefficients[, 1L + 0:H, drop = FALSE], usable = usable)
  }
  curves <- list(nominal = project_prices("nominal"), tips = project_prices("real"))
  common <- stock_ok & is.finite(growth) & curves$nominal$usable & curves$tips$usable
  used <- which(common & common[previous])
  if (length(used) < 10L) stop("Too few consecutive quarters for the debt calibration.")
  center <- colMeans(factors[used, , drop = FALSE])
  growth_mean <- mean(growth[used])
  return_reference <- lapply(names(curves), function(type) {
    prices <- drop(c(1, center) %*% curves[[type]]$coefficients)
    exp(-diff(prices) - growth_mean - if (type == "nominal") center[["pi"]] else 0)
  })
  names(return_reference) <- names(curves)
  carry <- lapply(return_reference, function(gross) gross - 1)
  weight <- Map(`*`, reference_stock, return_reference)
  current <- Reduce(`+`, Map(function(curve, w) {
    drop(curve$coefficients[-1L, seq_len(H), drop = FALSE] %*% w)
  }, curves, weight))
  lagged <- -Reduce(`+`, Map(function(curve, w) {
    drop(curve$coefficients[-1L, 1L + seq_len(H), drop = FALSE] %*% w)
  }, curves, weight))
  current[["pi"]] <- current[["pi"]] - sum(weight$nominal)
  growth_weight <- sum(unlist(weight))

  centered_factors <- sweep(factors, 2L, center, "-")
  carry_t <- Reduce(`+`, Map(function(s, bar, coefficient) {
    drop(sweep(s[previous[used], , drop = FALSE], 2L, bar, "-") %*% coefficient)
  }, stock, reference_stock, carry))
  accumulation <- carry_t + drop(centered_factors[used, ] %*% current +
                                   centered_factors[previous[used], ] %*% lagged) -
    growth_weight * (growth[used] - growth_mean)
  debt_lag <- debt[previous[used]] - debt_mean
  dependent <- debt[used] - debt_mean - accumulation
  rho0_unconstrained <- sum(debt_lag * dependent) / sum(debt_lag^2)
  carry_on_scale <- sum(unlist(Map(`*`, reference_stock, carry))) / debt_mean
  rho0_bounds <- persistence_bounds - carry_on_scale
  rho0 <- min(max(rho0_unconstrained, rho0_bounds[1L]), rho0_bounds[2L])
  residuals <- dependent - rho0 * debt_lag
  innovation_sd <- sqrt(sum(residuals^2) / (length(residuals) - 1L))
  if (!is.finite(rho0) || !is.finite(innovation_sd) || innovation_sd <= 0) {
    stop("The preliminary regression did not identify a debt transition.")
  }
  list(rho0 = rho0, rho0_unconstrained = rho0_unconstrained,
       persistence_at_reference = rho0 + carry_on_scale,
       persistence_bounds = persistence_bounds,
       innovation_sd = innovation_sd, debt_mean = debt_mean,
       reference_stock = reference_stock, reference_return = return_reference,
       carry = carry, current = current, lagged = lagged, growth_weight = growth_weight,
       curvature_sd = curvature_sd, curvature_direction = curvature_direction,
       dates = dates[used], residuals = residuals)
}

update_complete_spec_from_debt_transition <- function(spec, preliminary_debt) {
  # Only the units and orientation of the pre-existing latent C change here.
  scale <- preliminary_debt$curvature_sd / spec$state_sd[["C"]]
  starting_direction <- if (is.null(spec$debt_transition)) {
    sign(spec$macro$phi_SC)
  } else {
    spec$debt_transition$curvature_direction
  }
  if (starting_direction * preliminary_debt$curvature_direction < 0) scale <- -scale
  spec$macro$phi_SC <- spec$macro$phi_SC / scale
  spec$macro$gamma_C <- spec$macro$gamma_C / scale
  if ("C" %in% names(spec$gdp_growth$mu_y1)) {
    spec$gdp_growth$mu_y1[["C"]] <- spec$gdp_growth$mu_y1[["C"]] / scale
  }
  spec$state_sd[["C"]] <- preliminary_debt$curvature_sd
  spec$state_sd[["d_G"]] <- preliminary_debt$innovation_sd
  spec$gov$bar[["d"]] <- preliminary_debt$debt_mean
  spec$gov$rho[["d"]] <- preliminary_debt$rho0
  spec$gov$macro_r[["d"]] <- spec$gov$macro_pi[["d"]] <- 0
  spec$debt_transition <- preliminary_debt
  spec
}

fit_complete_gdp_growth <- function(inputs, proxies = fit_complete_yield_proxies(inputs)) {
  Y <- as.matrix(inputs$Y)
  config <- inputs$measurement_config
  columns <- c(config$gdp_growth, config$inflation)
  if (!all(columns %in% colnames(Y)) ||
      !all(inputs$obs$units[columns] %in% "quarterly_decimal")) {
    stop("The growth regression requires growth and inflation in quarterly decimals.",
         call. = FALSE)
  }
  previous <- proxies$previous
  observations <- data.frame(
    growth = Y[, config$gdp_growth],
    growth_lag = Y[previous, config$gdp_growth],
    L = proxies$factors[previous, "L"],
    S = proxies$factors[previous, "S"],
    pi = Y[previous, config$inflation]
  )
  used <- rowSums(is.finite(as.matrix(observations))) == ncol(observations)
  if (sum(used) <= ncol(observations)) {
    stop("Too few consecutive quarters to fit the GDP growth equation.", call. = FALSE)
  }
  fit <- stats::lm(growth ~ growth_lag + L + S + pi, data = observations[used, ])
  coefficients <- stats::coef(fit)
  innovation_sd <- stats::sigma(fit)
  if (any(!is.finite(coefficients)) || abs(coefficients[["growth_lag"]]) >= 1 ||
      !is.finite(innovation_sd) || innovation_sd <= 0) {
    stop("The preliminary regression did not identify a stationary GDP growth equation with positive residual variance.",
         call. = FALSE)
  }
  list(
    transition = list(intercept = coefficients[["(Intercept)"]],
                      rho = coefficients[["growth_lag"]],
                      beta = coefficients[c("L", "S", "pi")]),
    innovation_sd = innovation_sd,
    dates = proxies$dates[used],
    short_rate_coefficients = proxies$short_rate_coefficients,
    short_rate_rmse = proxies$short_rate_rmse,
    pca_center = proxies$pca_center,
    pca_rotation = proxies$pca_rotation,
    r_squared = summary(fit)$r.squared
  )
}

update_complete_spec_from_growth_ols <- function(spec, preliminary_growth) {
  spec$gdp_growth <- preliminary_growth$transition
  spec$state_sd[["g"]] <- preliminary_growth$innovation_sd
  complete_spec_add_missing_fields(spec)
}

fit_complete_inflation_trend <- function(inputs, phi_L = NULL, pi_bar = NULL,
                                         proxies = fit_complete_yield_proxies(inputs)) {
  Y <- as.matrix(inputs$Y)
  config <- inputs$measurement_config
  horizon <- 40L
  survey_name <- names(config$surveys_inflation)[config$surveys_inflation == horizon]
  columns <- c(config$inflation, survey_name)
  if (length(survey_name) != 1L || !all(columns %in% colnames(Y)) ||
      !all(inputs$obs$units[columns] %in% "quarterly_decimal")) {
    stop("The inflation trend requires realized inflation and a 40-quarter survey in quarterly decimals.",
         call. = FALSE)
  }
  level <- proxies$factors[, "L"]
  level_lag <- level[proxies$previous]
  inflation <- Y[, config$inflation]
  survey <- Y[, survey_name]
  inflation_lag <- inflation[proxies$previous]
  transitions <- is.finite(level) & is.finite(level_lag) &
    is.finite(inflation) & is.finite(inflation_lag)
  survey_rows <- is.finite(level) & is.finite(inflation) & is.finite(survey)
  if (sum(transitions) < 4L || sum(survey_rows) < 4L) {
    stop("Too few inflation transitions or long-horizon survey observations.",
         call. = FALSE)
  }
  level_innovation_sd <- NULL
  if (is.null(phi_L)) {
    level_fit <- stats::lm(level ~ level_lag, subset = transitions)
    phi_L <- unname(stats::coef(level_fit)[2L])
    level_innovation_sd <- stats::sigma(level_fit)
  }
  if (is.null(pi_bar)) pi_bar <- mean(survey[survey_rows])
  if (length(phi_L) != 1L || !is.finite(phi_L) || abs(phi_L) >= 1 ||
      length(pi_bar) != 1L || !is.finite(pi_bar)) {
    stop("The inflation trend requires a stationary level factor and a finite inflation mean.",
         call. = FALSE)
  }

  # Scale both equations alike for numerical precision. The slopes are
  # invariant to this scaling and the estimated SDs are converted back below.
  level_now <- 100 * level[transitions]
  level_before <- 100 * level_lag[transitions]
  pi_now <- 100 * (inflation[transitions] - pi_bar)
  pi_before <- 100 * (inflation_lag[transitions] - pi_bar)
  level_survey <- 100 * level[survey_rows]
  pi_survey <- 100 * (inflation[survey_rows] - pi_bar)
  spf <- 100 * (survey[survey_rows] - pi_bar)
  quarters <- seq_len(horizon)
  mean_level_loading <- mean(phi_L^quarters)
  evaluate <- function(par) {
    lambda <- par[1L]
    rho <- par[2L]
    mean_gap_loading <- mean(rho^quarters)
    level_loading <- mean_level_loading - mean_gap_loading
    gap_before <- pi_before - lambda * level_before
    gap_survey <- pi_survey - lambda * level_survey
    innovation <- pi_now - lambda * level_now - rho * gap_before
    survey_error <- spf - mean_gap_loading * pi_survey - lambda * level_loading * level_survey
    innovation_var <- mean(innovation^2)
    survey_var <- mean(survey_error^2)
    mean_gap_derivative <- mean(quarters * rho^(quarters - 1L))
    list(
      # Concentrate out a separate Gaussian variance in each equation.
      objective = (length(innovation) * log(innovation_var) +
                     length(survey_error) * log(survey_var)) / 2,
      gradient = c(
        sum(innovation * (rho * level_before - level_now)) / innovation_var -
          level_loading * sum(survey_error * level_survey) / survey_var,
        -sum(innovation * gap_before) / innovation_var -
          mean_gap_derivative * sum(survey_error * gap_survey) / survey_var
      ),
      innovation_sd = sqrt(innovation_var) / 100,
      survey_sd = sqrt(survey_var) / 100
    )
  }
  starts <- list(c(0, 0), c(0.15, 0.4), c(1, 0.9))
  fits <- lapply(starts, function(start) {
    stats::optim(start, function(p) evaluate(p)$objective, function(p) evaluate(p)$gradient,
                 method = "L-BFGS-B", lower = c(-Inf, -0.999), upper = c(Inf, 0.999))
  })
  converged <- Filter(function(fit) fit$convergence == 0L && is.finite(fit$value), fits)
  if (!length(converged)) {
    stop("The preliminary inflation-trend estimation did not converge.", call. = FALSE)
  }
  fit <- converged[[which.min(vapply(converged, function(x) x$value, numeric(1)))]]
  at_fit <- evaluate(fit$par)
  list(
    transition = list(lambda = fit$par[1L], rho_z = fit$par[2L]),
    phi_L = phi_L,
    level_innovation_sd = level_innovation_sd,
    pi_bar = pi_bar,
    innovation_sd = at_fit$innovation_sd,
    survey_sd = at_fit$survey_sd,
    inflation_dates = proxies$dates[transitions],
    survey_dates = proxies$dates[survey_rows]
  )
}

update_complete_spec_from_inflation_trend <- function(spec, preliminary_inflation) {
  if (is.null(spec$inflation_trend)) {
    spec$state_sd[["pi"]] <- preliminary_inflation$innovation_sd
  }
  spec$inflation_trend <- preliminary_inflation$transition
  complete_spec_add_missing_fields(spec)
}

update_complete_spec_from_prelim_macro_EH <- function(spec,
                                                      prelim_file =
                                                        "Results/model/prelim_macro_EH.Rda") {
  env <- new.env(parent = emptyenv())
  load(prelim_file, envir = env)
  if (!exists("pars_hat", envir = env, inherits = FALSE)) {
    stop("Expected object pars_hat in ", prelim_file, call. = FALSE)
  }
  pars <- env$pars_hat
  freq <- spec$freq
  
  spec$macro$phi_L <- pars$phi_L
  spec$macro$phi_S <- pars$phi_S
  spec$macro$phi_C <- pars$phi_C
  spec$macro$phi_SC <- pars$phi_SC
  spec$macro$phi_pi <- pars$phi_pi
  spec$macro$gamma_L <- pars$gamma_L
  spec$macro$gamma_S <- pars$gamma_S
  spec$macro$gamma_C <- pars$gamma_C
  
  spec$pi_bar_ann <- freq * pars$pi_bar
  spec$real_rate_bar_ann <- freq * (pars$delta_0 - pars$pi_bar)
  spec$gdp_growth$mu_y0 <- pars$mu_y0
  spec$gdp_growth$mu_y1 <- pars$mu_y1
  spec$state_sd[names(pars$state_sd)] <- pars$state_sd
  
  spec
}

update_complete_spec_from_prelim_issuance <- function(spec,
                                                      prelim_file =
                                                        "Results/model/prelim_gov_issuance_with_TIPS.Rda",
                                                      expected_nominal_knots = NULL,
                                                      expected_tips_knots = NULL) {
  if (!file.exists(prelim_file) &&
      file.exists("Results/model/SS_issuance_only_with_TIPS.Rda")) {
    prelim_file <- "Results/model/SS_issuance_only_with_TIPS.Rda"
  }
  env <- new.env(parent = emptyenv())
  load(prelim_file, envir = env)
  required <- c("lambda_nom", "lambda_tips")
  missing <- required[!vapply(required, exists, logical(1), envir = env,
                              inherits = FALSE)]
  if (length(missing) > 0) {
    stop("Missing object(s) in ", prelim_file, ": ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  if (nrow(env$lambda_nom) != spec$H || nrow(env$lambda_tips) != spec$H) {
    stop("Preliminary issuance loadings do not have H = ", spec$H,
         " rows.", call. = FALSE)
  }
  
  spec$gov$lambda_nom <- env$lambda_nom[, c("d", "M", "pi"), drop = FALSE]
  spec$gov$lambda_tips <- env$lambda_tips[, c("d", "M", "pi"), drop = FALSE]

  # The private ILB factor remains a time-varying state, but its maturity
  # distribution is not separately identified by the available holdings data.
  # Use the average empirical TIPS schedule already constructed by the
  # preliminary issuance block and estimate only the nominal private profile.
  private_tips_profile <- if (exists("lambda_spec", envir = env,
                                     inherits = FALSE) &&
                              !is.null(get("lambda_spec", envir = env)$tips_profile)) {
    get("lambda_spec", envir = env)$tips_profile
  } else {
    env$lambda_tips[, "pi"]
  }
  if (length(private_tips_profile) != spec$H ||
      any(!is.finite(private_tips_profile)) ||
      any(private_tips_profile < 0) || sum(private_tips_profile) <= 0) {
    stop("Cannot construct the fixed private ILB maturity profile from ",
         prelim_file, call. = FALSE)
  }
  spec$private$lambda_P_pi_fixed <-
    private_tips_profile / sum(private_tips_profile)
  
  if (exists("lambda_spec", envir = env, inherits = FALSE)) {
    lambda_spec <- get("lambda_spec", envir = env)
    spec$gov$lambda_spec <- lambda_spec
    if (identical(lambda_spec$mode, "debt_only")) {
      if (!exists("Y", envir = env, inherits = FALSE) ||
          !"d_tips_obs" %in% colnames(get("Y", envir = env))) {
        stop("Debt-only preliminary issuance file must contain d_tips_obs.",
             call. = FALSE)
      }
      prelim_Y <- get("Y", envir = env)
      spec$gov$bar[["d"]] <- mean(prelim_Y[, "d_total_obs"], na.rm = TRUE)
      lambda_spec$tips_share <-
        mean(prelim_Y[, "d_tips_obs"], na.rm = TRUE) /
        mean(prelim_Y[, "d_total_obs"], na.rm = TRUE)
      spec$gov$lambda_spec <- lambda_spec
      spec$gov$bar[["pi"]] <- 0
    }
    
    if (!is.null(expected_nominal_knots) &&
        !identical(as.integer(expected_nominal_knots),
                   as.integer(lambda_spec$nominal_knots))) {
      stop("Preliminary nominal knots do not match the complete script.\n",
           "  expected: ", paste(expected_nominal_knots, collapse = ", "), "\n",
           "  file:     ", paste(lambda_spec$nominal_knots, collapse = ", "),
           call. = FALSE)
    }
    if (!is.null(expected_tips_knots) &&
        !identical(as.integer(expected_tips_knots),
                   as.integer(lambda_spec$tips_knots))) {
      stop("Preliminary TIPS knots do not match the complete script.\n",
           "  expected: ", paste(expected_tips_knots, collapse = ", "), "\n",
           "  file:     ", paste(lambda_spec$tips_knots, collapse = ", "),
           call. = FALSE)
    }
  } else if (!is.null(expected_nominal_knots) || !is.null(expected_tips_knots)) {
    warning("No lambda_spec object found in ", prelim_file,
            "; cannot check piecewise knots.", call. = FALSE)
  }
  
  spec
}

anchor_complete_macro_bars_from_sample <- function(spec,
                                                   Y,
                                                   measurement_config,
                                                   freq = spec$freq,
                                                   use_inflation = TRUE,
                                                   use_short_rate = TRUE,
                                                   inflation_anchor_name =
                                                     measurement_config$inflation,
                                                   inflation_target_ann = NULL,
                                                   short_rate_target_ann = NULL) {
  if (!isTRUE(use_inflation) && !isTRUE(use_short_rate)) {
    return(spec)
  }
  inflation_name <- inflation_anchor_name
  short_rate_name <- measurement_config$short_rate
  pi_bar_ann <- spec$pi_bar_ann
  nominal_short_ann <- spec$pi_bar_ann + spec$real_rate_bar_ann
  
  if (isTRUE(use_inflation) && !is.null(inflation_target_ann) &&
      is.finite(inflation_target_ann)) {
    pi_bar_ann <- inflation_target_ann
  } else if (isTRUE(use_inflation) && inflation_name %in% colnames(Y)) {
    pi_sample <- mean(Y[, inflation_name], na.rm = TRUE)
    if (is.finite(pi_sample)) {
      pi_bar_ann <- freq * pi_sample
    }
  }
  if (isTRUE(use_short_rate) && !is.null(short_rate_target_ann) &&
      is.finite(short_rate_target_ann)) {
    nominal_short_ann <- short_rate_target_ann
  } else if (isTRUE(use_short_rate) && short_rate_name %in% colnames(Y)) {
    short_sample <- mean(Y[, short_rate_name], na.rm = TRUE)
    if (is.finite(short_sample)) {
      nominal_short_ann <- freq * short_sample
    }
  }
  
  spec$pi_bar_ann <- pi_bar_ann
  spec$real_rate_bar_ann <- nominal_short_ann - pi_bar_ann
  spec
}

make_complete_yield_mean_penalty_config <- function(Y,
                                                    measurement_config,
                                                    freq = 4,
                                                    dollar_maturities =
                                                      c(4L, 8L, 20L, 40L, 80L, 120L),
                                                    pi_maturities = c(20L, 40L, 80L),
                                                    target_sd_pp = 0.50) {
  yield_names_for <- function(config_vec, maturities) {
    maturities <- as.integer(maturities)
    names(config_vec)[match(maturities, as.integer(config_vec))]
  }
  obs_names <- c(
    yield_names_for(measurement_config$yields_dollar, dollar_maturities),
    yield_names_for(measurement_config$yields_pi, pi_maturities)
  )
  obs_names <- obs_names[!is.na(obs_names) & obs_names %in% colnames(Y)]
  if (length(obs_names) == 0) {
    stop("No requested yield names are available in Y.", call. = FALSE)
  }
  sample_mean_pp <- freq * 100 * colMeans(Y[, obs_names, drop = FALSE],
                                          na.rm = TRUE)
  sample_mean_pp <- sample_mean_pp[is.finite(sample_mean_pp)]
  if (length(sample_mean_pp) == 0) {
    stop("Requested yield means are all missing.", call. = FALSE)
  }
  stats::setNames(
    list(
      obs_names = names(sample_mean_pp),
      sample_mean_pp = sample_mean_pp,
      target_sd_pp = stats::setNames(rep(target_sd_pp, length(sample_mean_pp)),
                                     names(sample_mean_pp))
    ),
    c("obs_names", "sample_mean_pp", "target_sd_pp")
  )
}

compute_complete_unconditional_measurement_mean <- function(model_solved,
                                                            measurement_config,
                                                            meas_sd = 1) {
  init <- make_complete_initial_distribution(model_solved)
  block <- make_yield_measurement(
    model_solved = model_solved,
    dollar = measurement_config$yields_dollar,
    pi = measurement_config$yields_pi,
    meas_sd = meas_sd
  )
  mu <- block$mu + as.numeric(block$G %*% init$rho_0)
  names(mu) <- block$names
  mu
}

compute_complete_yield_mean_penalty <- function(model_solved,
                                                Y,
                                                measurement_config,
                                                penalty_config,
                                                penalty_weight = 0) {
  obs_names <- penalty_config$obs_names
  obs_names <- obs_names[obs_names %in% colnames(Y)]
  obs_names <- obs_names[obs_names %in% names(penalty_config$sample_mean_pp)]
  if (length(obs_names) == 0 || penalty_weight <= 0) {
    return(list(penalty = 0, details = data.frame()))
  }
  freq <- model_solved$model$settings$freq
  model_mean <- compute_complete_unconditional_measurement_mean(
    model_solved = model_solved,
    measurement_config = measurement_config
  )
  obs_names <- obs_names[obs_names %in% names(model_mean)]
  if (length(obs_names) == 0) {
    return(list(penalty = 0, details = data.frame()))
  }
  model_mean_pp <- freq * 100 * model_mean[obs_names]
  sample_mean_pp <- penalty_config$sample_mean_pp[obs_names]
  target_sd_pp <- penalty_config$target_sd_pp[obs_names]
  target_sd_pp[!is.finite(target_sd_pp) | target_sd_pp <= 0] <- 0.50
  scaled_error <- (model_mean_pp - sample_mean_pp) / target_sd_pp
  penalty_raw <- sum(scaled_error^2)
  details <- data.frame(
    obs_name = obs_names,
    model_mean_pp = as.numeric(model_mean_pp),
    sample_mean_pp = as.numeric(sample_mean_pp),
    error_pp = as.numeric(model_mean_pp - sample_mean_pp),
    target_sd_pp = as.numeric(target_sd_pp),
    scaled_error = as.numeric(scaled_error)
  )
  list(
    penalty = penalty_weight * penalty_raw,
    penalty_raw = penalty_raw,
    details = details
  )
}

make_complete_yield_sd_penalty_config <- function(Y,
                                                  measurement_config,
                                                  freq = 4,
                                                  dollar_maturities =
                                                    c(4L, 8L, 20L, 40L, 80L, 120L),
                                                  pi_maturities = c(20L, 40L, 80L),
                                                  target_sd_pp = 0.50) {
  yield_names_for <- function(config_vec, maturities) {
    maturities <- as.integer(maturities)
    names(config_vec)[match(maturities, as.integer(config_vec))]
  }
  obs_names <- c(
    yield_names_for(measurement_config$yields_dollar, dollar_maturities),
    yield_names_for(measurement_config$yields_pi, pi_maturities)
  )
  obs_names <- obs_names[!is.na(obs_names) & obs_names %in% colnames(Y)]
  if (length(obs_names) == 0) {
    stop("No requested yields are available for the SD penalty.", call. = FALSE)
  }
  sample_sd_pp <- freq * 100 * apply(
    Y[, obs_names, drop = FALSE], 2, stats::sd, na.rm = TRUE
  )
  sample_sd_pp <- sample_sd_pp[is.finite(sample_sd_pp) & sample_sd_pp > 0]
  if (length(sample_sd_pp) == 0) {
    stop("Requested yield standard deviations are all missing.", call. = FALSE)
  }
  list(
    obs_names = names(sample_sd_pp),
    sample_sd_pp = sample_sd_pp,
    target_sd_pp = stats::setNames(rep(target_sd_pp, length(sample_sd_pp)),
                                   names(sample_sd_pp))
  )
}

compute_complete_yield_sd_penalty <- function(model_solved,
                                              Y,
                                              measurement_config,
                                              penalty_config,
                                              penalty_weight = 0) {
  if (is.null(penalty_config) || penalty_weight <= 0) {
    return(list(penalty = 0, penalty_raw = 0, details = data.frame()))
  }
  init <- make_complete_initial_distribution(model_solved)
  block <- make_yield_measurement(
    model_solved = model_solved,
    dollar = measurement_config$yields_dollar,
    pi = measurement_config$yields_pi,
    meas_sd = 1
  )
  obs_names <- intersect(penalty_config$obs_names, block$names)
  obs_names <- intersect(obs_names, colnames(Y))
  if (length(obs_names) == 0) {
    return(list(penalty = 0, penalty_raw = 0, details = data.frame()))
  }
  G <- block$G[obs_names, , drop = FALSE]
  freq <- model_solved$model$settings$freq
  model_variance <- rowSums((G %*% init$Sigma_0) * G)
  model_sd_pp <- freq * 100 * sqrt(pmax(model_variance, 0))
  sample_sd_pp <- penalty_config$sample_sd_pp[obs_names]
  target_sd_pp <- penalty_config$target_sd_pp[obs_names]
  target_sd_pp[!is.finite(target_sd_pp) | target_sd_pp <= 0] <- 0.50
  scaled_error <- (model_sd_pp - sample_sd_pp) / target_sd_pp
  penalty_raw <- sum(scaled_error^2)
  details <- data.frame(
    obs_name = obs_names,
    model_sd_pp = as.numeric(model_sd_pp),
    sample_sd_pp = as.numeric(sample_sd_pp),
    error_pp = as.numeric(model_sd_pp - sample_sd_pp),
    target_sd_pp = as.numeric(target_sd_pp),
    scaled_error = as.numeric(scaled_error)
  )
  list(
    penalty = penalty_weight * penalty_raw,
    penalty_raw = penalty_raw,
    details = details
  )
}

make_complete_gdp_sd_penalty_config <- function(Y,
                                                measurement_config,
                                                freq = 4,
                                                target_sd_pp = 0.50) {
  obs_names <- c(
    measurement_config$gdp_growth,
    names(measurement_config$surveys_gdp_growth)
  )
  obs_names <- unique(obs_names[!is.na(obs_names) & obs_names %in% colnames(Y)])
  if (length(obs_names) == 0) {
    stop("No GDP-growth measurements are available for the SD penalty.",
         call. = FALSE)
  }
  sample_sd_pp <- freq * 100 * apply(
    Y[, obs_names, drop = FALSE], 2, stats::sd, na.rm = TRUE
  )
  sample_sd_pp <- sample_sd_pp[is.finite(sample_sd_pp) & sample_sd_pp > 0]
  if (length(sample_sd_pp) == 0) {
    stop("GDP-growth standard deviations are all missing.", call. = FALSE)
  }
  list(
    obs_names = names(sample_sd_pp),
    sample_sd_pp = sample_sd_pp,
    target_sd_pp = stats::setNames(rep(target_sd_pp, length(sample_sd_pp)),
                                   names(sample_sd_pp))
  )
}

compute_complete_gdp_sd_penalty <- function(model_solved,
                                            Y,
                                            measurement_config,
                                            penalty_config,
                                            penalty_weight = 0) {
  if (is.null(penalty_config) || penalty_weight <= 0) {
    return(list(penalty = 0, penalty_raw = 0, details = data.frame()))
  }
  realized <- make_gdp_growth_measurement(
    model_solved = model_solved,
    obs_name = measurement_config$gdp_growth,
    meas_sd = 1
  )
  surveys <- make_survey_measurement(
    model_solved = model_solved,
    inflation = NULL,
    dollar_yields = NULL,
    gdp_growth = measurement_config$surveys_gdp_growth,
    meas_sd = 1
  )
  G_all <- rbind(realized$G, surveys$G)
  rownames(G_all) <- c(realized$names, surveys$names)
  obs_names <- Reduce(intersect, list(
    penalty_config$obs_names, rownames(G_all), colnames(Y)
  ))
  if (length(obs_names) == 0) {
    return(list(penalty = 0, penalty_raw = 0, details = data.frame()))
  }
  init <- make_complete_initial_distribution(model_solved)
  G <- G_all[obs_names, , drop = FALSE]
  freq <- model_solved$model$settings$freq
  model_variance <- rowSums((G %*% init$Sigma_0) * G)
  model_sd_pp <- freq * 100 * sqrt(pmax(model_variance, 0))
  sample_sd_pp <- penalty_config$sample_sd_pp[obs_names]
  target_sd_pp <- penalty_config$target_sd_pp[obs_names]
  target_sd_pp[!is.finite(target_sd_pp) | target_sd_pp <= 0] <- 0.50
  scaled_error <- (model_sd_pp - sample_sd_pp) / target_sd_pp
  penalty_raw <- sum(scaled_error^2)
  details <- data.frame(
    obs_name = obs_names,
    model_sd_pp = as.numeric(model_sd_pp),
    sample_sd_pp = as.numeric(sample_sd_pp),
    error_pp = as.numeric(model_sd_pp - sample_sd_pp),
    target_sd_pp = as.numeric(target_sd_pp),
    scaled_error = as.numeric(scaled_error)
  )
  list(
    penalty = penalty_weight * penalty_raw,
    penalty_raw = penalty_raw,
    details = details
  )
}

make_complete_ilb_share_penalty_config <- function(Y,
                                                   total_name = "d_total_obs",
                                                   ilb_name = "d_tips_obs",
                                                   target_sd_fraction = 0.02) {
  if (!all(c(total_name, ilb_name) %in% colnames(Y))) {
    stop("Cannot build ILB-share penalty: missing ", total_name, " or ",
         ilb_name, " in Y.", call. = FALSE)
  }
  sample_total <- mean(Y[, total_name], na.rm = TRUE)
  sample_ilb <- mean(Y[, ilb_name], na.rm = TRUE)
  if (!is.finite(sample_total) || sample_total <= 0 ||
      !is.finite(sample_ilb)) {
    stop("Invalid sample debt moments for ILB-share penalty.", call. = FALSE)
  }
  list(
    total_name = total_name,
    ilb_name = ilb_name,
    sample_share = sample_ilb / sample_total,
    sample_total = sample_total,
    sample_ilb = sample_ilb,
    target_sd_fraction = target_sd_fraction
  )
}

compute_complete_ilb_share_penalty <- function(model_solved,
                                               penalty_config,
                                               penalty_weight = 0,
                                               meas_sd = 1) {
  if (is.null(penalty_config) || penalty_weight <= 0) {
    return(list(penalty = 0, details = data.frame()))
  }
  init <- make_complete_initial_distribution(model_solved)
  debt_block <- make_gov_debt_measurement(
    model_solved = model_solved,
    total_name = penalty_config$total_name,
    pi_name = penalty_config$ilb_name,
    meas_sd = meas_sd
  )
  model_mean <- debt_block$mu + as.numeric(debt_block$G %*% init$rho_0)
  names(model_mean) <- debt_block$names
  model_total <- model_mean[[penalty_config$total_name]]
  model_ilb <- model_mean[[penalty_config$ilb_name]]
  if (!is.finite(model_total) || model_total <= 0 || !is.finite(model_ilb)) {
    return(list(penalty = 1e12, penalty_raw = 1e12,
                details = data.frame()))
  }
  model_share <- model_ilb / model_total
  target_sd <- penalty_config$target_sd_fraction
  if (!is.finite(target_sd) || target_sd <= 0) target_sd <- 0.02
  scaled_error <- (model_share - penalty_config$sample_share) / target_sd
  penalty_raw <- scaled_error^2
  details <- data.frame(
    model_share = model_share,
    sample_share = penalty_config$sample_share,
    error_fraction = model_share - penalty_config$sample_share,
    target_sd_fraction = target_sd,
    scaled_error = scaled_error,
    model_total = model_total,
    model_ilb = model_ilb,
    sample_total = penalty_config$sample_total,
    sample_ilb = penalty_config$sample_ilb
  )
  list(
    penalty = penalty_weight * penalty_raw,
    penalty_raw = penalty_raw,
    details = details
  )
}

make_complete_short_rate_sd_penalty_config <- function(Y,
                                                       measurement_config,
                                                       freq = 4,
                                                       target_sd_pp = 0.25) {
  short_name <- measurement_config$short_rate
  if (is.null(short_name) || !(short_name %in% colnames(Y))) {
    stop("Cannot build short-rate SD penalty: missing short-rate observation.",
         call. = FALSE)
  }
  sample_sd_pp <- freq * 100 * stats::sd(Y[, short_name], na.rm = TRUE)
  if (!is.finite(sample_sd_pp) || sample_sd_pp <= 0) {
    stop("Invalid sample short-rate standard deviation.", call. = FALSE)
  }
  list(
    obs_name = short_name,
    sample_sd_pp = sample_sd_pp,
    target_sd_pp = target_sd_pp
  )
}

compute_complete_short_rate_sd_penalty <- function(model_solved,
                                                   measurement_config,
                                                   penalty_config,
                                                   penalty_weight = 0,
                                                   meas_sd = 1) {
  if (is.null(penalty_config) || penalty_weight <= 0) {
    return(list(penalty = 0, details = data.frame()))
  }
  init <- make_complete_initial_distribution(model_solved)
  block <- make_short_rate_measurement(
    model_solved = model_solved,
    obs_name = penalty_config$obs_name,
    meas_sd = meas_sd
  )
  g <- block$G[penalty_config$obs_name, , drop = FALSE]
  freq <- model_solved$model$settings$freq
  model_sd_pp <- freq * 100 *
    sqrt(max(0, as.numeric(g %*% init$Sigma_0 %*% t(g))))
  target_sd_pp <- penalty_config$target_sd_pp
  if (!is.finite(target_sd_pp) || target_sd_pp <= 0) target_sd_pp <- 0.25
  scaled_error <- (model_sd_pp - penalty_config$sample_sd_pp) / target_sd_pp
  penalty_raw <- scaled_error^2
  details <- data.frame(
    obs_name = penalty_config$obs_name,
    model_sd_pp = model_sd_pp,
    sample_sd_pp = penalty_config$sample_sd_pp,
    error_pp = model_sd_pp - penalty_config$sample_sd_pp,
    target_sd_pp = target_sd_pp,
    scaled_error = scaled_error
  )
  list(
    penalty = penalty_weight * penalty_raw,
    penalty_raw = penalty_raw,
    details = details
  )
}

loglik_complete_model <- function(theta,
                                  base_spec,
                                  Y,
                                  measurement_config,
                                  meas_sd,
                                  estimate_blocks,
                                  share_bounds = c(0.05, 0.95),
                                  rho_bounds = c(0.50, 0.995),
                                  kappa_bounds = c(0.00, 0.50),
                                  xi_bounds = c(-20, 20),
                                  macro_phi_bounds = c(-0.995, 0.995),
                                  macro_phi_S_upper = Inf,
                                  macro_phi_C_upper = Inf,
                                  macro_phi_pi_upper = Inf,
                                  gov_rho_bounds = rho_bounds,
                                  good_deal_bound = Inf,
                                  good_deal_penalty_weight = 0,
                                  yield_mean_penalty_config = NULL,
                                  yield_mean_penalty_weight = 0,
                                  yield_sd_penalty_config = NULL,
                                  yield_sd_penalty_weight = 0,
                                  gdp_sd_penalty_config = NULL,
                                  gdp_sd_penalty_weight = 0,
                                  ilb_share_penalty_config = NULL,
                                  ilb_share_penalty_weight = 0,
                                  short_rate_sd_penalty_config = NULL,
                                  short_rate_sd_penalty_weight = 0,
                                  ph_tol = 1e-7,
                                  ph_max_iter = 500,
                                  ph_damping = 1) {
  out <- tryCatch({
    spec <- update_complete_spec(
      theta = theta,
      base_spec = base_spec,
      estimate_blocks = estimate_blocks,
      share_bounds = share_bounds,
      rho_bounds = rho_bounds,
      kappa_bounds = kappa_bounds,
      xi_bounds = xi_bounds,
      macro_phi_bounds = macro_phi_bounds,
      macro_phi_S_upper = macro_phi_S_upper,
      macro_phi_C_upper = macro_phi_C_upper,
      macro_phi_pi_upper = macro_phi_pi_upper,
      gov_rho_bounds = gov_rho_bounds
    )
    model <- make_complete_model_from_spec(spec)
    solved <- solve_complete_model(
      model = model,
      use_eh_only = FALSE,
      tol = ph_tol,
      max_iter = ph_max_iter,
      damping = ph_damping,
      accelerate = TRUE
    )
    if (!isTRUE(solved$converged)) {
      return(1e12)
    }
    StateSpace <- build_SS_complete(
      Y = Y,
      model_solved = solved,
      measurement_config = measurement_config,
      meas_sd = meas_sd
    )
    KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
    objective <- -KF_out$loglik
    
    if (is.finite(good_deal_bound) && good_deal_penalty_weight > 0) {
      good_deal <- compute_complete_good_deal_unconditional(solved)
      excess_sq <- max(0, good_deal$annualized_mean_q - good_deal_bound^2)
      objective <- objective + good_deal_penalty_weight * excess_sq^2
    }
    if (!is.null(yield_mean_penalty_config) &&
        yield_mean_penalty_weight > 0) {
      yield_mean_penalty <- compute_complete_yield_mean_penalty(
        model_solved = solved,
        Y = Y,
        measurement_config = measurement_config,
        penalty_config = yield_mean_penalty_config,
        penalty_weight = yield_mean_penalty_weight
      )
      objective <- objective + yield_mean_penalty$penalty
    }
    if (!is.null(yield_sd_penalty_config) && yield_sd_penalty_weight > 0) {
      yield_sd_penalty <- compute_complete_yield_sd_penalty(
        model_solved = solved,
        Y = Y,
        measurement_config = measurement_config,
        penalty_config = yield_sd_penalty_config,
        penalty_weight = yield_sd_penalty_weight
      )
      objective <- objective + yield_sd_penalty$penalty
    }
    if (!is.null(gdp_sd_penalty_config) && gdp_sd_penalty_weight > 0) {
      gdp_sd_penalty <- compute_complete_gdp_sd_penalty(
        model_solved = solved,
        Y = Y,
        measurement_config = measurement_config,
        penalty_config = gdp_sd_penalty_config,
        penalty_weight = gdp_sd_penalty_weight
      )
      objective <- objective + gdp_sd_penalty$penalty
    }
    if (!is.null(ilb_share_penalty_config) &&
        ilb_share_penalty_weight > 0) {
      ilb_share_penalty <- compute_complete_ilb_share_penalty(
        model_solved = solved,
        penalty_config = ilb_share_penalty_config,
        penalty_weight = ilb_share_penalty_weight
      )
      objective <- objective + ilb_share_penalty$penalty
    }
    if (!is.null(short_rate_sd_penalty_config) &&
        short_rate_sd_penalty_weight > 0) {
      short_rate_sd_penalty <- compute_complete_short_rate_sd_penalty(
        model_solved = solved,
        measurement_config = measurement_config,
        penalty_config = short_rate_sd_penalty_config,
        penalty_weight = short_rate_sd_penalty_weight
      )
      objective <- objective + short_rate_sd_penalty$penalty
    }
    
    objective
  }, error = function(e) {
    1e12
  })
  
  if (!is.finite(out)) 1e12 else out
}

decompose_complete_objective <- function(theta,
                                         base_spec,
                                         Y,
                                         measurement_config,
                                         meas_sd,
                                         estimate_blocks,
                                         share_bounds = c(0.05, 0.95),
                                         rho_bounds = c(0.50, 0.995),
                                         kappa_bounds = c(0.00, 0.50),
                                         xi_bounds = c(-20, 20),
                                         macro_phi_bounds = c(-0.995, 0.995),
                                         macro_phi_S_upper = Inf,
                                         macro_phi_C_upper = Inf,
                                         macro_phi_pi_upper = Inf,
                                         gov_rho_bounds = rho_bounds,
                                         good_deal_bound = Inf,
                                         good_deal_penalty_weight = 0,
                                         yield_mean_penalty_config = NULL,
                                         yield_mean_penalty_weight = 0,
                                         yield_sd_penalty_config = NULL,
                                         yield_sd_penalty_weight = 0,
                                         gdp_sd_penalty_config = NULL,
                                         gdp_sd_penalty_weight = 0,
                                         ilb_share_penalty_config = NULL,
                                         ilb_share_penalty_weight = 0,
                                         short_rate_sd_penalty_config = NULL,
                                         short_rate_sd_penalty_weight = 0,
                                         ph_tol = 1e-7,
                                         ph_max_iter = 500,
                                         ph_damping = 1) {
  spec <- update_complete_spec(
    theta = theta,
    base_spec = base_spec,
    estimate_blocks = estimate_blocks,
    share_bounds = share_bounds,
    rho_bounds = rho_bounds,
    kappa_bounds = kappa_bounds,
    xi_bounds = xi_bounds,
    macro_phi_bounds = macro_phi_bounds,
    macro_phi_S_upper = macro_phi_S_upper,
    macro_phi_C_upper = macro_phi_C_upper,
    macro_phi_pi_upper = macro_phi_pi_upper,
    gov_rho_bounds = gov_rho_bounds
  )
  solved <- solve_complete_model(
    model = make_complete_model_from_spec(spec),
    use_eh_only = FALSE,
    tol = ph_tol,
    max_iter = ph_max_iter,
    damping = ph_damping,
    accelerate = TRUE
  )
  if (!isTRUE(solved$converged)) {
    return(list(raw = NA_real_, good_deal = NA_real_, yield_mean = NA_real_,
                yield_sd = NA_real_, gdp_sd = NA_real_,
                ilb_share = NA_real_, short_rate_sd = NA_real_, total = 1e12))
  }
  StateSpace <- build_SS_complete(
    Y = Y,
    model_solved = solved,
    measurement_config = measurement_config,
    meas_sd = meas_sd
  )
  KF_out <- KF_filter_cpp(as.matrix(Y), StateSpace)
  raw <- -KF_out$loglik
  good_deal <- 0
  yield_mean <- 0
  yield_sd <- 0
  gdp_sd <- 0
  ilb_share <- 0
  short_rate_sd <- 0
  if (is.finite(good_deal_bound) && good_deal_penalty_weight > 0) {
    gd <- compute_complete_good_deal_penalty(
      model_solved = solved,
      bound = good_deal_bound,
      penalty_weight = good_deal_penalty_weight
    )
    good_deal <- gd$penalty
  }
  if (!is.null(yield_mean_penalty_config) &&
      yield_mean_penalty_weight > 0) {
    ym <- compute_complete_yield_mean_penalty(
      model_solved = solved,
      Y = Y,
      measurement_config = measurement_config,
      penalty_config = yield_mean_penalty_config,
      penalty_weight = yield_mean_penalty_weight
    )
    yield_mean <- ym$penalty
  }
  if (!is.null(yield_sd_penalty_config) && yield_sd_penalty_weight > 0) {
    ys <- compute_complete_yield_sd_penalty(
      model_solved = solved,
      Y = Y,
      measurement_config = measurement_config,
      penalty_config = yield_sd_penalty_config,
      penalty_weight = yield_sd_penalty_weight
    )
    yield_sd <- ys$penalty
  }
  if (!is.null(gdp_sd_penalty_config) && gdp_sd_penalty_weight > 0) {
    gs <- compute_complete_gdp_sd_penalty(
      model_solved = solved,
      Y = Y,
      measurement_config = measurement_config,
      penalty_config = gdp_sd_penalty_config,
      penalty_weight = gdp_sd_penalty_weight
    )
    gdp_sd <- gs$penalty
  }
  if (!is.null(ilb_share_penalty_config) &&
      ilb_share_penalty_weight > 0) {
    ilb <- compute_complete_ilb_share_penalty(
      model_solved = solved,
      penalty_config = ilb_share_penalty_config,
      penalty_weight = ilb_share_penalty_weight
    )
    ilb_share <- ilb$penalty
  }
  if (!is.null(short_rate_sd_penalty_config) &&
      short_rate_sd_penalty_weight > 0) {
    sr <- compute_complete_short_rate_sd_penalty(
      model_solved = solved,
      measurement_config = measurement_config,
      penalty_config = short_rate_sd_penalty_config,
      penalty_weight = short_rate_sd_penalty_weight
    )
    short_rate_sd <- sr$penalty
  }
  list(
    raw = raw,
    good_deal = good_deal,
    yield_mean = yield_mean,
    yield_sd = yield_sd,
    gdp_sd = gdp_sd,
    ilb_share = ilb_share,
    short_rate_sd = short_rate_sd,
    total = raw + good_deal + yield_mean + yield_sd + gdp_sd +
      ilb_share + short_rate_sd
  )
}

loglik_complete_private_PH <- function(theta,
                                       base_spec,
                                       Y,
                                       measurement_config,
                                       meas_sd,
                                       estimate_share = TRUE,
                                       estimate_rho = TRUE,
                                       share_bounds = c(0.05, 0.95),
                                       rho_bounds = c(0.50, 0.995),
                                       good_deal_bound = Inf,
                                       good_deal_penalty_weight = 0,
                                       yield_mean_penalty_config = NULL,
                                       yield_mean_penalty_weight = 0,
                                       yield_sd_penalty_config = NULL,
                                       yield_sd_penalty_weight = 0,
                                       ilb_share_penalty_config = NULL,
                                       ilb_share_penalty_weight = 0,
                                       short_rate_sd_penalty_config = NULL,
                                       short_rate_sd_penalty_weight = 0,
                                       ph_tol = 1e-7,
                                       ph_max_iter = 500,
                                       ph_damping = 1) {
  estimate_blocks <- c("arbitrage", "private_shocks", "private_loadings")
  if (isTRUE(estimate_share)) estimate_blocks <- c(estimate_blocks, "private_share")
  if (isTRUE(estimate_rho)) estimate_blocks <- c(estimate_blocks, "private_rho")
  loglik_complete_model(
    theta = theta,
    base_spec = base_spec,
    Y = Y,
    measurement_config = measurement_config,
    meas_sd = meas_sd,
    estimate_blocks = estimate_blocks,
    share_bounds = share_bounds,
    rho_bounds = rho_bounds,
    good_deal_bound = good_deal_bound,
    good_deal_penalty_weight = good_deal_penalty_weight,
    yield_mean_penalty_config = yield_mean_penalty_config,
    yield_mean_penalty_weight = yield_mean_penalty_weight,
    yield_sd_penalty_config = yield_sd_penalty_config,
    yield_sd_penalty_weight = yield_sd_penalty_weight,
    ilb_share_penalty_config = ilb_share_penalty_config,
    ilb_share_penalty_weight = ilb_share_penalty_weight,
    short_rate_sd_penalty_config = short_rate_sd_penalty_config,
    short_rate_sd_penalty_weight = short_rate_sd_penalty_weight,
    ph_tol = ph_tol,
    ph_max_iter = ph_max_iter,
    ph_damping = ph_damping
  )
}

estimate_complete_model <- function(theta_init,
                                    base_spec,
                                    Y,
                                    measurement_config,
                                    meas_sd,
                                    estimate_blocks,
                                    estimate = TRUE,
                                    share_bounds = c(0.05, 0.95),
                                    rho_bounds = c(0.50, 0.995),
                                    kappa_bounds = c(0.00, 0.50),
                                    xi_bounds = c(-20, 20),
                                    macro_phi_bounds = c(-0.995, 0.995),
                                    macro_phi_S_upper = Inf,
                                    macro_phi_C_upper = Inf,
                                    macro_phi_pi_upper = Inf,
                                    gov_rho_bounds = rho_bounds,
                                    nb_loops = 1,
                                    methods = c("nlminb", "BFGS"),
                                    maxit = c(nlminb = 100, BFGS = 200),
                                    good_deal_bound = Inf,
                                    good_deal_penalty_weight = 0,
                                    yield_mean_penalty_config = NULL,
                                    yield_mean_penalty_weight = 0,
                                    yield_sd_penalty_config = NULL,
                                    yield_sd_penalty_weight = 0,
                                    gdp_sd_penalty_config = NULL,
                                    gdp_sd_penalty_weight = 0,
                                    ilb_share_penalty_config = NULL,
                                    ilb_share_penalty_weight = 0,
                                    short_rate_sd_penalty_config = NULL,
                                    short_rate_sd_penalty_weight = 0,
                                    ph_tol = 1e-7,
                                    ph_max_iter = 500,
                                    ph_damping = 1) {
  theta <- theta_init
  optim_history <- list()
  make_optim_control <- function(method, method_maxit, theta_current) {
    parscale <- pmax(abs(theta_current), 0.1)
    names(parscale) <- names(theta_current)
    if (identical(method, "nlminb")) {
      return(list(
        trace = TRUE,
        eval.max = method_maxit,
        iter.max = method_maxit,
        rel.tol = 1e-10,
        x.tol = 1e-8,
        kkt = FALSE
      ))
    }
    list(
      trace = TRUE,
      maxit = method_maxit,
      reltol = 1e-10,
      parscale = parscale,
      kkt = FALSE
    )
  }

  objective <- function(theta_candidate) {
    loglik_complete_model(
      theta = theta_candidate,
      base_spec = base_spec,
      Y = Y,
      measurement_config = measurement_config,
      meas_sd = meas_sd,
      estimate_blocks = estimate_blocks,
      share_bounds = share_bounds,
      rho_bounds = rho_bounds,
      kappa_bounds = kappa_bounds,
      xi_bounds = xi_bounds,
      macro_phi_bounds = macro_phi_bounds,
      macro_phi_S_upper = macro_phi_S_upper,
      macro_phi_C_upper = macro_phi_C_upper,
      macro_phi_pi_upper = macro_phi_pi_upper,
      gov_rho_bounds = gov_rho_bounds,
      good_deal_bound = good_deal_bound,
      good_deal_penalty_weight = good_deal_penalty_weight,
      yield_mean_penalty_config = yield_mean_penalty_config,
      yield_mean_penalty_weight = yield_mean_penalty_weight,
      yield_sd_penalty_config = yield_sd_penalty_config,
      yield_sd_penalty_weight = yield_sd_penalty_weight,
      gdp_sd_penalty_config = gdp_sd_penalty_config,
      gdp_sd_penalty_weight = gdp_sd_penalty_weight,
      ilb_share_penalty_config = ilb_share_penalty_config,
      ilb_share_penalty_weight = ilb_share_penalty_weight,
      short_rate_sd_penalty_config = short_rate_sd_penalty_config,
      short_rate_sd_penalty_weight = short_rate_sd_penalty_weight,
      ph_tol = ph_tol,
      ph_max_iter = ph_max_iter,
      ph_damping = ph_damping
    )
  }
  
  if (!isTRUE(estimate)) {
    return(list(theta = theta, optim_history = optim_history))
  }
  
  for (loop in seq_len(nb_loops)) {
    message("--- Complete PH block loop ", loop, " ---")
    for (method in methods) {
      method_maxit <- if (method %in% names(maxit)) maxit[[method]] else max(maxit)
      value_before <- objective(theta)
      message("Starting ", method, " from objective: ", round(value_before, 4))
      
      res.optim <- optimx(
        par = theta,
        fn = objective,
        method = method,
        control = make_optim_control(method, method_maxit, theta)
      )
      
      res_df <- as.data.frame(res.optim)
      best_row <- which.min(res_df$value)
      theta_candidate <- as.numeric(res_df[best_row, names(theta_init), drop = TRUE])
      names(theta_candidate) <- names(theta_init)
      value_candidate <- objective(theta_candidate)
      max_move <- max(abs(theta_candidate - theta))
      
      message("--- Objective after ", method, ": ", round(value_candidate, 4),
              " ; max |delta theta| = ", signif(max_move, 4), " ---")
      if (is.finite(value_candidate) && value_candidate <= value_before) {
        theta <- theta_candidate
      } else {
        message("Keeping previous theta because the candidate objective is worse or invalid.")
      }
      optim_history[[length(optim_history) + 1]] <- res.optim
    }
  }
  
  list(theta = theta, optim_history = optim_history)
}

estimate_complete_private_PH <- function(theta_init,
                                         base_spec,
                                         Y,
                                         measurement_config,
                                         meas_sd,
                                         estimate = TRUE,
                                         estimate_share = TRUE,
                                         estimate_rho = TRUE,
                                         estimate_kappa = TRUE,
                                         estimate_xi = TRUE,
                                         share_bounds = c(0.05, 0.95),
                                         rho_bounds = c(0.50, 0.995),
                                         kappa_bounds = c(0.00, 0.50),
                                         xi_bounds = c(-20, 20),
                                         nb_loops = 1,
                                         methods = c("nlminb", "BFGS"),
                                         maxit = c(nlminb = 100, BFGS = 200),
                                         good_deal_bound = Inf,
                                         good_deal_penalty_weight = 0,
                                         yield_mean_penalty_config = NULL,
                                         yield_mean_penalty_weight = 0,
                                         yield_sd_penalty_config = NULL,
                                         yield_sd_penalty_weight = 0,
                                         gdp_sd_penalty_config = NULL,
                                         gdp_sd_penalty_weight = 0,
                                         ilb_share_penalty_config = NULL,
                                         ilb_share_penalty_weight = 0,
                                         short_rate_sd_penalty_config = NULL,
                                         short_rate_sd_penalty_weight = 0,
                                         ph_tol = 1e-7,
                                         ph_max_iter = 500,
                                         ph_damping = 1) {
  estimate_blocks <- c("arbitrage", "private_shocks", "private_loadings")
  if (isTRUE(estimate_share)) estimate_blocks <- c(estimate_blocks, "private_share")
  if (isTRUE(estimate_rho)) estimate_blocks <- c(estimate_blocks, "private_rho")
  if (isTRUE(estimate_kappa)) estimate_blocks <- c(estimate_blocks, "private_error_correction")
  if (isTRUE(estimate_xi)) estimate_blocks <- c(estimate_blocks, "private_inflation_tilt")
  estimate_complete_model(
    theta_init = theta_init,
    base_spec = base_spec,
    Y = Y,
    measurement_config = measurement_config,
    meas_sd = meas_sd,
    estimate_blocks = estimate_blocks,
    estimate = estimate,
    share_bounds = share_bounds,
    rho_bounds = rho_bounds,
    kappa_bounds = kappa_bounds,
    xi_bounds = xi_bounds,
    nb_loops = nb_loops,
    methods = methods,
    maxit = maxit,
    good_deal_bound = good_deal_bound,
    good_deal_penalty_weight = good_deal_penalty_weight,
    yield_mean_penalty_config = yield_mean_penalty_config,
    yield_mean_penalty_weight = yield_mean_penalty_weight,
    yield_sd_penalty_config = yield_sd_penalty_config,
    yield_sd_penalty_weight = yield_sd_penalty_weight,
    gdp_sd_penalty_config = gdp_sd_penalty_config,
    gdp_sd_penalty_weight = gdp_sd_penalty_weight,
    ilb_share_penalty_config = ilb_share_penalty_config,
    ilb_share_penalty_weight = ilb_share_penalty_weight,
    short_rate_sd_penalty_config = short_rate_sd_penalty_config,
    short_rate_sd_penalty_weight = short_rate_sd_penalty_weight,
    ph_tol = ph_tol,
    ph_max_iter = ph_max_iter,
    ph_damping = ph_damping
  )
}

make_complete_estimation_inputs <- function(H = 120L,
                                            freq = 4,
                                            first_date = NULL,
                                            last_date = NULL,
                                            dollar_yield_maturities =
                                              c(4L, 8L, 20L, 40L, 80L, 120L),
                                            pi_yield_maturities =
                                              c(20L, 40L, 80L),
                                            inflation_survey_horizons =
                                              c(CPI1_quarterly = 4L,
                                                CPI10_quarterly = 40L),
                                            dollar_yield_survey_horizons =
                                              c(BILL1_quarterly = 4L,
                                                BILL10_quarterly = 40L),
                                            gdp_growth_survey_horizons =
                                              c(RGDP1_quarterly = 4L,
                                                RGDP10_quarterly = 40L),
                                            sd_inflation = 0.001,
                                            sd_short_rate = 0.001,
                                            sd_gdp_growth = 0.002,
                                            sd_yields_dollar = 0.001,
                                            sd_yields_pi = 0.0015,
                                            sd_surveys_inflation = 0.001,
                                            sd_surveys_dollar_yields = 0.001,
                                            sd_surveys_gdp_growth = 0.002,
                                            issuance_relevance_share = 0.025,
                                            issuance_relative_sd = 0.20,
                                            nominal_min_sd = 5e-5,
                                            tips_min_sd = 1e-4,
                                            nominal_zero_sd = 2.5e-4,
                                            tips_zero_sd = 1e-4,
                                            total_debt_sd = 0.005,
                                            tips_debt_sd = 0.002,
                                            private_PH_holdings_relative_sd = 0.30,
                                            private_PH_holdings_min_sd = 0.005,
                                            private_PH_pi_backcast_sd = 0.015,
                                            include_private_PH_pi_backcast = TRUE,
                                            issuance_tips_ma_window = 4,
                                            dy_exclude_dates = NULL,
                                            issuance_dollar_groups = NULL,
                                            issuance_pi_groups = NULL) {
  measurement_config <- make_complete_measurement_config(
    H = H,
    dollar_yield_maturities = dollar_yield_maturities,
    pi_yield_maturities = pi_yield_maturities,
    inflation_survey_horizons = inflation_survey_horizons,
    dollar_yield_survey_horizons = dollar_yield_survey_horizons,
    gdp_growth_survey_horizons = gdp_growth_survey_horizons,
    include_surveys = TRUE,
    include_issuance = TRUE,
    include_private_PH_holdings = TRUE,
    include_private_PH_pi_backcast = include_private_PH_pi_backcast,
    issuance_dollar_groups = issuance_dollar_groups,
    issuance_pi_groups = issuance_pi_groups
  )
  
  obs <- make_complete_observation_matrix(
    measurement_config = measurement_config,
    first_date = first_date,
    last_date = last_date,
    freq = freq,
    issuance_tips_ma_window = issuance_tips_ma_window,
    dy_exclude_dates = dy_exclude_dates
  )
  
  meas_sd <- make_complete_meas_sd(
    measurement_config = measurement_config,
    obs = obs,
    sd_inflation = sd_inflation,
    sd_short_rate = sd_short_rate,
    sd_gdp_growth = sd_gdp_growth,
    sd_yields_dollar = sd_yields_dollar,
    sd_yields_pi = sd_yields_pi,
    sd_surveys_inflation = sd_surveys_inflation,
    sd_surveys_dollar_yields = sd_surveys_dollar_yields,
    sd_surveys_gdp_growth = sd_surveys_gdp_growth,
    issuance_relevance_share = issuance_relevance_share,
    issuance_relative_sd = issuance_relative_sd,
    nominal_min_sd = nominal_min_sd,
    tips_min_sd = tips_min_sd,
    nominal_zero_sd = nominal_zero_sd,
    tips_zero_sd = tips_zero_sd,
    total_debt_sd = total_debt_sd,
    tips_debt_sd = tips_debt_sd,
    private_PH_holdings_relative_sd = private_PH_holdings_relative_sd,
    private_PH_holdings_min_sd = private_PH_holdings_min_sd,
    private_PH_pi_backcast_sd = private_PH_pi_backcast_sd
  )
  
  list(
    measurement_config = measurement_config,
    obs = obs,
    Y = obs$Y,
    meas_sd = meas_sd
  )
}

make_complete_private_PH_estimation_inputs <- make_complete_estimation_inputs

plot_complete_model_fit <- function(Y,
                                    dates,
                                    KF_out,
                                    output_file = "Results/figures/model/complete_model_fit.pdf",
                                    type = c("updated", "predicted"),
                                    panels_per_page = 12) {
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
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  n_series <- ncol(Y)
  pages <- split(seq_len(n_series), ceiling(seq_len(n_series) / panels_per_page))
  
  for (idx in pages) {
    n_panels <- length(idx)
    n_rows <- ceiling(n_panels / 3)
    par(mfrow = c(n_rows, 3), mar = c(2.5, 2.8, 2, 0.8), oma = c(0, 0, 1, 0))
    
    for (j in idx) {
      y_data <- Y[, j]
      y_fit <- fitted[, j]
      ok <- is.finite(y_data) | is.finite(y_fit)
      yy <- range(c(y_data, y_fit), na.rm = TRUE)
      if (!all(is.finite(yy))) {
        yy <- c(-1, 1)
      }
      
      plot(dates, y_data, type = "l", lwd = 1, col = "black",
           xlab = "", ylab = "", main = colnames(Y)[j], ylim = yy)
      points(dates[is.finite(y_data)], y_data[is.finite(y_data)],
             pch = 16, cex = 0.45, col = "black")
      lines(dates[ok], y_fit[ok], lwd = 1, col = "red")
      abline(h = 0, col = "gray85", lty = 3)
      legend("topright", legend = c("data", type),
             col = c("black", "red"), lty = 1, lwd = 1,
             bty = "n", cex = 0.7)
    }
    
    mtext(paste("Complete model fit -", type), outer = TRUE, cex = 1)
  }
  
  invisible(output_file)
}

compute_complete_yield_fevd <- function(model_solved,
                                        maturities = c(`2y` = 8L, `5y` = 20L,
                                                       `10y` = 40L),
                                        horizons = c(`1q` = 1L, `1y` = 4L,
                                                     `5y` = 20L),
                                        shock_groups = NULL,
                                        detailed = FALSE) {
  model <- model_solved$model
  Phi <- model$Phi
  Sigma <- model$Sigma
  shock_impact <- complete_shock_impact(model)
  state_names <- names(model$mu)
  if (is.null(state_names)) state_names <- rownames(Sigma)
  if (is.null(state_names)) state_names <- rownames(Phi)
  if (is.null(state_names)) state_names <- paste0("w", seq_along(model$mu))
  rownames(Phi) <- colnames(Phi) <- rownames(Sigma) <- colnames(Sigma) <-
    state_names
  rownames(shock_impact) <- colnames(shock_impact) <- state_names
  
  if (is.null(shock_groups)) {
    shock_groups <- list(
      Macro = c("L", "S", "C", "pi", "g"),
      Government = c("d_G", "ell_G_M", "ell_G_pi"),
      `Private PH` = c("d_P_dollar", "d_P_pi")
    )
  }
  if (isTRUE(detailed)) {
    shock_groups <- stats::setNames(as.list(state_names), state_names)
  }
  shock_groups <- lapply(shock_groups, intersect, y = state_names)
  shock_groups <- shock_groups[lengths(shock_groups) > 0L]
  if (length(shock_groups) == 0L) {
    stop("No shock groups overlap with model state names.", call. = FALSE)
  }
  
  maturity_names <- names(maturities)
  h_vec <- as.integer(maturities)
  if (is.null(maturity_names)) maturity_names <- paste0(h_vec, "q")
  names(h_vec) <- maturity_names
  if (any(!is.finite(h_vec)) || any(h_vec < 1L) || any(h_vec > model$H)) {
    stop("maturities must be between 1 and model$H.", call. = FALSE)
  }
  
  horizon_names <- names(horizons)
  H_vec <- as.integer(horizons)
  if (is.null(horizon_names)) horizon_names <- paste0(H_vec, "q")
  names(H_vec) <- horizon_names
  if (any(!is.finite(H_vec)) || any(H_vec < 1L)) {
    stop("horizons must be positive integers.", call. = FALSE)
  }
  
  freq <- model$settings$freq
  model_eh <- initialize_ph_bonds_eh(model)
  model_eh$model <- model
  
  yield_loading <- function(solution, curve, maturity) {
    A <- switch(curve,
                dollar = solution$A_dollar,
                pi = solution$A_pi,
                stop("Unknown curve: ", curve, call. = FALSE))
    A_h <- if (!is.null(colnames(A))) {
      as.numeric(A[maturity, state_names])
    } else {
      as.numeric(A[maturity, seq_along(state_names)])
    }
    -freq * 100 * A_h / maturity
  }
  
  expected_inflation_loading <- function(maturity) {
    c_pi <- if (!is.null(rownames(model$mu_pi1))) {
      as.numeric(model$mu_pi1[state_names, , drop = TRUE])
    } else {
      as.numeric(model$mu_pi1[seq_along(state_names), , drop = TRUE])
    }
    Phi_sum <- matrix(0, length(state_names), length(state_names),
                      dimnames = list(state_names, state_names))
    Phi_power <- diag(length(state_names))
    dimnames(Phi_power) <- list(state_names, state_names)
    for (hh in seq_len(maturity)) {
      Phi_power <- Phi %*% Phi_power
      Phi_sum <- Phi_sum + Phi_power
    }
    freq * 100 * as.numeric(c_pi %*% Phi_sum) / maturity
  }
  
  object_loadings <- function(maturity) {
    y_nominal <- yield_loading(model_solved, "dollar", maturity)
    y_nominal_eh <- yield_loading(model_eh, "dollar", maturity)
    y_real <- yield_loading(model_solved, "pi", maturity)
    y_real_eh <- yield_loading(model_eh, "pi", maturity)
    exp_pi <- expected_inflation_loading(maturity)
    
    ntp <- y_nominal - y_nominal_eh
    beir <- y_nominal - y_real
    irp <- beir - exp_pi
    rtp <- ntp - irp
    
    list(
      `Nominal yield` = y_nominal,
      `Nominal term premium` = ntp,
      `Real yield` = y_real,
      `Real term premium` = rtp,
      BEIR = beir,
      `Inflation risk premium` = irp
    )
  }
  
  fe_variance <- function(loading, horizon, Sigma_part) {
    variance <- 0
    Phi_power <- diag(length(state_names))
    dimnames(Phi_power) <- list(state_names, state_names)
    b <- matrix(loading, nrow = 1)
    colnames(b) <- state_names
    for (jj in seq_len(horizon)) {
      variance <- variance +
        as.numeric(b %*% Phi_power %*% Sigma_part %*%
                     t(Phi_power) %*% t(b))
      Phi_power <- Phi %*% Phi_power
    }
    max(variance, 0)
  }
  
  rows <- list()
  k <- 0L
  for (maturity_name in names(h_vec)) {
    maturity <- h_vec[[maturity_name]]
    loadings <- object_loadings(maturity)
    for (object in names(loadings)) {
      loading <- loadings[[object]]
      for (horizon_name in names(H_vec)) {
        horizon <- H_vec[[horizon_name]]
        total_var <- fe_variance(loading, horizon, Sigma)
        for (group in names(shock_groups)) {
          idx <- shock_groups[[group]]
          impact_g <- shock_impact[, idx, drop = FALSE]
          Sigma_g <- impact_g %*% t(impact_g)
          contrib_var <- fe_variance(loading, horizon, Sigma_g)
          k <- k + 1L
          rows[[k]] <- data.frame(
            maturity = maturity_name,
            h = maturity,
            object = object,
            horizon = horizon_name,
            horizon_quarters = horizon,
            shock_group = group,
            variance = total_var,
            contribution = contrib_var,
            share = if (total_var > 0) contrib_var / total_var else NA_real_,
            share_percent = if (total_var > 0) 100 * contrib_var / total_var else NA_real_
          )
        }
      }
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

format_complete_yield_fevd_wide <- function(fevd,
                                            group_order = c("Macro",
                                                            "Government",
                                                            "Private PH"),
                                            object_order = c("Nominal yield",
                                                             "Nominal term premium",
                                                             "Real yield",
                                                             "Real term premium",
                                                             "BEIR",
                                                             "Inflation risk premium")) {
  group_order <- intersect(group_order, unique(fevd$shock_group))
  other_groups <- setdiff(unique(fevd$shock_group), group_order)
  group_order <- c(group_order, other_groups)
  
  keys <- unique(fevd[, c("maturity", "h", "object", "horizon",
                         "horizon_quarters")])
  keys$object_order <- match(keys$object, object_order)
  keys$object_order[is.na(keys$object_order)] <- length(object_order) +
    seq_len(sum(is.na(keys$object_order)))
  out <- keys[order(keys$h, keys$object_order, keys$horizon_quarters), ,
              drop = FALSE]
  for (group in group_order) {
    vals <- fevd[fevd$shock_group == group,
                 c("maturity", "object", "horizon", "share_percent"),
                 drop = FALSE]
    names(vals)[names(vals) == "share_percent"] <- group
    out <- merge(out, vals, by = c("maturity", "object", "horizon"),
                 all.x = TRUE, sort = FALSE)
  }
  out <- out[order(out$h, out$object_order, out$horizon_quarters), ,
             drop = FALSE]
  out$object_order <- NULL
  rownames(out) <- NULL
  out
}

write_complete_yield_fevd_latex <- function(fevd_wide,
                                            output_file,
                                            caption,
                                            label,
                                            group_cols = c("Macro",
                                                           "Government",
                                                           "Private PH"),
                                            digits = 1,
                                            font_size = "\\scriptsize",
                                            array_stretch = NULL,
                                            add_object_block_lines = TRUE) {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  group_cols <- intersect(group_cols, names(fevd_wide))
  group_labels <- c(
    Macro = "Macro",
    Government = "Government",
    `Private PH` = "Private PH",
    L = "$L$",
    S = "$S$",
    C = "$C$",
    pi = "$\\pi$",
    g = "$g$",
    d_G = "$d_G$",
    ell_G_M = "$\\ell_G^M$",
    ell_G_pi = "$\\ell_G^\\pi$",
    d_P_dollar = "$d_P^\\$$",
    d_P_pi = "$d_P^\\pi$"
  )
  header_group_cols <- ifelse(group_cols %in% names(group_labels),
                              unname(group_labels[group_cols]), group_cols)
  fmt <- function(x) {
    ifelse(is.finite(x), formatC(x, format = "f", digits = digits), "")
  }
  
  con <- file(output_file, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines("\\begin{table}[p]", con)
  writeLines("\\centering", con)
  writeLines(font_size, con)
  if (!is.null(array_stretch)) {
    writeLines(
      paste0("\\renewcommand{\\arraystretch}{", array_stretch, "}"),
      con
    )
  }
  writeLines("\\setlength{\\tabcolsep}{4pt}", con)
  writeLines(paste0("\\caption{", caption, "}"), con)
  writeLines(paste0("\\label{", label, "}"), con)
  writeLines("\\begin{threeparttable}", con)
  col_spec <- paste0("@{\\extracolsep{\\fill}}ll",
                     paste(rep("r", length(group_cols)), collapse = ""),
                     "@{}")
  writeLines(paste0("\\begin{tabular*}{\\textwidth}{", col_spec, "}"), con)
  writeLines("\\toprule", con)
  writeLines(paste0(paste(c("Object", "Horizon", header_group_cols),
                          collapse = " & "),
                    "\\\\"), con)
  writeLines("\\midrule", con)
  
  maturities <- unique(fevd_wide$maturity)
  maturity_title <- function(x) {
    sub("y$", "-year yield", x)
  }
  for (mm in seq_along(maturities)) {
    maturity <- maturities[[mm]]
    panel <- fevd_wide[fevd_wide$maturity == maturity, , drop = FALSE]
    if (mm > 1L) {
      writeLines("\\midrule", con)
    }
    writeLines(paste0("\\multicolumn{", 2 + length(group_cols),
                      "}{l}{\\textbf{", maturity_title(maturity),
                      "}}\\\\"), con)
    writeLines("\\midrule", con)
    for (ii in seq_len(nrow(panel))) {
      if (isTRUE(add_object_block_lines) && ii > 1L &&
          panel$object[ii] != panel$object[ii - 1L] &&
          panel$object[ii] %in% c("Real yield", "BEIR")) {
        writeLines("\\midrule", con)
      }
      vals <- fmt(as.numeric(panel[ii, group_cols, drop = TRUE]))
      line <- paste(c(panel$object[ii], panel$horizon[ii], vals),
                    collapse = " & ")
      writeLines(paste0(line, "\\\\"), con)
    }
    if (maturity != tail(maturities, 1L)) {
      writeLines("\\addlinespace", con)
    }
  }
  
  writeLines("\\bottomrule", con)
  writeLines("\\end{tabular*}", con)
  writeLines("\\begin{tablenotes}", con)
  writeLines("\\footnotesize", con)
  writeLines("\\item \\textit{Note.} Entries are shares of forecast-error variance, in percent. Shocks are grouped by macroeconomic, government supply, and private preferred-habitat factors.", con)
  writeLines("\\end{tablenotes}", con)
  writeLines("\\end{threeparttable}", con)
  writeLines("\\end{table}", con)
  invisible(output_file)
}

compute_complete_prices_of_risk <- function(model_solved) {
  if (is.null(model_solved$prices_of_risk)) {
    model_solved <- add_complete_prices_of_risk(model_solved)
  }
  model_solved$prices_of_risk
}

extract_complete_current_states <- function(KF_out,
                                            StateSpace,
                                            type = c("updated", "predicted")) {
  type <- match.arg(type)
  W <- if (type == "updated") KF_out$W.updated else KF_out$W.predicted
  n_current <- length(StateSpace$Ew)
  states <- t(W[seq_len(n_current), , drop = FALSE])
  colnames(states) <- StateSpace$state_names[seq_len(n_current)]
  states
}

compute_complete_good_deal_diagnostics <- function(model_solved,
                                                   states,
                                                   freq = NULL) {
  por <- compute_complete_prices_of_risk(model_solved)
  Sigma <- model_solved$model$Sigma
  if (is.null(freq)) {
    freq <- model_solved$model$settings$freq
  }
  
  states <- as.matrix(states)
  eta_t <- states %*% t(por$eta1)
  eta_t <- sweep(eta_t, 2, as.numeric(por$eta0), "+")
  colnames(eta_t) <- rownames(Sigma)
  
  q_t <- rowSums((eta_t %*% Sigma) * eta_t)
  q_t <- pmax(q_t, 0)
  log_sdf_sd_quarterly <- sqrt(q_t)
  log_sdf_sd_annualized <- sqrt(freq) * log_sdf_sd_quarterly
  max_sharpe_quarterly <- ifelse(q_t < 700, sqrt(expm1(q_t)), Inf)
  max_sharpe_annualized_approx <- sqrt(freq) * max_sharpe_quarterly
  
  list(
    prices_of_risk = por,
    eta_t = eta_t,
    log_sdf_sd_quarterly = log_sdf_sd_quarterly,
    log_sdf_sd_annualized = log_sdf_sd_annualized,
    max_sharpe_quarterly = max_sharpe_quarterly,
    max_sharpe_annualized_approx = max_sharpe_annualized_approx,
    summary = list(
      log_sdf_sd_annualized = summary(log_sdf_sd_annualized),
      max_sharpe_quarterly = summary(max_sharpe_quarterly),
      max_sharpe_annualized_approx = summary(max_sharpe_annualized_approx)
    )
  )
}

compute_complete_good_deal_unconditional <- function(model_solved,
                                                     freq = NULL) {
  # Uses the stationary distribution of w_t. The penalized quantity is
  # freq * E[eta_t' Sigma eta_t], i.e. the unconditional mean of the
  # squared annualized conditional log-SDF standard deviation.
  por <- compute_complete_prices_of_risk(model_solved)
  Sigma <- model_solved$model$Sigma
  if (is.null(freq)) {
    freq <- model_solved$model$settings$freq
  }
  
  Ew <- as.matrix(model_solved$Ew)
  Vw <- model_solved$Vw
  eta_mean <- por$eta0 + por$eta1 %*% Ew
  eta_second_moment <- eta_mean %*% t(eta_mean) +
    por$eta1 %*% Vw %*% t(por$eta1)
  mean_q <- sum(Sigma * eta_second_moment)
  
  list(
    prices_of_risk = por,
    mean_q = as.numeric(mean_q),
    annualized_mean_q = as.numeric(freq * mean_q),
    annualized_root_mean_q = sqrt(as.numeric(freq * mean_q))
  )
}

compute_complete_good_deal_penalty <- function(model_solved,
                                               bound = Inf,
                                               penalty_weight = 0,
                                               freq = NULL) {
  if (!is.finite(bound) || penalty_weight <= 0) {
    return(list(
      penalty = 0,
      excess_sq = 0,
      unconditional = compute_complete_good_deal_unconditional(
        model_solved = model_solved,
        freq = freq
      )
    ))
  }
  
  unconditional <- compute_complete_good_deal_unconditional(
    model_solved = model_solved,
    freq = freq
  )
  excess_sq <- max(0, unconditional$annualized_mean_q - bound^2)
  
  list(
    penalty = penalty_weight * excess_sq^2,
    excess_sq = excess_sq,
    unconditional = unconditional
  )
}

plot_complete_good_deal_diagnostics <- function(good_deal,
                                                dates,
                                                output_file =
                                                  "Results/figures/model/complete_good_deal.pdf") {
  plot_diagnostic_series <- function(x, main, ylab = "") {
    finite <- is.finite(x)
    if (any(finite)) {
      yy <- range(x[finite])
      plot(dates, x, type = "n",
           xlab = "", ylab = ylab, main = main, ylim = yy)
      grid(col = "gray88", lty = 1)
      lines(dates, x, lwd = 2, col = "black")
    } else {
      plot(dates, rep(0, length(dates)), type = "n",
           xlab = "", ylab = ylab, main = main, ylim = c(0, 1))
      grid(col = "gray88", lty = 1)
      text(mean(range(dates)), 0.5, "No finite values")
    }
  }
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 11, height = 4.5)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mar = c(3, 5.2, 0.5, 1), mgp = c(3.2, 0.7, 0), las = 1)
  plot_diagnostic_series(
    good_deal$max_sharpe_annualized_approx,
    "",
    "Annualized maximum Sharpe ratio"
  )
  
  invisible(output_file)
}

compute_complete_term_premia <- function(spec,
                                         KF_out,
                                         StateSpace,
                                         Y,
                                         dates,
                                         maturities = c(`5y` = 20L, `10y` = 40L),
                                         type = c("updated", "predicted"),
                                         ph_tol = 1e-7,
                                         ph_max_iter = 4000,
                                         ph_damping = 1) {
  type <- match.arg(type)
  model <- make_complete_model_from_spec(spec)
  solved_ph <- solve_complete_model(
    model = model,
    use_eh_only = FALSE,
    tol = ph_tol,
    max_iter = ph_max_iter,
    damping = ph_damping,
    accelerate = TRUE
  )
  if (!isTRUE(solved_ph$converged)) {
    stop("The estimated baseline equilibrium failed to converge.", call. = FALSE)
  }
  solved_eh <- initialize_ph_bonds_eh(model)
  solved_eh$model <- model
  states <- extract_complete_current_states(
    KF_out = KF_out,
    StateSpace = StateSpace,
    type = type
  )
  
  state_names <- names(model$mu)
  if (!is.null(state_names)) {
    states <- states[, state_names, drop = FALSE]
  }
  freq <- model$settings$freq
  
  yield_from_solution <- function(solution, curve, h) {
    A <- if (curve == "dollar") solution$A_dollar else solution$A_pi
    B <- if (curve == "dollar") solution$B_dollar else solution$B_pi
    as.numeric(-B[h] / h - states %*% A[h, ] / h)
  }
  
  expected_inflation <- function(h_vec) {
    h_names <- names(h_vec)
    h_vec <- as.integer(h_vec)
    names(h_vec) <- h_names
    h_obj <- calc_mu_Phi_h_cpp(
      mu = matrix(model$mu, ncol = 1),
      Phi = model$Phi,
      Hvector = h_vec
    )
    c_pi <- matrix(model$mu_pi1, nrow = 1)
    out <- matrix(NA_real_, nrow = nrow(states), ncol = length(h_vec))
    colnames(out) <- names(h_vec)
    for (i in seq_along(h_vec)) {
      h <- h_vec[[i]]
      intercept <- model$mu_pi0 + as.numeric(c_pi %*% h_obj$mu_h[, i]) / h
      slope <- as.numeric(c_pi %*% h_obj$Phi_h[, , i]) / h
      out[, i] <- intercept + as.numeric(states %*% slope)
    }
    out
  }
  
  h_vec <- as.integer(maturities)
  names(h_vec) <- names(maturities)
  exp_pi <- expected_inflation(h_vec)
  out <- vector("list", length(h_vec))
  names(out) <- names(h_vec)
  
  for (j in seq_along(h_vec)) {
    h <- h_vec[[j]]
    label <- names(h_vec)[j]
    y_dollar_ph <- yield_from_solution(solved_ph, "dollar", h)
    y_dollar_eh <- yield_from_solution(solved_eh, "dollar", h)
    y_pi_ph <- yield_from_solution(solved_ph, "pi", h)
    ntp_model <- y_dollar_ph - y_dollar_eh
    irp_model <- (y_dollar_ph - y_pi_ph) - exp_pi[, label]
    rtp_model <- ntp_model - irp_model
    
    y_dollar_name <- paste0("y_dollar_h", h)
    y_pi_name <- paste0("y_pi_h", h)
    ntp_data <- irp_data <- rtp_data <- rep(NaN, nrow(Y))
    if (h == 40L &&
        all(c(y_dollar_name, y_pi_name,
              "BILL10_quarterly", "CPI10_quarterly") %in% colnames(Y))) {
      ntp_data <- Y[, y_dollar_name] - Y[, "BILL10_quarterly"]
      irp_data <- (Y[, y_dollar_name] - Y[, y_pi_name]) - Y[, "CPI10_quarterly"]
      rtp_data <- ntp_data - irp_data
    }
    
    out[[j]] <- data.frame(
      date = dates,
      maturity = label,
      h = h,
      ntp_model = freq * 100 * ntp_model,
      rtp_model = freq * 100 * rtp_model,
      irp_model = freq * 100 * irp_model,
      ntp_data = freq * 100 * ntp_data,
      rtp_data = freq * 100 * rtp_data,
      irp_data = freq * 100 * irp_data
    )
  }
  
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans
}

plot_complete_term_premia <- function(term_premia,
                                      output_file =
                                        "Results/figures/model/complete_model_term_premia.pdf") {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 7.2, height = 7.2)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  panel_info <- list(
    list(tag = "(a.1)", maturity = "5y", model = "ntp_model",
         data = "ntp_data", title = "Nominal term premium, 5-year"),
    list(tag = "(a.2)", maturity = "10y", model = "ntp_model",
         data = "ntp_data", title = "Nominal term premium, 10-year"),
    list(tag = "(b.1)", maturity = "5y", model = "rtp_model",
         data = "rtp_data", title = "Real term premium, 5-year"),
    list(tag = "(b.2)", maturity = "10y", model = "rtp_model",
         data = "rtp_data", title = "Real term premium, 10-year"),
    list(tag = "(c.1)", maturity = "5y", model = "irp_model",
         data = "irp_data", title = "Inflation risk premium, 5-year"),
    list(tag = "(c.2)", maturity = "10y", model = "irp_model",
         data = "irp_data", title = "Inflation risk premium, 10-year")
  )
  
  par(mfrow = c(3, 2), mar = c(2.9, 4.1, 2.7, 0.9),
      oma = c(0.4, 0.9, 0.2, 0.2), mgp = c(2.4, 0.75, 0),
      cex.main = 1.05, cex.lab = 1.0, cex.axis = 0.92, las = 1)
  
  for (info in panel_info) {
    z <- term_premia[term_premia$maturity == info$maturity, , drop = FALSE]
    y_model <- z[[info$model]]
    y_data <- z[[info$data]]
    finite <- is.finite(y_model) | is.finite(y_data)
    yy <- range(c(y_model, y_data), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(-1, 1)
    }
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    plot(z$date, y_model, type = "n",
         xlab = "", ylab = "Term premium (annualized pp)",
         main = paste(info$tag, info$title), ylim = yy)
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    lines(z$date[finite], y_model[finite], lwd = 2.5, col = "black")
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      data_dates <- z$date[ok_data]
      data_is_yearly <- length(data_dates) > 2 &&
        stats::median(diff(as.numeric(data_dates)), na.rm = TRUE) > 300
      if (isTRUE(data_is_yearly)) {
        lines(data_dates, y_data[ok_data], type = "b", lwd = 3, lty = 3,
              pch = 3, cex = 0.85, col = "darkgrey")
      } else {
        lines(data_dates, y_data[ok_data], lwd = 3, lty = 3,
              col = "darkgrey")
      }
    }
    if (info$maturity == "10y") {
      legend("bottomleft", legend = c("model", "data/surveys"),
             col = c("black", "darkgrey"), lty = c(1, 3),
             lwd = c(2.5, 3), pch = c(NA, 3), pt.cex = c(NA, 0.85),
             bty = "n", cex = 0.95, y.intersp = 0.9)
    } else {
      legend("topleft", legend = "model",
             col = "black", lty = 1, lwd = 2.5,
             bty = "n", cex = 0.95, y.intersp = 0.9)
    }
  }
  
  invisible(output_file)
}

plot_complete_debt_stock_fit <- function(Y,
                                         dates,
                                         KF_out,
                                         output_file =
                                           "Results/figures/model/complete_model_debt_stock_fit.pdf",
                                         type = c("updated", "predicted")) {
  type <- match.arg(type)
  series <- c(d_total_obs = "Total debt",
              d_tips_obs = "Inflation-indexed debt")
  missing <- setdiff(names(series), colnames(Y))
  if (length(missing) > 0) {
    stop("Missing debt-stock columns in Y: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 7.2, height = 3.8)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(1, 2), mar = c(3.0, 4.2, 2.4, 0.9),
      oma = c(0.4, 0.8, 0.2, 0.2), mgp = c(2.4, 0.75, 0),
      cex.main = 0.95, cex.lab = 0.95, cex.axis = 0.88, las = 1)
  
  for (j in seq_along(series)) {
    nm <- names(series)[j]
    y_data <- 100 * Y[, nm]
    y_fit <- 100 * fitted[, nm]
    ok <- is.finite(y_data) | is.finite(y_fit)
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(0, 1)
    }
    pad <- 0.06 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    plot(dates, y_fit, type = "n", ylim = yy,
         xlab = "", ylab = "Debt stock (percent of GDP)",
         main = paste0("(", letters[j], ") ", series[[j]]))
    grid(col = "gray88", lty = 1)
    lines(dates[ok], y_fit[ok], lwd = 2.5, col = "black")
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      lines(dates[ok_data], y_data[ok_data], lwd = 3, lty = 2,
            col = "darkgrey")
    }
    legend("topleft", legend = c("model", "data"),
           col = c("black", "darkgrey"), lty = c(1, 2),
           lwd = c(2.5, 3), bty = "n", cex = 0.86)
  }
  
  invisible(output_file)
}

plot_complete_nominal_issuance_fit_main <- function(Y,
                                                    dates,
                                                    KF_out,
                                                    output_file =
                                                      "Results/figures/model/complete_model_nominal_issuance_fit_main.pdf",
                                                    series = c(
                                                      iota_dollar_h1 = "1 quarter",
                                                      iota_dollar_h4 = "4 quarters",
                                                      iota_dollar_h8 = "8 quarters",
                                                      iota_dollar_h9_12 = "9-12 quarters",
                                                      iota_dollar_h17_20 = "17-20 quarters",
                                                      iota_dollar_h25_28 = "25-28 quarters",
                                                      iota_dollar_h37_40 = "37-40 quarters",
                                                      iota_dollar_h41_60 = "41-60 quarters"
                                                    ),
                                                    type = c("updated", "predicted")) {
  type <- match.arg(type)
  missing <- setdiff(names(series), colnames(Y))
  if (length(missing) > 0) {
    stop("Missing nominal issuance columns in Y: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 7.2, height = 9.4)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(4, 2), mar = c(3.0, 4.5, 2.6, 0.9),
      oma = c(0.4, 0.8, 0.2, 0.2), mgp = c(2.3, 0.72, 0),
      cex.main = 1.12, cex.lab = 1.12, cex.axis = 0.96, las = 1)
  
  for (j in seq_along(series)) {
    nm <- names(series)[j]
    y_data <- 100 * Y[, nm]
    y_fit <- 100 * fitted[, nm]
    ok <- is.finite(y_data) | is.finite(y_fit)
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(0, 1)
    }
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    plot(dates, y_fit, type = "n", ylim = yy,
         xlab = "", ylab = "Issuance (percent of GDP)",
         main = paste0("(", letters[j], ") Nominal issuance, ",
                       series[[j]]))
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    lines(dates[ok], y_fit[ok], lwd = 2.4, col = "black")
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      lines(dates[ok_data], y_data[ok_data], lwd = 3, lty = 2,
            col = "darkgrey")
    }
    legend("topleft", legend = c("model", "data"),
           col = c("black", "darkgrey"), lty = c(1, 2),
           lwd = c(2.4, 3), bty = "n", cex = 0.98)
  }
  
  plot.new()
  
  invisible(output_file)
}

plot_complete_tips_issuance_fit_main <- function(Y,
                                                 dates,
                                                 KF_out,
                                                 output_file =
                                                   "Results/figures/model/complete_model_tips_issuance_fit_main.pdf",
                                                 series = c(
                                                   iota_pi_h17_20 = "17-20 quarters",
                                                   iota_pi_h101_120 = "101-120 quarters"
                                                 ),
                                                 type = c("updated", "predicted")) {
  type <- match.arg(type)
  missing <- setdiff(names(series), colnames(Y))
  if (length(missing) > 0) {
    stop("Missing TIPS issuance columns in Y: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 7.2, height = 3.8)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(1, 2), mar = c(3.0, 4.5, 2.6, 0.9),
      oma = c(0.4, 0.8, 0.2, 0.2), mgp = c(2.3, 0.72, 0),
      cex.main = 1.12, cex.lab = 1.12, cex.axis = 0.96, las = 1)
  
  for (j in seq_along(series)) {
    nm <- names(series)[j]
    y_data <- 100 * Y[, nm]
    y_fit <- 100 * fitted[, nm]
    ok <- is.finite(y_data) | is.finite(y_fit)
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(0, 1)
    }
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    plot(dates, y_fit, type = "n", ylim = yy,
         xlab = "", ylab = "Issuance (percent of GDP)",
         main = paste0("(", letters[j], ") Inflation-indexed issuance, ",
                       series[[j]]))
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    lines(dates[ok], y_fit[ok], lwd = 2.4, col = "black")
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      lines(dates[ok_data], y_data[ok_data], lwd = 3, lty = 2,
            col = "darkgrey")
    }
    legend("topleft", legend = c("model", "data"),
           col = c("black", "darkgrey"), lty = c(1, 2),
           lwd = c(2.4, 3), bty = "n", cex = 0.98)
  }
  
  invisible(output_file)
}

plot_complete_gov_issuance_fit_main <- function(Y,
                                                dates,
                                                KF_out,
                                                output_file =
                                                  "Results/figures/model/complete_model_gov_issuance_fit_main.pdf",
                                                maturity_groups = list(
                                                  "Up to 2 years" = 1:8,
                                                  ">2 to 5 years" = 9:20,
                                                  ">5 to 10 years" = 21:40,
                                                  ">10 to 30 years" = 41:120
                                                ),
                                                type = c("updated", "predicted")) {
  type <- match.arg(type)
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)

  issuance_columns <- function(prefix, maturities) {
    candidates <- grep(paste0("^", prefix, "_h"), colnames(Y), value = TRUE)
    column_maturities <- lapply(candidates, function(column) {
      bounds <- as.integer(strsplit(sub(paste0("^", prefix, "_h"), "", column),
                                    "_", fixed = TRUE)[[1]])
      if (length(bounds) == 1L) bounds else seq.int(bounds[1], bounds[2])
    })
    keep <- vapply(column_maturities, function(h) all(h %in% maturities), logical(1))
    selected <- candidates[keep]
    covered <- sort(unique(unlist(column_maturities[keep], use.names = FALSE)))
    if (!identical(covered, as.integer(maturities))) {
      stop("Issuance measurement buckets do not exactly cover maturities ",
           min(maturities), "-", max(maturities), ".", call. = FALSE)
    }
    selected
  }

  aggregate_rows <- function(x, columns) {
    block <- x[, columns, drop = FALSE]
    out <- rowSums(block, na.rm = FALSE)
    out[rowSums(is.finite(block)) != ncol(block)] <- NA_real_
    out
  }

  panels <- do.call(rbind, lapply(seq_along(maturity_groups), function(i) {
    rbind(
      data.frame(group = names(maturity_groups)[i], prefix = "iota_dollar",
                 instrument = "Nominal", stringsAsFactors = FALSE),
      data.frame(group = names(maturity_groups)[i], prefix = "iota_pi",
                 instrument = "TIPS", stringsAsFactors = FALSE)
    )
  }))
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 8.4, height = 8.2)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(4, 2), mar = c(2.45, 3.55, 2.2, 0.75),
      oma = c(0.3, 0.6, 0.2, 0.2), mgp = c(1.95, 0.62, 0),
      cex.main = 1.00, cex.lab = 0.96, cex.axis = 0.84, las = 1)
  
  for (j in seq_len(nrow(panels))) {
    group_index <- (j + 1L) %/% 2L
    columns <- issuance_columns(
      panels$prefix[j], maturity_groups[[group_index]]
    )
    y_data <- 100 * aggregate_rows(Y, columns)
    y_fit <- 100 * aggregate_rows(fitted, columns)
    ok <- is.finite(y_data) | is.finite(y_fit)
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(0, 1)
    }
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    plot(dates, y_fit, type = "n", ylim = yy,
         xlab = "", ylab = "Issuance (% of GDP)",
         main = paste0("(", letters[j], ") ", panels$instrument[j],
                       ", ", panels$group[j]))
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    lines(dates[ok], y_fit[ok], lwd = 2.3, col = "black")
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      lines(dates[ok_data], y_data[ok_data], lwd = 3, lty = 2,
            col = "darkgrey")
    }
    if (j == 1L) {
      legend("topleft", legend = c("model", "data"),
             col = c("black", "darkgrey"), lty = c(1, 2),
             lwd = c(2.3, 3), bty = "n", cex = 0.86)
    }
  }
  
  invisible(output_file)
}

plot_complete_issuance_fit_supplement <- function(Y,
                                                  dates,
                                                  KF_out,
                                                  output_file,
                                                  prefix = c("iota_dollar", "iota_pi"),
                                                  exclude_series = character(0),
                                                  title_prefix = c("Nominal", "Inflation-indexed"),
                                                  panels_per_page = 15,
                                                  type = c("updated", "predicted")) {
  type <- match.arg(type)
  prefix <- match.arg(prefix)
  title_prefix <- match.arg(title_prefix)
  
  all_series <- grep(paste0("^", prefix, "_"), colnames(Y), value = TRUE)
  series_names <- setdiff(all_series, exclude_series)
  if (length(series_names) == 0) {
    stop("No remaining issuance series found for prefix ", prefix, ".",
         call. = FALSE)
  }
  
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  label_from_name <- function(nm) {
    h <- sub(paste0("^", prefix, "_h"), "", nm)
    paste0(gsub("_", "-", h, fixed = TRUE), " quarters")
  }
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 8.4, height = 11.0)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  pages <- split(series_names,
                 ceiling(seq_along(series_names) / panels_per_page))
  panel_counter <- 0L
  for (page in pages) {
    par(mfrow = c(5, 3), mar = c(2.5, 4.0, 2.3, 0.7),
        oma = c(0.4, 0.8, 0.2, 0.2), mgp = c(2.25, 0.7, 0),
        cex.main = 0.88, cex.lab = 0.9, cex.axis = 0.78, las = 1)
    
    for (nm in page) {
      panel_counter <- panel_counter + 1L
      y_data <- 100 * Y[, nm]
      y_fit <- 100 * fitted[, nm]
      ok <- is.finite(y_data) | is.finite(y_fit)
      yy <- range(c(y_data, y_fit), na.rm = TRUE)
      if (!all(is.finite(yy))) {
        yy <- c(0, 1)
      }
      pad <- 0.08 * diff(yy)
      if (!is.finite(pad) || pad == 0) {
        pad <- 0.01
      }
      yy <- yy + c(-pad, pad)
      
      plot(dates, y_fit, type = "n", ylim = yy,
           xlab = "", ylab = "Issuance (percent of GDP)",
           main = paste0("(", letters[(panel_counter - 1L) %% 26L + 1L],
                         ") ", title_prefix, ", ", label_from_name(nm)))
      grid(col = "gray88", lty = 1)
      abline(h = 0, col = "gray55", lty = 3)
      lines(dates[ok], y_fit[ok], lwd = 2.3, col = "black")
      ok_data <- is.finite(y_data)
      if (any(ok_data)) {
        lines(dates[ok_data], y_data[ok_data], lwd = 3, lty = 2,
              col = "darkgrey")
      }
      legend("topleft", legend = c("model", "data"),
             col = c("black", "darkgrey"), lty = c(1, 2),
             lwd = c(2.3, 3), bty = "n", cex = 0.82)
    }
    
    n_blank <- panels_per_page - length(page)
    if (n_blank > 0) {
      for (i in seq_len(n_blank)) {
        plot.new()
      }
    }
  }
  
  invisible(output_file)
}

plot_complete_selected_fit <- function(Y,
                                       dates,
                                       KF_out,
                                       output_file,
                                       series,
                                       layout,
                                       scale = 1,
                                       ylab = "",
                                       type = c("updated", "predicted"),
                                       data_style = c("line", "auto_points")) {
  type <- match.arg(type)
  data_style <- match.arg(data_style)
  missing <- setdiff(names(series), colnames(Y))
  if (length(missing) > 0) {
    stop("Missing columns in Y: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = layout$width, height = layout$height)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(layout$nrow, layout$ncol),
      mar = layout$mar, oma = layout$oma, mgp = layout$mgp,
      cex.main = layout$cex.main, cex.lab = layout$cex.lab,
      cex.axis = layout$cex.axis, las = 1)
  
  for (j in seq_along(series)) {
    nm <- names(series)[j]
    y_data <- scale * Y[, nm]
    y_fit <- scale * fitted[, nm]
    ok <- is.finite(y_data) | is.finite(y_fit)
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(0, 1)
    }
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    plot(dates, y_fit, type = "n", ylim = yy,
         xlab = "", ylab = ylab,
         main = paste0("(", letters[j], ") ", series[[j]]))
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    lines(dates[ok], y_fit[ok], lwd = 2.4, col = "black")
    
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      data_dates <- dates[ok_data]
      data_is_sparse <- length(data_dates) > 2 &&
        stats::median(diff(as.numeric(data_dates)), na.rm = TRUE) > 120
      if (data_style == "auto_points" && isTRUE(data_is_sparse)) {
        lines(data_dates, y_data[ok_data], type = "b", lwd = 3, lty = 2,
              pch = 3, cex = 0.85, col = "darkgrey")
      } else {
        lines(data_dates, y_data[ok_data], lwd = 3, lty = 2,
              col = "darkgrey")
      }
    }
    
    legend("topleft", legend = c("model", "data"),
           col = c("black", "darkgrey"), lty = c(1, 2),
           lwd = c(2.4, 3), bty = "n", cex = layout$cex.legend)
  }
  
  invisible(output_file)
}

plot_complete_nominal_yield_fit <- function(Y,
                                            dates,
                                            KF_out,
                                            output_file =
                                              "Results/figures/model/complete_model_nominal_yield_fit.pdf",
                                            type = c("updated", "predicted")) {
  plot_complete_selected_fit(
    Y = Y,
    dates = dates,
    KF_out = KF_out,
    output_file = output_file,
    series = c(
      y_dollar_h4 = "Nominal yield, 1-year",
      y_dollar_h8 = "Nominal yield, 2-year",
      y_dollar_h20 = "Nominal yield, 5-year",
      y_dollar_h40 = "Nominal yield, 10-year",
      y_dollar_h80 = "Nominal yield, 20-year",
      y_dollar_h120 = "Nominal yield, 30-year"
    ),
    layout = list(nrow = 3, ncol = 2, width = 7.4, height = 7.1,
                  mar = c(2.8, 4.2, 2.5, 0.8),
                  oma = c(0.4, 0.8, 0.2, 0.2),
                  mgp = c(2.25, 0.7, 0),
                  cex.main = 1.05, cex.lab = 1.02,
                  cex.axis = 0.9, cex.legend = 0.9),
    scale = 400,
    ylab = "Yield (annualized %)",
    type = match.arg(type)
  )
}

plot_complete_real_yield_fit <- function(Y,
                                         dates,
                                         KF_out,
                                         output_file =
                                           "Results/figures/model/complete_model_real_yield_fit.pdf",
                                         type = c("updated", "predicted")) {
  plot_complete_selected_fit(
    Y = Y,
    dates = dates,
    KF_out = KF_out,
    output_file = output_file,
    series = c(
      y_pi_h20 = "Real yield, 5-year",
      y_pi_h40 = "Real yield, 10-year",
      y_pi_h80 = "Real yield, 20-year"
    ),
    layout = list(nrow = 1, ncol = 3, width = 10.2, height = 3.8,
                  mar = c(3.0, 4.2, 2.6, 0.9),
                  oma = c(0.4, 0.8, 0.2, 0.2),
                  mgp = c(2.25, 0.7, 0),
                  cex.main = 1.05, cex.lab = 1.02,
                  cex.axis = 0.9, cex.legend = 0.9),
    scale = 400,
    ylab = "Yield (annualized %)",
    type = match.arg(type)
  )
}

plot_complete_yield_fit <- function(Y,
                                    dates,
                                    KF_out,
                                    output_file =
                                      "Results/figures/model/complete_model_yield_fit.pdf",
                                    type = c("updated", "predicted")) {
  plot_complete_selected_fit(
    Y = Y,
    dates = dates,
    KF_out = KF_out,
    output_file = output_file,
    series = c(
      y_dollar_h4 = "Nominal yield, 1-year",
      y_dollar_h8 = "Nominal yield, 2-year",
      y_dollar_h20 = "Nominal yield, 5-year",
      y_dollar_h40 = "Nominal yield, 10-year",
      y_dollar_h80 = "Nominal yield, 20-year",
      y_dollar_h120 = "Nominal yield, 30-year",
      y_pi_h20 = "Real yield, 5-year",
      y_pi_h40 = "Real yield, 10-year",
      y_pi_h80 = "Real yield, 20-year"
    ),
    layout = list(nrow = 3, ncol = 3, width = 10.5, height = 7.1,
                  mar = c(2.45, 4.15, 2.25, 0.8),
                  oma = c(0.4, 0.8, 0.2, 0.2),
                  mgp = c(2.2, 0.68, 0),
                  cex.main = 0.98, cex.lab = 0.98,
                  cex.axis = 0.84, cex.legend = 0.82),
    scale = 400,
    ylab = "Yield (annualized %)",
    type = match.arg(type)
  )
}

plot_complete_macro_survey_fit <- function(Y,
                                           dates,
                                           KF_out,
                                           output_file =
                                             "Results/figures/model/complete_model_macro_survey_fit.pdf",
                                           type = c("updated", "predicted")) {
  series <- c(
    dy = "GDP growth",
    inflation = "Inflation",
    RGDP1_quarterly = "GDP growth forecast, 1-year",
    CPI1_quarterly = "Inflation forecast, 1-year",
    RGDP10_quarterly = "GDP growth forecast, 10-year",
    CPI10_quarterly = "Inflation forecast, 10-year"
  )
  series <- series[names(series) %in% colnames(Y)]
  plot_complete_selected_fit(
    Y = Y,
    dates = dates,
    KF_out = KF_out,
    output_file = output_file,
    series = series,
    layout = list(nrow = 3, ncol = 2, width = 7.4, height = 7.1,
                  mar = c(2.45, 4.15, 2.25, 0.8),
                  oma = c(0.4, 0.8, 0.2, 0.2),
                  mgp = c(2.2, 0.68, 0),
                  cex.main = 0.98, cex.lab = 0.98,
                  cex.axis = 0.84, cex.legend = 0.82),
    scale = 400,
    ylab = "Rate (annualized %)",
    type = match.arg(type),
    data_style = "auto_points"
  )
}

plot_complete_short_rate_survey_fit <- function(Y,
                                                dates,
                                                KF_out,
                                                output_file =
                                                  "Results/figures/model/complete_model_short_rate_survey_fit.pdf",
                                                type = c("updated", "predicted")) {
  plot_complete_selected_fit(
    Y = Y,
    dates = dates,
    KF_out = KF_out,
    output_file = output_file,
    series = c(
      r_short = "Short nominal rate",
      BILL1_quarterly = "Nominal-rate survey, 1-year",
      BILL10_quarterly = "Nominal-rate survey, 10-year"
    ),
    layout = list(nrow = 1, ncol = 3, width = 9.2, height = 3.8,
                  mar = c(3.1, 4.45, 2.75, 0.9),
                  oma = c(0.4, 0.8, 0.2, 0.2),
                  mgp = c(2.35, 0.75, 0),
                  cex.main = 1.16, cex.lab = 1.13,
                  cex.axis = 1.0, cex.legend = 1.0),
    scale = 400,
    ylab = "Rate (annualized %)",
    type = match.arg(type),
    data_style = "auto_points"
  )
}

plot_complete_private_PH_fit <- function(Y,
                                         dates,
                                         KF_out,
                                         output_file =
                                           "Results/figures/model/complete_model_private_PH_fit.pdf",
                                         type = c("updated", "predicted")) {
  type <- match.arg(type)
  series <- c(
    Y_PH_S = "Short maturity",
    Y_PH_L = "Long maturity",
    Y_PH_dollar = "Nominal",
    Y_PH_pi = "TIPS"
  )
  missing <- setdiff(names(series), colnames(Y))
  if (length(missing) > 0) {
    stop("Missing private PH holding-proxy columns in Y: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 8.4, height = 6.0)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(2, 2), mar = c(3.1, 4.2, 3.0, 0.9),
      oma = c(0.4, 0.8, 0.2, 0.2), mgp = c(2.05, 0.62, 0),
      cex.main = 1.08, cex.lab = 1.0, cex.axis = 0.92, las = 1)
  
  for (j in seq_along(series)) {
    nm <- names(series)[j]
    y_data <- 100 * Y[, nm]
    y_fit <- 100 * fitted[, nm]
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(0, 1)
    }
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    ok <- is.finite(y_data) | is.finite(y_fit)
    plot(dates, y_fit, type = "n", ylim = yy,
         xlab = "", ylab = "Holdings (% of GDP)",
         main = paste0("(", letters[j], ") ", series[[j]]))
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    lines(dates[ok], y_fit[ok], lwd = 2.3, col = "black")
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      lines(dates[ok_data], y_data[ok_data], lwd = 3, lty = 2,
            col = "darkgrey")
    }
    legend("topleft", legend = c("model", "proxy"),
           col = c("black", "darkgrey"), lty = c(1, 2),
           lwd = c(2.3, 3), bty = "n", cex = 0.82)
  }
  
  invisible(output_file)
}

plot_complete_debt_and_private_PH_fit <- function(Y,
                                                  dates,
                                                  KF_out,
                                                  output_file =
                                                    "Results/figures/model/complete_model_debt_and_private_PH_fit.pdf",
                                                  type = c("updated", "predicted")) {
  type <- match.arg(type)
  series <- c(
    d_total_obs = "Total Treasury debt",
    d_tips_obs = "Inflation-indexed debt",
    Y_PH_S = "Private PH, short maturity",
    Y_PH_L = "Private PH, long maturity",
    Y_PH_dollar = "Private PH, nominal",
    Y_PH_pi = "Private PH, TIPS"
  )
  data_labels <- c(
    d_total_obs = "data",
    d_tips_obs = "data",
    Y_PH_S = "proxy",
    Y_PH_L = "proxy",
    Y_PH_dollar = "proxy",
    Y_PH_pi = "proxy"
  )
  missing <- setdiff(names(series), colnames(Y))
  if (length(missing) > 0) {
    stop("Missing debt/private-PH columns in Y: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  
  fitted <- if (type == "predicted") {
    t(KF_out$Obs.predicted)
  } else {
    t(KF_out$Y.fitted)
  }
  colnames(fitted) <- colnames(Y)
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 8.4, height = 8.6)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(3, 2), mar = c(3.0, 4.15, 2.85, 0.9),
      oma = c(0.4, 0.8, 0.2, 0.2), mgp = c(2.05, 0.62, 0),
      cex.main = 1.02, cex.lab = 0.98, cex.axis = 0.90, las = 1)
  
  for (j in seq_along(series)) {
    nm <- names(series)[j]
    y_data <- 100 * Y[, nm]
    y_fit <- 100 * fitted[, nm]
    yy <- range(c(y_data, y_fit), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(0, 1)
    }
    pad <- 0.07 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    ok <- is.finite(y_data) | is.finite(y_fit)
    plot(dates, y_fit, type = "n", ylim = yy,
         xlab = "", ylab = "% of GDP",
         main = paste0("(", letters[j], ") ", series[[j]]))
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    lines(dates[ok], y_fit[ok], lwd = 2.3, col = "black")
    ok_data <- is.finite(y_data)
    if (any(ok_data)) {
      lines(dates[ok_data], y_data[ok_data], lwd = 3, lty = 2,
            col = "darkgrey")
    }
    legend("topleft", legend = c("model", data_labels[[nm]]),
           col = c("black", "darkgrey"), lty = c(1, 2),
           lwd = c(2.3, 3), bty = "n", cex = 0.80)
  }
  
  invisible(output_file)
}

plot_complete_filtered_states <- function(spec,
                                          dates,
                                          KF_out,
                                          output_file =
                                            "Results/figures/model/complete_model_filtered_states.pdf",
                                          state_names = NULL,
                                          type = c("updated", "predicted")) {
  type <- match.arg(type)
  W <- if (type == "updated") KF_out$W.updated else KF_out$W.predicted
  P_list <- if (type == "updated") KF_out$P.updated else KF_out$P.predicted
  n_current <- length(spec$state_names)
  if (is.null(state_names)) {
    state_names <- spec$state_names
  }
  if (length(state_names) != n_current) {
    stop("state_names must have length ", n_current, ".", call. = FALSE)
  }
  
  W_current <- t(W[seq_len(n_current), , drop = FALSE])
  colnames(W_current) <- state_names
  sd_current <- matrix(NA_real_, nrow = nrow(W_current), ncol = n_current)
  for (t in seq_len(nrow(W_current))) {
    sd_current[t, ] <- sqrt(pmax(diag(P_list[[t]])[seq_len(n_current)], 0))
  }
  colnames(sd_current) <- state_names
  
  scale_for_state <- function(nm) {
    if (nm %in% c("L", "S", "C", "pi", "g")) {
      return(400)
    }
    if (grepl("^(d_|ell_|d_P)", nm)) {
      return(100)
    }
    1
  }
  ylab_for_state <- function(nm) {
    if (nm %in% c("L", "S", "C", "pi", "g")) {
      return("Annualized %")
    }
    if (grepl("^(d_|ell_|d_P)", nm)) {
      return("% of GDP")
    }
    "State value"
  }
  title_for_state <- function(nm) {
    switch(nm,
           L = "Level factor",
           S = "Slope factor",
           C = "Curvature factor",
           pi = "Inflation",
           g = "Real GDP growth",
           d_G = "Government debt level",
           ell_G_M = "Government maturity tilt",
           ell_G_pi = "Government indexation tilt",
           d_P_dollar = "Private PH nominal demand",
           d_P_pi = "Private PH ILB demand",
           nm)
  }
  math_for_state <- function(nm) {
    switch(nm,
           L = bquote(L[t]),
           S = bquote(S[t]),
           C = bquote(C[t]),
           pi = bquote(pi[t]),
           g = bquote(g[t]),
           d_G = bquote(d[G,t]),
           ell_G_M = bquote(italic(l)[G,t]^M),
           ell_G_pi = bquote(italic(l)[G,t]^pi),
           d_P_dollar = bquote(d[P,t]^"$"),
           d_P_pi = bquote(d[P,t]^pi),
           as.name(nm))
  }
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  n_rows <- ceiling(n_current / 3)
  pdf(output_file, width = 8.4, height = 6.4 * n_rows / 3)
  on.exit(dev.off(), add = TRUE)
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(n_rows, 3), mar = c(2.8, 4.2, 2.6, 0.8),
      oma = c(0.4, 0.8, 0.2, 0.2), mgp = c(2.25, 0.7, 0),
      cex.main = 0.98, cex.lab = 0.98, cex.axis = 0.86, las = 1)
  
  for (j in seq_len(n_current)) {
    nm <- state_names[j]
    sc <- scale_for_state(nm)
    x <- sc * W_current[, j]
    s <- sc * sd_current[, j]
    lo <- x - 2 * s
    hi <- x + 2 * s
    yy <- range(c(lo, hi, x), na.rm = TRUE)
    if (!all(is.finite(yy))) {
      yy <- c(-1, 1)
    }
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) {
      pad <- 0.1
    }
    yy <- yy + c(-pad, pad)
    
    main_title <- bquote("(" * .(letters[j]) * ") " *
                           .(title_for_state(nm)) * " (" *
                           .(math_for_state(nm)) * ")")
    
    plot(dates, x, type = "n", ylim = yy, xlab = "",
         ylab = ylab_for_state(nm),
         main = main_title)
    grid(col = "gray88", lty = 1)
    polygon(c(dates, rev(dates)), c(lo, rev(hi)),
            col = "gray85", border = NA)
    abline(h = 0, col = "gray55", lty = 3)
    lines(dates, x, lwd = 2.4, col = "black")
    legend("topleft", legend = c("filtered state", "+/- 2 s.d."),
           col = c("black", "gray85"), lty = c(1, NA),
           lwd = c(2.4, NA), pch = c(NA, 15),
           pt.cex = c(NA, 1.1), bty = "n", cex = 0.8)
  }
  
  invisible(output_file)
}

make_complete_solved_model_for_plots <- function(spec,
                                                 ph_tol = 1e-7,
                                                 ph_max_iter = 500,
                                                 ph_damping = 1) {
  model <- make_complete_model_from_spec(spec)
  solve_complete_model(
    model = model,
    use_eh_only = FALSE,
    tol = ph_tol,
    max_iter = ph_max_iter,
    damping = ph_damping,
    accelerate = TRUE
  )
}

plot_complete_yield_factor_loadings <- function(model_solved,
                                                output_file =
                                                  "Results/figures/model/complete_model_yield_factor_loadings.pdf") {
  H <- model_solved$model$H
  h <- seq_len(H)
  state_names <- colnames(model_solved$A_dollar)
  if (is.null(state_names)) {
    state_names <- model_solved$model$state_names
    if (is.null(state_names)) {
      state_names <- names(model_solved$model$mu)
    }
    if (is.null(state_names)) {
      state_names <- rownames(model_solved$model$Phi)
    }
    if (!is.null(state_names) &&
        length(state_names) == ncol(model_solved$A_dollar)) {
      colnames(model_solved$A_dollar) <- state_names
      colnames(model_solved$A_pi) <- state_names
    }
  }
  if (is.null(state_names)) {
    stop("Yield-loading matrices must have named state columns.", call. = FALSE)
  }
  macro_states <- intersect(c("L", "S", "C", "pi", "g"), state_names)
  supply_states <- intersect(c("d_G", "ell_G_M", "ell_G_pi",
                               "d_P_dollar", "d_P_pi"), state_names)
  
  loading_for_plot <- function(A, states) {
    out <- sweep(A[, states, drop = FALSE], 1, h, "/")
    out <- -400 * out
    for (nm in colnames(out)) {
      if (nm %in% macro_states) {
        out[, nm] <- out[, nm] / 400       # +1 annualized percentage point
      } else {
        out[, nm] <- out[, nm] * 0.01      # +1 percentage point of GDP
      }
    }
    out
  }
  
  dollar_macro <- loading_for_plot(model_solved$A_dollar, macro_states)
  dollar_supply <- loading_for_plot(model_solved$A_dollar, supply_states)
  pi_macro <- loading_for_plot(model_solved$A_pi, macro_states)
  pi_supply <- loading_for_plot(model_solved$A_pi, supply_states)
  
  label <- function(nm) {
    switch(nm,
           L = "L",
           S = "S",
           C = "C",
           pi = "inflation",
           g = "real GDP growth",
           d_G = "gov. debt",
           ell_G_M = "gov. maturity",
           ell_G_pi = "gov. ILB",
           d_P_dollar = "private nominal",
           d_P_pi = "private ILB",
           nm)
  }

  state_symbol <- function(nm) {
    switch(nm,
           L = quote(L),
           S = quote(S),
           C = quote(C),
           pi = quote(pi),
           d_G = quote(d[G]),
           ell_G_M = quote(ell[G]^M),
           ell_G_pi = quote(ell[G]^pi),
           d_P_dollar = quote(d[P]^"$"),
           d_P_pi = quote(d[P]^pi),
           as.name(nm))
  }

  legend_labels <- function(states, security) {
    security_symbol <- if (identical(security, "dollar")) quote("$") else quote(pi)
    as.expression(lapply(states, function(nm) {
      state <- state_symbol(nm)
      scale_factor <- if (nm %in% macro_states) 1 else 4
      notation <- if (scale_factor == 1) {
        bquote(-a[h, .(state)]^.(security_symbol) / h)
      } else {
        bquote(-4 * a[h, .(state)]^.(security_symbol) / h)
      }
      bquote(.(label(nm)) ~ "(" * .(notation) * ")")
    }))
  }
  
  draw_panel <- function(mat, main, ylab, security,
                         legend_side = "topright") {
    if (ncol(mat) == 0L) {
      plot.new()
      title(main = main)
      text(0.5, 0.5, "No matching state loadings")
      return(invisible(NULL))
    }
    yy <- range(mat, na.rm = TRUE)
    if (!all(is.finite(yy))) yy <- c(-1, 1)
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) pad <- 0.1
    yy <- yy + c(-pad, pad)
    yy[2] <- yy[2] + 0.08 * ncol(mat) * diff(yy)
    plot(h, mat[, 1], type = "n", ylim = yy, xlab = "Maturity (quarters)",
         ylab = ylab, main = main)
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    ltys <- seq_len(ncol(mat))
    lwds <- rep(2.3, ncol(mat))
    grays <- gray(seq(0, 0.65, length.out = ncol(mat)))
    for (j in seq_len(ncol(mat))) {
      lines(h, mat[, j], col = grays[j], lty = ltys[j], lwd = lwds[j])
    }
    legend(legend_side,
           legend = legend_labels(colnames(mat), security),
           col = grays, lty = ltys, lwd = lwds, bty = "n", cex = 0.84)
  }
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 8.4, height = 7.0)
  on.exit(dev.off(), add = TRUE)
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  par(mfrow = c(2, 2), mar = c(3.3, 4.3, 2.7, 0.9),
      oma = c(0.3, 0.8, 0.2, 0.2), mgp = c(2.3, 0.7, 0),
      cex.main = 1.05, cex.lab = 1.02, cex.axis = 0.9, las = 1)
  
  draw_panel(dollar_macro, "(a) Nominal yields, macro factors",
             "Yield response (pp)", "dollar", "topright")
  draw_panel(dollar_supply, "(b) Nominal yields, debt/PH factors",
             "Yield response (pp)", "dollar", "topright")
  draw_panel(pi_macro, "(c) Real yields, macro factors",
             "Yield response (pp)", "pi", "topright")
  draw_panel(pi_supply, "(d) Real yields, debt/PH factors",
             "Yield response (pp)", "pi", "topright")
  
  invisible(output_file)
}

compute_complete_yield_irfs <- function(model_solved,
                                        maturities = c(`5y` = 20L, `10y` = 40L),
                                        horizon = 40L,
                                        shocks = NULL,
                                        shock_size = c("sd", "unit"),
                                        curves = c("dollar", "pi")) {
  shock_size <- match.arg(shock_size)
  horizon <- as.integer(horizon)
  if (!is.finite(horizon) || horizon < 0) {
    stop("horizon must be a non-negative integer.", call. = FALSE)
  }
  
  model <- model_solved$model
  state_names <- names(model$mu)
  if (is.null(state_names)) {
    state_names <- rownames(model$Phi)
  }
  if (is.null(state_names)) {
    state_names <- paste0("w", seq_along(model$mu))
  }
  
  if (is.null(shocks)) {
    shocks <- state_names
  }
  unknown_shocks <- setdiff(shocks, state_names)
  if (length(unknown_shocks) > 0) {
    stop("Unknown shock(s): ", paste(unknown_shocks, collapse = ", "),
         call. = FALSE)
  }
  
  maturity_names <- names(maturities)
  h_vec <- as.integer(maturities)
  if (any(!is.finite(h_vec)) || any(h_vec < 1L) || any(h_vec > model$H)) {
    stop("maturities must be between 1 and model$H.", call. = FALSE)
  }
  if (is.null(maturity_names)) {
    maturity_names <- paste0(h_vec, "q")
  }
  names(h_vec) <- maturity_names
  
  freq <- model$settings$freq
  shock_impact <- complete_shock_impact(model)
  rownames(shock_impact) <- colnames(shock_impact) <- state_names
  
  model_eh <- initialize_ph_bonds_eh(model)
  model_eh$model <- model
  
  yield_loading <- function(solution, curve, maturity) {
    A <- switch(curve,
                dollar = solution$A_dollar,
                pi = solution$A_pi,
                stop("Unknown curve: ", curve, call. = FALSE))
    A_h <- if (!is.null(colnames(A))) {
      as.numeric(A[maturity, state_names])
    } else {
      as.numeric(A[maturity, seq_along(state_names)])
    }
    -freq * 100 * A_h / maturity
  }
  
  expected_inflation_loading <- function(maturity) {
    c_pi <- if (!is.null(rownames(model$mu_pi1))) {
      as.numeric(model$mu_pi1[state_names, , drop = TRUE])
    } else {
      as.numeric(model$mu_pi1[seq_along(state_names), , drop = TRUE])
    }
    Phi_sum <- matrix(0, length(state_names), length(state_names),
                      dimnames = list(state_names, state_names))
    Phi_power <- diag(length(state_names))
    dimnames(Phi_power) <- list(state_names, state_names)
    for (hh in seq_len(maturity)) {
      Phi_power <- model$Phi %*% Phi_power
      Phi_sum <- Phi_sum + Phi_power
    }
    freq * 100 * as.numeric(c_pi %*% Phi_sum) / maturity
  }
  
  out <- vector("list", length(shocks) * length(h_vec) * 6L)
  k <- 0L
  add_series <- function(state_response, shock, maturity_name, maturity,
                         panel, component, line_type, response) {
    k <<- k + 1L
    out[[k]] <<- data.frame(
      horizon = 0:horizon,
      shock = shock,
      shock_scale = shock_size,
      panel = panel,
      component = component,
      line_type = line_type,
      maturity = maturity_name,
      h = maturity,
      response_pp = response,
      response_bp = 100 * response
    )
  }
  
  for (shock in shocks) {
    impact <- shock_impact[, shock]
    if (shock_size == "unit") {
      own_impact <- impact[[shock]]
      if (!is.finite(own_impact) || abs(own_impact) < .Machine$double.eps) {
        stop("Cannot normalize structural shock ", shock,
             " to a unit own-state impact.", call. = FALSE)
      }
      impact <- impact / own_impact
    }
    
    state_response <- matrix(NA_real_, nrow = horizon + 1L,
                             ncol = length(state_names),
                             dimnames = list(NULL, state_names))
    state_response[1L, ] <- impact
    if (horizon > 0L) {
      for (hh in seq_len(horizon)) {
        state_response[hh + 1L, ] <- model$Phi %*% state_response[hh, ]
      }
    }
    
    for (maturity_name in names(h_vec)) {
      maturity <- h_vec[[maturity_name]]
      y_nominal <- as.numeric(
        state_response %*% yield_loading(model_solved, "dollar", maturity)
      )
      y_nominal_eh <- as.numeric(
        state_response %*% yield_loading(model_eh, "dollar", maturity)
      )
      y_real <- as.numeric(
        state_response %*% yield_loading(model_solved, "pi", maturity)
      )
      y_real_eh <- as.numeric(
        state_response %*% yield_loading(model_eh, "pi", maturity)
      )
      exp_inflation <- as.numeric(
        state_response %*% expected_inflation_loading(maturity)
      )
      ntp <- y_nominal - y_nominal_eh
      beir <- y_nominal - y_real
      irp <- beir - exp_inflation
      rtp <- ntp - irp
      
      add_series(state_response, shock, maturity_name, maturity,
                 "nominal", "yield", "level", y_nominal)
      add_series(state_response, shock, maturity_name, maturity,
                 "nominal", "term_premium", "premium", ntp)
      add_series(state_response, shock, maturity_name, maturity,
                 "real", "yield", "level", y_real)
      add_series(state_response, shock, maturity_name, maturity,
                 "real", "term_premium", "premium", rtp)
      add_series(state_response, shock, maturity_name, maturity,
                 "beir", "beir", "level", beir)
      add_series(state_response, shock, maturity_name, maturity,
                 "beir", "inflation_risk_premium", "premium", irp)
    }
  }
  
  do.call(rbind, out)
}

plot_complete_yield_irfs <- function(irfs,
                                     output_file =
                                       "Results/figures/model/complete_model_yield_irfs.pdf") {
  label_shock <- function(nm) {
    switch(nm,
           L = "L shock",
           S = "S shock",
           C = "C shock",
           pi = "Inflation shock",
           g = "Real GDP growth shock",
           d_G = "Government debt shock",
           ell_G_M = "Government maturity shock",
           ell_G_pi = "Government indexation shock",
           d_P_dollar = "Private nominal PH shock",
           d_P_pi = "Private ILB PH shock",
           nm)
  }
  panel_titles <- c(
    nominal = "Nominal yield",
    real = "Real yield",
    beir = "BEIR"
  )
  component_labels <- c(
    nominal = "yield / term premium",
    real = "yield / term premium",
    beir = "BEIR / inflation risk premium"
  )
  label_panel <- function(panel) {
    panel_titles[[panel]]
  }
  
  shocks <- unique(irfs$shock)
  panels <- intersect(c("nominal", "real", "beir"), unique(irfs$panel))
  maturities <- unique(irfs$maturity)
  maturities <- maturities[order(unique(irfs$h))]
  maturity_cols <- stats::setNames(c("gray55", "black")[seq_along(maturities)],
                                   maturities)
  line_ltys <- c(level = 1)
  premium_pch <- 4
  
  shock_pages <- list(
    macro = intersect(c("L", "S", "C", "pi"), shocks),
    government = intersect(c("d_G", "ell_G_M", "ell_G_pi"), shocks),
    private_PH = intersect(c("d_P_dollar", "d_P_pi"), shocks)
  )
  grouped_shocks <- unique(unlist(shock_pages, use.names = FALSE))
  remaining_shocks <- setdiff(shocks, grouped_shocks)
  if (length(remaining_shocks) > 0) {
    shock_pages$other <- remaining_shocks
  }
  shock_pages <- shock_pages[lengths(shock_pages) > 0]
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  output_stem <- sub("\\.pdf$", "", output_file)
  output_files <- stats::setNames(
    paste0(output_stem, "_", names(shock_pages), ".pdf"),
    names(shock_pages)
  )
  
  for (page_name in names(shock_pages)) {
    page <- shock_pages[[page_name]]
    transpose_layout <- identical(page_name, "macro")
    plot_pairs <- if (transpose_layout) {
      do.call(rbind, lapply(panels, function(panel) {
        data.frame(shock = page, panel = panel, stringsAsFactors = FALSE)
      }))
    } else {
      do.call(rbind, lapply(page, function(shock) {
        data.frame(shock = shock, panel = panels, stringsAsFactors = FALSE)
      }))
    }
    pdf(output_files[[page_name]],
        width = 16,
        height = if (transpose_layout) 10.5 else 2.95 * length(page) + 2.2)
    op <- par(no.readonly = TRUE)
    on.exit({
      par(op)
      dev.off()
    }, add = TRUE)
    par(mfrow = if (transpose_layout) {
          c(length(panels), length(page))
        } else {
          c(length(page), length(panels))
        },
        mar = c(5.1, 6.2, 4.7, 1.3),
        oma = c(if (transpose_layout) 4.0 else 0.6, 0.8, 0.4, 0.2),
        mgp = c(3.8, 1.15, 0),
        cex.main = 1.9, cex.lab = 1.65, cex.axis = 1.35, las = 1)
    for (plot_idx in seq_len(nrow(plot_pairs))) {
        shock <- plot_pairs$shock[[plot_idx]]
        panel <- plot_pairs$panel[[plot_idx]]
        z <- irfs[irfs$shock == shock & irfs$panel == panel, , drop = FALSE]
        yy <- range(z$response_bp, na.rm = TRUE)
        if (!all(is.finite(yy))) yy <- c(-1, 1)
        pad <- 0.08 * diff(yy)
        if (!is.finite(pad) || pad == 0) pad <- 0.1
        yy <- yy + c(-pad, pad)
        main <- paste(label_shock(shock), "-", label_panel(panel))
        plot(range(z$horizon), yy, type = "n", xlab = "Quarters",
             ylab = "Response (basis points)", main = main)
        grid(col = "gray88", lty = 1)
        abline(h = 0, col = "gray55", lty = 3)
        for (maturity in maturities) {
          for (line_type in c("level", "premium")) {
            zz <- z[z$maturity == maturity & z$line_type == line_type,
                    , drop = FALSE]
            if (line_type == "level") {
              lines(zz$horizon, zz$response_bp,
                    col = maturity_cols[[maturity]],
                    lty = line_ltys[[line_type]], lwd = 3)
            } else {
              points(zz$horizon, zz$response_bp,
                     col = maturity_cols[[maturity]],
                     pch = premium_pch, lwd = 2.2, cex = 1.05)
            }
          }
        }
        if (!transpose_layout && identical(shock, page[[1L]])) {
          legend_labels <- c(
            paste(maturities[1L], "level"),
            paste(maturities[1L], "premium"),
            paste(maturities[length(maturities)], "level"),
            paste(maturities[length(maturities)], "premium")
          )
          legend_cols <- c(maturity_cols[[maturities[1L]]],
                           maturity_cols[[maturities[1L]]],
                           maturity_cols[[maturities[length(maturities)]]],
                           maturity_cols[[maturities[length(maturities)]]])
          legend_ltys <- c(1, 2, 1, 2)
          legend_pch <- c(NA, premium_pch, NA, premium_pch)
          legend_ltys <- c(1, NA, 1, NA)
          legend("topright", legend = legend_labels, col = legend_cols,
                 lty = legend_ltys, pch = legend_pch, lwd = 3,
                 pt.lwd = 2.2, pt.cex = 1.05, bty = "o", bg = "white",
                 box.col = "white", cex = 1.25,
                 title = component_labels[[panel]])
        }
    }
    if (transpose_layout) {
      legend_labels <- c(
        paste(maturities[1L], "level"),
        paste(maturities[1L], "premium"),
        paste(maturities[length(maturities)], "level"),
        paste(maturities[length(maturities)], "premium")
      )
      legend_cols <- c(maturity_cols[[maturities[1L]]],
                       maturity_cols[[maturities[1L]]],
                       maturity_cols[[maturities[length(maturities)]]],
                       maturity_cols[[maturities[length(maturities)]]])
      par(fig = c(0, 1, 0, 1), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
      plot.new()
      legend("bottom", inset = c(0, 0.005),
             legend = legend_labels, col = legend_cols,
             lty = c(1, NA, 1, NA),
             pch = c(NA, premium_pch, NA, premium_pch),
             lwd = 3, pt.lwd = 2.2, pt.cex = 1.05,
             horiz = TRUE, bty = "n", cex = 1.15, xpd = NA)
    }
    par(op)
    dev.off()
    on.exit(NULL, add = FALSE)
  }
  
  invisible(output_files)
}

make_complete_average_schedule <- function(spec, enforce_nonnegative = TRUE,
                                           nonnegative_tol = 1e-12) {
  lambda_nom <- as.matrix(spec$gov$lambda_nom)
  lambda_tips <- as.matrix(spec$gov$lambda_tips)
  gov_bar <- spec$gov$bar[colnames(lambda_nom)]
  if (anyNA(gov_bar)) {
    stop("Government supply means and loadings have inconsistent names.",
         call. = FALSE)
  }
  intercepts <- complete_government_supply_intercepts(spec)
  nominal <- as.numeric(lambda_nom %*% gov_bar) + intercepts$nominal
  ilb <- as.numeric(lambda_tips %*% gov_bar) + intercepts$ilb
  if (!enforce_nonnegative) return(list(nominal = nominal, ilb = ilb))
  if (any(!is.finite(c(nominal, ilb))) ||
      any(nominal < -nonnegative_tol) || any(ilb < -nonnegative_tol)) {
    stop(
      "The average government debt schedule must be finite and nonnegative; ",
      "inspect the estimated loading profiles instead of clipping them.",
      call. = FALSE
    )
  }
  list(
    nominal = pmax(nominal, 0),
    ilb = pmax(ilb, 0)
  )
}

tilt_complete_average_schedule <- function(nominal,
                                           ilb,
                                           freq,
                                           target_mean_years) {
  h <- seq_along(nominal)
  maturity_years <- h / freq
  total_nom <- sum(nominal)
  total_ilb <- sum(ilb)
  tilt_one <- function(x, total, beta) {
    if (total == 0) return(x)
    w <- exp(beta * maturity_years)
    out <- x * w
    out / sum(out) * total
  }
  schedules_for_beta <- function(beta) {
    list(
      nominal = tilt_one(nominal, total_nom, beta),
      ilb = tilt_one(ilb, total_ilb, beta)
    )
  }
  mean_for_beta <- function(beta) {
    schedules <- schedules_for_beta(beta)
    total <- schedules$nominal + schedules$ilb
    sum(maturity_years * total) / sum(total)
  }
  target_mean_years <- min(max(target_mean_years,
                               mean_for_beta(-20)), mean_for_beta(20))
  beta <- stats::uniroot(
    function(b) mean_for_beta(b) - target_mean_years,
    interval = c(-20, 20),
    tol = 1e-12
  )$root
  schedules <- schedules_for_beta(beta)
  list(
    nominal = schedules$nominal,
    ilb = schedules$ilb,
    beta = beta
  )
}

apply_complete_average_schedule_to_intercepts <- function(spec, nominal, ilb) {
  current <- make_complete_average_schedule(spec)
  offset <- complete_government_supply_intercepts(spec)
  indexation <- complete_government_indexation_offset(spec)
  spec$gov$maturity_offset <- list(
    nominal = offset$nominal + indexation + (nominal - current$nominal),
    ilb = offset$ilb - indexation + (ilb - current$ilb)
  )
  spec
}

make_complete_long_maturity_schedule <- function(nominal, ilb, freq, offset_years) {
  years <- seq_along(nominal) / freq
  short <- which(years <= 2)
  intermediate <- which(years >= 5 & years <= 20)
  long <- which(years >= 25 & years <= 30)
  # Scale the six-month transfer linearly for other target changes.
  donor_fraction <- 0.40 * offset_years / 0.5
  pools <- c(sum(nominal[short]), sum(nominal[intermediate]), sum(nominal[long]))
  if (!is.finite(donor_fraction) || donor_fraction <= 0 || donor_fraction > 1 ||
      any(!is.finite(pools) | pools <= 0) || max(years) < 30) {
    stop("The maturity extension requires nominal balances in all three maturity ",
         "ranges and sufficient 5-20-year debt.",
         call. = FALSE)
  }
  mean_short <- weighted.mean(years[short], nominal[short])
  mean_intermediate <- weighted.mean(years[intermediate], nominal[intermediate])
  mean_long <- weighted.mean(years[long], nominal[long])
  transfer <- donor_fraction * pools[2]
  to_long <- (offset_years * sum(nominal + ilb) +
                transfer * (mean_intermediate - mean_short)) /
    (mean_long - mean_short)
  to_short <- transfer - to_long
  if (to_short < 0 || to_long < 0) {
    stop("The target maturity requires a negative allocation to one end of the maturity distribution.",
         call. = FALSE)
  }
  nominal[intermediate] <- nominal[intermediate] * (1 - donor_fraction)
  nominal[short] <- nominal[short] * (1 + to_short / pools[1])
  nominal[long] <- nominal[long] * (1 + to_long / pools[3])
  list(nominal = nominal, ilb = ilb,
       transfer = c(short = to_short, intermediate = -transfer, long = to_long))
}

make_complete_indexation_counterfactual <- function(spec, schedule, ilb_share,
                                                    nonnegative_tol = 1e-12) {
  if (length(ilb_share) != 1L || !is.finite(ilb_share) ||
      ilb_share < 0 || ilb_share > 1) {
    stop("ilb_share must be a finite scalar in [0, 1].", call. = FALSE)
  }
  loading <- spec$gov$lambda_tips[, "pi"]
  mass <- sum(loading)
  if (max(abs(spec$gov$lambda_nom[, "pi"] + loading)) > nonnegative_tol ||
      !is.finite(mass) || abs(mass) <= nonnegative_tol) {
    stop("The indexation factor must swap nominal debt for TIPS at each maturity.",
         call. = FALSE)
  }
  total_debt <- sum(schedule$nominal + schedule$ilb)
  if (!is.finite(total_debt) || total_debt <= 0) {
    stop("The average government debt schedule must have positive total debt.",
         call. = FALSE)
  }
  change <- ilb_share * total_debt - sum(schedule$ilb)
  delta <- change / mass
  swap <- delta * loading
  if (all(schedule$nominal - swap >= -nonnegative_tol) &&
      all(schedule$ilb + swap >= -nonnegative_tol)) {
    spec$gov$bar[["pi"]] <- spec$gov$bar[["pi"]] + delta
    method <- "indexation_factor_mean"
  } else {
    # Respect the available debt at each maturity and distribute any shortfall
    # over the remaining donor balances. This changes only average supply.
    donor <- if (change > 0) schedule$nominal else schedule$ilb
    weights <- pmax(loading / mass, 0)
    transfer <- pmin(donor, abs(change) * weights / sum(weights))
    remaining <- donor - transfer
    shortfall <- abs(change) - sum(transfer)
    if (shortfall > nonnegative_tol) {
      transfer <- transfer + shortfall * remaining / sum(remaining)
    }
    swap <- sign(change) * transfer
    spec$gov$indexation_offset <- complete_government_indexation_offset(spec) + swap
    delta <- 0
    method <- "capacity_constrained_swap"
  }
  list(spec = spec, nominal = pmax(schedule$nominal - swap, 0),
       ilb = pmax(schedule$ilb + swap, 0), delta = delta, method = method)
}

make_complete_debt_management_grid <- function(spec) {
  baseline_schedule <- make_complete_average_schedule(spec)
  baseline_total <- baseline_schedule$nominal + baseline_schedule$ilb
  baseline_maturity <- weighted.mean(seq_along(baseline_total) / spec$freq, baseline_total)
  baseline_ilb_share <- sum(baseline_schedule$ilb) / sum(baseline_total)

  maturity_grid <- sort(unique(c(
    baseline_maturity,
    baseline_maturity + seq(-1.50, 0.75, by = 0.25)
  )))
  ilb_share_grid <- sort(unique(c(baseline_ilb_share, 0.10, 0.15, 0.20)))
  strategy_grid <- expand.grid(
    mean_maturity_years = maturity_grid,
    ilb_share = ilb_share_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  list(strategies = strategy_grid, baseline_maturity = baseline_maturity,
       baseline_ilb_share = baseline_ilb_share,
       maturity_grid = maturity_grid, ilb_share_grid = ilb_share_grid)
}

complete_nondominated <- function(cost, risk, tolerance = 1e-12) {
  vapply(seq_along(cost), function(i) {
    is.finite(cost[i]) && is.finite(risk[i]) && !any(
      cost <= cost[i] + tolerance & risk <= risk[i] + tolerance &
        (cost < cost[i] - tolerance | risk < risk[i] - tolerance),
      na.rm = TRUE
    )
  }, logical(1))
}
make_complete_debt_management_strategy_spec <- function(spec,
                                                         mean_maturity_years,
                                                         ilb_share,
                                                         nonnegative_tol =
                                                           1e-12) {
  # Construct a two-dimensional debt-management strategy while keeping total
  # debt fixed. Indexation is changed first through a maturity-matched
  # nominal-for-ILB swap; the resulting nominal and ILB
  # schedules are then tilted by the same exponential maturity tilt through
  # the supply intercepts. The loading profiles and bar_ell_G_M remain fixed.
  spec <- complete_spec_add_missing_fields(spec)
  if (length(mean_maturity_years) != 1L ||
      !is.finite(mean_maturity_years) || mean_maturity_years <= 0) {
    stop("mean_maturity_years must be a finite positive scalar.",
         call. = FALSE)
  }
  schedule <- make_complete_average_schedule(spec, nonnegative_tol = nonnegative_tol)
  indexed <- make_complete_indexation_counterfactual(
    spec, schedule, ilb_share, nonnegative_tol
  )

  tilted <- tilt_complete_average_schedule(
    nominal = indexed$nominal,
    ilb = indexed$ilb,
    freq = spec$freq,
    target_mean_years = mean_maturity_years
  )
  spec_strategy <- apply_complete_average_schedule_to_intercepts(
    indexed$spec,
    nominal = tilted$nominal,
    ilb = tilted$ilb
  )

  achieved_total <- tilted$nominal + tilted$ilb
  achieved_maturity <- sum(
    seq_along(achieved_total) / spec$freq * achieved_total
  ) / sum(achieved_total)
  attr(spec_strategy, "debt_management_strategy") <- list(
    requested_mean_maturity_years = mean_maturity_years,
    achieved_mean_maturity_years = achieved_maturity,
    requested_ilb_share = ilb_share,
    achieved_ilb_share = sum(tilted$ilb) / sum(achieved_total),
    total_debt_gdp = sum(achieved_total),
    delta_bar_ell_G_pi = indexed$delta,
    indexation_method = indexed$method,
    maturity_tilt = tilted$beta
  )
  spec_strategy
}

make_complete_supply_mean_counterfactuals <- function(spec,
                                                      maturity_offset_years =
                                                        1.0,
                                                      ilb_share = 0.25,
                                                      nonnegative_tol = 1e-12,
                                                      long_maturity_method = c(
                                                        "exponential_tilt",
                                                        "short_and_long"
                                                      )) {
  # Canonicalize legacy saved specifications once. The marker installed by
  # complete_spec_add_missing_fields() prevents model construction below from
  # undoing the counterfactual shifts in the unconditional factor means.
  spec <- complete_spec_add_missing_fields(spec)
  long_maturity_method <- match.arg(long_maturity_method)
  h <- seq_len(spec$H)
  schedule <- make_complete_average_schedule(spec, nonnegative_tol = nonnegative_tol)
  baseline_nominal <- schedule$nominal
  baseline_ilb <- schedule$ilb
  baseline_total <- baseline_nominal + baseline_ilb
  total_debt <- sum(baseline_total)
  
  mean_maturity_years <- function(nominal, ilb) {
    supply <- nominal + ilb
    sum(h * supply) / sum(supply) / spec$freq
  }
  baseline_mean_years <- mean_maturity_years(baseline_nominal, baseline_ilb)
  if (length(maturity_offset_years) != 1L ||
      !is.finite(maturity_offset_years) || maturity_offset_years <= 0) {
    stop("maturity_offset_years must be a finite positive scalar.",
         call. = FALSE)
  }

  # Shift the average schedules via intercepts and preserve all loadings.
  short_requested_mean_years <- baseline_mean_years - maturity_offset_years
  long_requested_mean_years <- baseline_mean_years + maturity_offset_years
  short_schedule <- tilt_complete_average_schedule(
    baseline_nominal, baseline_ilb, spec$freq,
    short_requested_mean_years
  )
  long_schedule <- switch(long_maturity_method,
    exponential_tilt = tilt_complete_average_schedule(
      baseline_nominal, baseline_ilb, spec$freq, long_requested_mean_years
    ),
    short_and_long = make_complete_long_maturity_schedule(
      baseline_nominal, baseline_ilb, spec$freq, maturity_offset_years
    )
  )
  short_spec <- apply_complete_average_schedule_to_intercepts(
    spec, short_schedule$nominal, short_schedule$ilb
  )
  long_spec <- apply_complete_average_schedule_to_intercepts(
    spec, long_schedule$nominal, long_schedule$ilb
  )
  short_achieved_mean_years <- mean_maturity_years(
    short_schedule$nominal, short_schedule$ilb
  )
  long_achieved_mean_years <- mean_maturity_years(
    long_schedule$nominal, long_schedule$ilb
  )

  indexed <- make_complete_indexation_counterfactual(
    spec, schedule, ilb_share, nonnegative_tol
  )

  out <- list(
    short_term = short_spec,
    long_term = long_spec,
    ilb_heavy = indexed$spec
  )
  attr(out, "counterfactual_settings") <- list(
    counterfactual_definition = "maturity_intercepts_and_matched_indexation_swap",
    baseline_ilb_share = sum(baseline_ilb) / total_debt,
    baseline_mean_maturity_years = baseline_mean_years,
    requested_maturity_offset_years = maturity_offset_years,
    short_requested_mean_maturity_years = short_requested_mean_years,
    short_mean_maturity_years = short_achieved_mean_years,
    long_requested_mean_maturity_years = long_requested_mean_years,
    long_mean_maturity_years = long_achieved_mean_years,
    long_maturity_method = long_maturity_method,
    long_nominal_transfer_gdp = long_schedule$transfer,
    maturity_control = "supply_intercepts_with_all_loadings_fixed",
    bar_ell_G_M_control = "fixed_at_baseline",
    ilb_share = ilb_share,
    counterfactual_ilb_share = sum(indexed$ilb) / total_debt,
    ilb_delta_bar_ell_G_pi = indexed$delta,
    ilb_method = indexed$method,
    ilb_mean_maturity_years = mean_maturity_years(indexed$nominal, indexed$ilb),
    ilb_maturity_control = "aggregate_schedule_fixed_at_each_maturity",
    ilb_loading_control = "all_government_loading_profiles_fixed"
  )
  out
}

compute_complete_average_government_debt_schedule <- function(spec,
                                                              scenario =
                                                                "baseline",
                                                              enforce_nonnegative =
                                                                TRUE) {
  H <- spec$H
  h <- seq_len(H)
  schedule <- make_complete_average_schedule(spec, enforce_nonnegative)
  rbind(
    data.frame(
      scenario = scenario,
      instrument = "nominal",
      h = h,
      maturity_years = h / spec$freq,
      value_gdp = schedule$nominal,
      value_gdp_pct = 100 * schedule$nominal
    ),
    data.frame(
      scenario = scenario,
      instrument = "ilb",
      h = h,
      maturity_years = h / spec$freq,
      value_gdp = schedule$ilb,
      value_gdp_pct = 100 * schedule$ilb
    )
  )
}

compute_complete_yield_curve_distribution <- function(model_solved,
                                                      scenario = "baseline",
                                                      maturities = NULL,
                                                      interval_level = 0.95) {
  model <- model_solved$model
  H <- model$H
  if (is.null(maturities)) {
    maturities <- seq_len(H)
  }
  maturities <- as.integer(maturities)
  state_names <- names(model$mu)
  if (is.null(state_names)) {
    state_names <- rownames(model$Phi)
  }
  if (is.null(state_names)) {
    state_names <- paste0("w", seq_along(model$mu))
  }
  Ew <- as.numeric(model_solved$Ew)
  Vw <- as.matrix(model_solved$Vw)
  names(Ew) <- state_names
  dimnames(Vw) <- list(state_names, state_names)
  freq <- model$settings$freq
  zcrit <- stats::qnorm((1 + interval_level) / 2)
  
  curve_stats <- function(A, B, curve_name) {
    out <- vector("list", length(maturities))
    for (i in seq_along(maturities)) {
      h <- maturities[[i]]
      A_h <- if (!is.null(colnames(A))) {
        as.numeric(A[h, state_names])
      } else {
        as.numeric(A[h, seq_along(state_names)])
      }
      loading <- -freq * 100 * A_h / h
      intercept <- -freq * 100 * as.numeric(B[h]) / h
      mean <- intercept + sum(loading * Ew)
      sd <- sqrt(as.numeric(t(loading) %*% Vw %*% loading))
      out[[i]] <- data.frame(
        scenario = scenario,
        curve = curve_name,
        h = h,
        maturity_years = h / freq,
        mean = mean,
        lower = mean - zcrit * sd,
        upper = mean + zcrit * sd
      )
    }
    do.call(rbind, out)
  }
  
  nominal <- curve_stats(model_solved$A_dollar, model_solved$B_dollar,
                         "nominal")
  real <- curve_stats(model_solved$A_pi, model_solved$B_pi, "real")
  beir <- nominal
  beir$curve <- "beir"
  beir$mean <- nominal$mean - real$mean
  beir$lower <- NA_real_
  beir$upper <- NA_real_
  for (i in seq_along(maturities)) {
    h <- maturities[[i]]
    A_nom <- if (!is.null(colnames(model_solved$A_dollar))) {
      as.numeric(model_solved$A_dollar[h, state_names])
    } else {
      as.numeric(model_solved$A_dollar[h, seq_along(state_names)])
    }
    A_real <- if (!is.null(colnames(model_solved$A_pi))) {
      as.numeric(model_solved$A_pi[h, state_names])
    } else {
      as.numeric(model_solved$A_pi[h, seq_along(state_names)])
    }
    loading <- -freq * 100 * (A_nom - A_real) / h
    intercept <- -freq * 100 *
      (as.numeric(model_solved$B_dollar[h]) -
         as.numeric(model_solved$B_pi[h])) / h
    mean <- intercept + sum(loading * Ew)
    sd <- sqrt(as.numeric(t(loading) %*% Vw %*% loading))
    beir$mean[i] <- mean
    beir$lower[i] <- mean - zcrit * sd
    beir$upper[i] <- mean + zcrit * sd
  }
  
  rbind(nominal, real, beir)
}

compute_complete_issuance_counterfactual_yield_curves <- function(spec,
                                                                  maturities = NULL,
                                                                  interval_level = 0.95,
                                                                  ph_tol = 1e-7,
                                                                  ph_max_iter = 4000,
                                                                  ph_damping = 1,
                                                                  maturity_offset_years = 1.0,
                                                                  ilb_share = 0.25,
                                                                  allow_unresolved = FALSE,
                                                                  long_maturity_method = c(
                                                                    "exponential_tilt",
                                                                    "short_and_long"
                                                                  )) {
  spec <- complete_spec_add_missing_fields(spec)
  loading_fields <- c("Phi", "Sigma", "mathcalA_dollar_G", "mathcalA_pi_G",
                      "mathcalA_dollar_P", "mathcalA_pi_P")
  solve_spec <- function(spec_i, scenario, baseline = NULL) {
    model <- make_complete_model_from_spec(spec_i)
    # Log-return covariances and price-inelastic holdings let these scenarios
    # reuse the reference price loadings when the loading equations coincide.
    use_baseline <- !is.null(baseline) && model$log_return_covariance &&
      all(model$private_price_slopes == 0) && all(baseline$model$private_price_slopes == 0) &&
      identical(model[loading_fields], baseline$model[loading_fields])
    solve_prices <- function(accelerate, init = NULL) {
      solve_complete_model(model, use_eh_only = FALSE, tol = ph_tol,
                           max_iter = ph_max_iter, damping = ph_damping,
                           accelerate = accelerate, init = init)
    }
    solved <- if (use_baseline) solve_prices(FALSE, baseline) else solve_prices(TRUE)
    if (!isTRUE(solved$converged) && ph_damping == 1 &&
        isTRUE(spec_i$private$price_sensitivity == 0)) {
      solved <- solve_prices(FALSE)
    }
    if (!isTRUE(solved$converged) &&
        (!isTRUE(allow_unresolved) || scenario == "baseline")) {
      stop("Bond prices failed to converge for the ", scenario,
           " issuance scenario (residual ", signif(solved$error, 5), ").",
           call. = FALSE)
    }
    solved
  }
  baseline_solved <- solve_spec(spec, "baseline")
  specs_cf <- make_complete_supply_mean_counterfactuals(
    spec = spec,
    maturity_offset_years = maturity_offset_years,
    ilb_share = ilb_share,
    long_maturity_method = match.arg(long_maturity_method)
  )
  for (scenario in names(specs_cf)) {
    government <- specs_cf[[scenario]]$gov
    if (max(abs(government$lambda_nom - spec$gov$lambda_nom),
            abs(government$lambda_tips - spec$gov$lambda_tips)) > 1e-12) {
      stop("The ", scenario, " counterfactual changed government loadings.", call. = FALSE)
    }
    if (scenario != "ilb_heavy" && !identical(government$bar, spec$gov$bar)) {
      stop("The ", scenario, " counterfactual changed a factor mean.", call. = FALSE)
    }
  }
  solved_cf <- Map(function(spec_i, scenario) solve_spec(spec_i, scenario, baseline_solved),
                   specs_cf, names(specs_cf))
  
  baseline <- compute_complete_yield_curve_distribution(
    model_solved = baseline_solved,
    scenario = "baseline",
    maturities = maturities,
    interval_level = interval_level
  )
  counterfactual <- do.call(rbind, Map(
    function(solved_i, name_i) {
      if (!isTRUE(solved_i$converged)) {
        out <- baseline
        out$scenario <- name_i
        out[c("mean", "lower", "upper")] <- NA_real_
        return(out)
      }
      compute_complete_yield_curve_distribution(
        model_solved = solved_i,
        scenario = name_i,
        maturities = maturities,
        interval_level = interval_level
      )
    },
    solved_cf,
    names(solved_cf)
  ))
  debt_schedules <- rbind(
    compute_complete_average_government_debt_schedule(spec,
                                                      scenario = "baseline"),
    do.call(rbind, Map(
      function(spec_i, name_i) {
        compute_complete_average_government_debt_schedule(spec_i,
                                                          scenario = name_i)
      },
      specs_cf,
      names(specs_cf)
    ))
  )
  
  list(
    yield_curves = rbind(baseline, counterfactual),
    debt_schedules = debt_schedules,
    baseline_solved = baseline_solved,
    counterfactual_solved = solved_cf,
    counterfactual_specs = specs_cf,
    counterfactual_settings = attr(specs_cf, "counterfactual_settings")
  )
}

aggregate_complete_debt_schedule_tranches <- function(debt_schedules) {
  required_names <- c("scenario", "instrument", "maturity_years",
                      "value_gdp_pct")
  missing_names <- setdiff(required_names, names(debt_schedules))
  if (length(missing_names)) {
    stop("Debt schedule is missing: ", paste(missing_names, collapse = ", "),
         call. = FALSE)
  }

  tranche_upper_years <- c(1, 2, 3, 4, 5, 7, 10, 15, 20, 25, 30)
  tranche_labels <- c("1", "2", "3", "4", "5", "6-7", "8-10",
                      "11-15", "16-20", "21-25", "26-30")
  year_bucket <- ceiling(debt_schedules$maturity_years)
  tranche_index <- as.integer(cut(
    year_bucket,
    breaks = c(0, tranche_upper_years),
    labels = FALSE,
    right = TRUE,
    include.lowest = TRUE
  ))
  if (any(tranche_index < 1L | tranche_index > length(tranche_labels))) {
    stop("Debt schedule contains a maturity outside the 1-30 year tranches.",
         call. = FALSE)
  }

  x <- transform(
    debt_schedules,
    tranche_index = tranche_index,
    tranche_label = factor(
      tranche_labels[tranche_index],
      levels = tranche_labels,
      ordered = TRUE
    )
  )
  out <- stats::aggregate(
    value_gdp_pct ~ scenario + instrument + tranche_index + tranche_label,
    data = x,
    FUN = sum
  )
  out$tranche_label <- as.character(out$tranche_label)
  out[order(out$scenario, out$instrument, out$tranche_index), ]
}

check_complete_candidate_ranges <- function(values, value_names, bounds) {
  checks <- lapply(names(bounds), function(series_name) {
    series_index <- match(series_name, value_names)
    observed_range <- if (is.na(series_index)) {
      c(NA_real_, NA_real_)
    } else {
      range(as.numeric(values[series_index, ]), finite = TRUE)
    }
    limits <- bounds[[series_name]]
    data.frame(
      series = series_name,
      minimum = observed_range[1],
      maximum = observed_range[2],
      lower_bound = limits[1],
      upper_bound = limits[2],
      passed = all(is.finite(observed_range)) &&
        observed_range[1] >= limits[1] && observed_range[2] <= limits[2]
    )
  })
  do.call(rbind, checks)
}

assess_complete_candidate_sanity <- function(KF_out, StateSpace, state_names,
                                              state_bounds, fitted_bounds) {
  state_ranges <- check_complete_candidate_ranges(
    values = KF_out$W.updated[seq_along(state_names), , drop = FALSE],
    value_names = state_names,
    bounds = state_bounds
  )
  fitted_ranges <- check_complete_candidate_ranges(
    values = KF_out$Y.fitted,
    value_names = StateSpace$measurement_names,
    bounds = fitted_bounds
  )
  list(
    passed = all(state_ranges$passed) && all(fitted_ranges$passed),
    state_ranges = state_ranges,
    fitted_ranges = fitted_ranges
  )
}

plot_complete_issuance_counterfactual_yield_curves <- function(yield_curves,
                                                               debt_schedules =
                                                                 NULL,
                                                               interval_level =
                                                                 0.95,
                                                               output_file =
                                                                 "Results/figures/model/complete_model_issuance_counterfactual_yield_curves.pdf",
                                                               scenarios = c("short_term", "long_term", "ilb_heavy")) {
  scenario_titles <- c(
    short_term = "More short-term debt",
    long_term = "Longer average maturity",
    ilb_heavy = "More ILBs (fixed maturity)"
  )
  curve_titles <- c(
    nominal = "Nominal yield",
    real = "Real yield",
    beir = "BEIR"
  )
  curves <- c("nominal", "real", "beir")
  interval_label <- paste0(formatC(100 * interval_level, format = "fg"),
                           "% interval")
  has_schedules <- !is.null(debt_schedules)
  if (has_schedules) {
    debt_schedules <- aggregate_complete_debt_schedule_tranches(debt_schedules)
  }
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  height <- (if (has_schedules) 10 else 12) * length(scenarios) / 3
  pdf(output_file, width = if (has_schedules) 18 else 15, height = height)
  on.exit(dev.off(), add = TRUE)
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  par(mfrow = c(length(scenarios), length(curves) + as.integer(has_schedules)),
      mar = c(4.8, 5.7, 4.2, 1.0),
      oma = c(0.6, 0.7, 0.4, 0.2), mgp = c(3.4, 1.05, 0),
      cex.main = 1.75, cex.lab = 1.50, cex.axis = 1.20, las = 1)
  
  for (scenario in scenarios) {
    if (has_schedules) {
      base_sched <- debt_schedules[debt_schedules$scenario == "baseline", ,
                                   drop = FALSE]
      cf_sched <- debt_schedules[debt_schedules$scenario == scenario, ,
                                 drop = FALSE]
      base_nom <- base_sched[base_sched$instrument == "nominal", ,
                             drop = FALSE]
      base_ilb <- base_sched[base_sched$instrument == "ilb", , drop = FALSE]
      cf_nom <- cf_sched[cf_sched$instrument == "nominal", , drop = FALSE]
      cf_ilb <- cf_sched[cf_sched$instrument == "ilb", , drop = FALSE]
      yy <- range(c(base_nom$value_gdp_pct, base_ilb$value_gdp_pct,
                    cf_nom$value_gdp_pct, cf_ilb$value_gdp_pct), na.rm = TRUE)
      pad <- 0.08 * diff(yy)
      if (!is.finite(pad) || pad == 0) pad <- 0.25
      yy <- yy + c(-pad, pad)
      xx <- range(base_nom$tranche_index) + c(-0.6, 0.6)
      main <- paste(scenario_titles[[scenario]], "- debt schedule")
      plot(xx, yy, type = "n", xlab = "Maturity (years)",
           ylab = "Debt (% of GDP)", main = main, xaxt = "n")
      axis(1, at = base_nom$tranche_index, labels = base_nom$tranche_label,
           las = 2, cex.axis = 0.92)
      grid(col = "gray88", lty = 1)
      abline(h = 0, col = "gray45", lwd = 1)
      bar_width <- 0.72
      rect(base_nom$tranche_index - bar_width / 2, 0,
           base_nom$tranche_index, base_nom$value_gdp_pct,
           col = "black", border = NA)
      rect(base_ilb$tranche_index, 0,
           base_ilb$tranche_index + bar_width / 2, base_ilb$value_gdp_pct,
           col = "gray65", border = NA)
      points(cf_nom$tranche_index - bar_width / 4, cf_nom$value_gdp_pct,
             pch = 21, col = "black", bg = "white", lwd = 2, cex = 1.8)
      points(cf_ilb$tranche_index + bar_width / 4, cf_ilb$value_gdp_pct,
             pch = 24, col = "gray35", bg = "white", lwd = 2, cex = 1.8)
      if (scenario == scenarios[[1L]]) {
        legend("topright",
               legend = c("Baseline nominal", "Baseline ILBs",
                          "Counterfactual nominal", "Counterfactual ILBs"),
               col = c("black", "gray65", "black", "gray35"),
               pt.bg = c("black", "gray65", "white", "white"),
               pch = c(15, 15, 21, 24), pt.lwd = c(1, 1, 2, 2),
               pt.cex = c(1.4, 1.4, 1.35, 1.35),
               bty = "o", bg = "white", box.col = "white", cex = 1.22)
      }
    }
    for (curve in curves) {
      base <- yield_curves[yield_curves$scenario == "baseline" &
                             yield_curves$curve == curve, , drop = FALSE]
      cf <- yield_curves[yield_curves$scenario == scenario &
                           yield_curves$curve == curve, , drop = FALSE]
      yy <- range(c(base$lower, base$upper, cf$lower, cf$upper),
                  na.rm = TRUE)
      pad <- 0.08 * diff(yy)
      if (!is.finite(pad) || pad == 0) pad <- 0.25
      yy <- yy + c(-pad, pad)
      main <- paste(scenario_titles[[scenario]], "-", curve_titles[[curve]])
      plot(range(base$maturity_years), yy, type = "n",
           xlab = "Maturity (years)", ylab = "Annualized yield (%)",
           main = main)
      grid(col = "gray88", lty = 1)
      polygon(c(base$maturity_years, rev(base$maturity_years)),
              c(base$lower, rev(base$upper)),
              col = grDevices::adjustcolor("gray70", alpha.f = 0.45),
              border = NA)
      polygon(c(cf$maturity_years, rev(cf$maturity_years)),
              c(cf$lower, rev(cf$upper)),
              col = grDevices::adjustcolor("#D55E00", alpha.f = 0.22),
              border = NA)
      lines(base$maturity_years, base$mean, col = "black", lwd = 3)
      lines(cf$maturity_years, cf$mean, col = "#D55E00", lwd = 3)
      if (!any(is.finite(cf$mean))) {
        mtext("Equilibrium unresolved", side = 3, line = 0.15,
              cex = 0.95, col = "#D55E00")
      }
      if (scenario == scenarios[[1L]] && curve == curves[[length(curves)]]) {
        legend("topright",
               legend = c("Baseline mean", "Counterfactual mean",
                          paste("Baseline", interval_label),
                          paste("Counterfactual", interval_label)),
               col = c("black", "#D55E00",
                       grDevices::adjustcolor("gray70", alpha.f = 0.45),
                       grDevices::adjustcolor("#D55E00", alpha.f = 0.22)),
               lwd = c(3, 3, 8, 8), bty = "o", bg = "white",
               box.col = "white", cex = 1.22)
      }
    }
  }
  
  invisible(output_file)
}

plot_complete_PH_loading_curves <- function(model_solved,
                                            output_file =
                                              "Results/figures/model/complete_model_PH_loading_curves.pdf") {
  H <- model_solved$model$H
  h <- seq_len(H)
  model <- model_solved$model
  
  panels <- list(
    list(mat = model$mathcalA_dollar_G[, c("d_G", "ell_G_M", "ell_G_pi"), drop = FALSE],
         main = "(a) Government, nominal debt",
         legend = expression(
           "debt level" ~ "(" * lambda[G,h]^{paste("$", ",", d)} * ")",
           "maturity tilt" ~ "(" * lambda[G,h]^{paste("$", ",", M)} * ")",
           "indexation tilt" ~ "(" * lambda[G,h]^{paste("$", ",", pi)} * ")"
         )),
    list(mat = model$mathcalA_pi_G[, c("d_G", "ell_G_M", "ell_G_pi"), drop = FALSE],
         main = "(b) Government, ILBs",
         legend = expression(
           "debt level" ~ "(" * lambda[G,h]^{paste(pi, ",", d)} * ")",
           "maturity tilt" ~ "(" * lambda[G,h]^{paste(pi, ",", M)} * ")",
           "indexation tilt" ~ "(" * lambda[G,h]^{paste(pi, ",", pi)} * ")"
         )),
    list(mat = model$mathcalA_dollar_P[, "d_P_dollar", drop = FALSE],
         main = "(c) Private PH, nominal bonds",
         legend = expression(
           "nominal demand" ~ "(" * lambda[P,h]^"$" * ")"
         )),
    list(mat = model$mathcalA_pi_P[, "d_P_pi", drop = FALSE],
         main = "(d) Private PH, ILBs",
         legend = expression(
           "ILB demand" ~ "(" * lambda[P,h]^pi * ")"
         ))
  )
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(output_file, width = 8.4, height = 7.0)
  on.exit(dev.off(), add = TRUE)
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  par(mfrow = c(2, 2), mar = c(3.3, 4.3, 2.7, 0.9),
      oma = c(0.3, 0.8, 0.2, 0.2), mgp = c(2.3, 0.7, 0),
      cex.main = 1.05, cex.lab = 1.02, cex.axis = 0.9, las = 1)
  
  for (p in panels) {
    mat <- as.matrix(p$mat)
    yy <- range(mat, na.rm = TRUE)
    if (!all(is.finite(yy))) yy <- c(-1, 1)
    pad <- 0.08 * diff(yy)
    if (!is.finite(pad) || pad == 0) pad <- 0.1
    yy <- yy + c(-pad, pad)
    yy[2] <- yy[2] + 0.08 * ncol(mat) * diff(yy)
    plot(h, mat[, 1], type = "n", ylim = yy, xlab = "Maturity (quarters)",
         ylab = "Loading", main = p$main)
    grid(col = "gray88", lty = 1)
    abline(h = 0, col = "gray55", lty = 3)
    ltys <- seq_len(ncol(mat))
    grays <- gray(seq(0, 0.65, length.out = ncol(mat)))
    for (j in seq_len(ncol(mat))) {
      lines(h, mat[, j], col = grays[j], lty = ltys[j], lwd = 2.3)
    }
    legend("topright", legend = p$legend, col = grays, lty = ltys,
           lwd = 2.3, bty = "n", cex = 0.95)
  }
  
  invisible(output_file)
}
