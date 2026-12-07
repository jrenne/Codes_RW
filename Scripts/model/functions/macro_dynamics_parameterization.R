# Shared parameterization of the macro block.
#
# Each persistence coefficient is estimated independently inside phi_bounds.
# Optional upper caps can be used for sensitivity checks, but the baseline
# imposes no ordering between phi_L, phi_S, phi_C, and phi_pi.

macro_param_logit <- function(p) log(p / (1 - p))
macro_param_inv_logit <- function(x) 1 / (1 + exp(-x))

macro_param_pack_bounded <- function(x, bounds) {
  z <- (x - bounds[1]) / diff(bounds)
  z <- pmin(pmax(z, 1e-8), 1 - 1e-8)
  macro_param_logit(z)
}

macro_param_unpack_bounded <- function(x, bounds) {
  bounds[1] + diff(bounds) * macro_param_inv_logit(x)
}

macro_param_pack_relative_below <- function(x, upper, lower) {
  z <- (x - lower) / max(upper - lower, 1e-8)
  z <- pmin(pmax(z, 1e-8), 1 - 1e-8)
  macro_param_logit(z)
}

macro_param_unpack_relative_below <- function(x, upper, lower) {
  lower + (upper - lower) * macro_param_inv_logit(x)
}

macro_param_effective_bounds <- function(bounds, upper = Inf) {
  c(bounds[1], min(bounds[2], upper, na.rm = TRUE))
}

pack_macro_dynamics_params <- function(macro,
                                       phi_bounds = c(-0.995, 0.995),
                                       phi_S_upper = Inf,
                                       phi_C_upper = Inf,
                                       phi_pi_upper = Inf,
                                       include_inflation = TRUE) {
  phi_S_bounds <- macro_param_effective_bounds(phi_bounds, phi_S_upper)
  phi_C_bounds <- macro_param_effective_bounds(phi_bounds, phi_C_upper)
  theta <- c(
    logit_phi_L = macro_param_pack_bounded(macro$phi_L, phi_bounds),
    logit_phi_S = macro_param_pack_bounded(macro$phi_S, phi_S_bounds),
    logit_phi_C = macro_param_pack_bounded(macro$phi_C, phi_C_bounds),
    phi_SC = macro$phi_SC
  )
  if (!include_inflation) return(theta)

  phi_pi_bounds <- macro_param_effective_bounds(phi_bounds, phi_pi_upper)
  c(
    theta,
    logit_phi_pi = macro_param_pack_bounded(macro$phi_pi, phi_pi_bounds),
    gamma_L = macro$gamma_L,
    gamma_S = macro$gamma_S,
    gamma_C = macro$gamma_C
  )
}

unpack_macro_dynamics_params <- function(theta,
                                         phi_bounds = c(-0.995, 0.995),
                                         phi_S_upper = Inf,
                                         phi_C_upper = Inf,
                                         phi_pi_upper = Inf,
                                         include_inflation = TRUE) {
  theta <- as.numeric(theta)
  expected_length <- if (include_inflation) 8L else 4L
  if (length(theta) != expected_length) {
    stop("macro-dynamics theta must have length ", expected_length, ".", call. = FALSE)
  }
  phi_S_bounds <- macro_param_effective_bounds(phi_bounds, phi_S_upper)
  phi_C_bounds <- macro_param_effective_bounds(phi_bounds, phi_C_upper)
  macro <- list(
    phi_L = macro_param_unpack_bounded(theta[1], phi_bounds),
    phi_S = macro_param_unpack_bounded(theta[2], phi_S_bounds),
    phi_C = macro_param_unpack_bounded(theta[3], phi_C_bounds),
    phi_SC = theta[4]
  )
  if (!include_inflation) return(macro)

  phi_pi_bounds <- macro_param_effective_bounds(phi_bounds, phi_pi_upper)
  c(macro, list(
    phi_pi = macro_param_unpack_bounded(theta[5], phi_pi_bounds),
    gamma_L = theta[6],
    gamma_S = theta[7],
    gamma_C = theta[8]
  ))
}
