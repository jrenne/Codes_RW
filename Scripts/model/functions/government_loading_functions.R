# ==============================================================================
# Government supply loading parameterizations
#
# These helpers build and parameterize the nominal/TIPS government loading
# matrices Lambda_G^$ and Lambda_G^pi. They are shared by the preliminary
# issuance-only model and the complete preferred-habitat model.
#
# The private-PH demand loadings are not handled here; they keep their separate
# beta-profile parameterization.
# ==============================================================================

normalize_positive <- function(x, fallback = NULL) {
  x[!is.finite(x)] <- 0
  x <- pmax(x, 0)
  if (sum(x) <= 0) {
    if (is.null(fallback)) {
      fallback <- rep(1 / length(x), length(x))
    }
    return(fallback / sum(fallback))
  }
  x / sum(x)
}

# Keep quarterly resolution at the front end, annual resolution through ten
# years, and broad five-year groups at longer maturities. This prevents a long
# model horizon from mechanically multiplying the weight placed on issuance
# observations in the likelihood.
make_issuance_measurement_groups <- function(
    H,
    prefix,
    detailed_through = 8L,
    annual_through = 40L,
    long_group_years = 5L,
    freq = 4L) {
  H <- as.integer(H)
  detailed_through <- min(as.integer(detailed_through), H)
  groups <- stats::setNames(
    as.list(seq_len(detailed_through)),
    paste0(prefix, "_h", seq_len(detailed_through))
  )
  annual_through <- min(max(as.integer(annual_through), detailed_through), H)
  first_annual <- detailed_through + 1L
  if (first_annual <= annual_through) {
    starts <- seq.int(first_annual, annual_through, by = as.integer(freq))
    annual_groups <- lapply(starts, function(first_h) {
      first_h:min(first_h + freq - 1L, annual_through)
    })
    names(annual_groups) <- vapply(annual_groups, function(h) {
      paste0(prefix, "_h", min(h), "_", max(h))
    }, character(1))
    groups <- c(groups, annual_groups)
  }
  first_long <- annual_through + 1L
  long_width <- as.integer(long_group_years) * as.integer(freq)
  if (first_long <= H) {
    starts <- seq.int(first_long, H, by = long_width)
    long_groups <- lapply(starts, function(first_h) {
      first_h:min(first_h + long_width - 1L, H)
    })
    names(long_groups) <- vapply(long_groups, function(h) {
      paste0(prefix, "_h", min(h), "_", max(h))
    }, character(1))
    groups <- c(groups, long_groups)
  }
  groups
}

make_monotone_decreasing_profile <- function(x, fallback = NULL) {
  x <- normalize_positive(x, fallback = fallback)
  H <- length(x)
  if (H < 2L) {
    return(x)
  }

  # Project the raw maturity distribution onto the cone of weakly decreasing
  # sequences. isoreg() computes an increasing isotonic regression, so apply
  # it to the negative profile and change the sign back. Normalization after
  # projection preserves the unit-sum restriction.
  projected <- -stats::isoreg(seq_len(H), -x)$yf
  normalize_positive(projected, fallback = fallback)
}

make_schedule_shape_from_issuance <- function(I, fallback = NULL) {
  avg_issuance <- colMeans(I, na.rm = TRUE)
  implied_schedule <- rev(cumsum(rev(avg_issuance)))
  normalize_positive(implied_schedule, fallback)
}

make_zero_sum_maturity_tilt <- function(shape) {
  H <- length(shape)
  maturities <- seq_len(H)
  raw <- shape * (maturities - sum(maturities * shape))
  if (!is.finite(sum(abs(raw))) || sum(abs(raw)) == 0) {
    raw <- maturities - mean(maturities)
  }
  raw / sum(abs(raw))
}

make_initial_lambdas_with_TIPS <- function(profile_data, H) {
  avg_nom_schedule <- colMeans(profile_data$S_nom, na.rm = TRUE)
  avg_tips_schedule <- colMeans(profile_data$S_tips, na.rm = TRUE)
  avg_total_schedule <- avg_nom_schedule + avg_tips_schedule
  
  fallback_nom <- normalize_positive(avg_nom_schedule, rep(1 / H, H))
  fallback_tips <- normalize_positive(avg_tips_schedule, rep(1 / H, H))
  
  # As in the nominal-only model, initialize schedule loadings from average
  # issuance flows through the aging identity.
  lambda_nom_shape <- make_schedule_shape_from_issuance(
    profile_data$I_nom, fallback = fallback_nom
  )
  lambda_tips_shape <- make_schedule_shape_from_issuance(
    profile_data$I_tips, fallback = fallback_tips
  )
  
  tips_share <- sum(avg_tips_schedule, na.rm = TRUE) /
    sum(avg_total_schedule, na.rm = TRUE)
  if (!is.finite(tips_share)) {
    tips_share <- 0
  }
  tips_share <- min(max(tips_share, 0), 1)
  
  lambda_nom_d <- (1 - tips_share) * lambda_nom_shape
  lambda_tips_d <- tips_share * lambda_tips_shape
  
  lambda_nom_M <- make_zero_sum_maturity_tilt(lambda_nom_shape)
  lambda_tips_M <- make_zero_sum_maturity_tilt(lambda_tips_shape)
  
  lambda_tips_pi <- lambda_tips_shape
  lambda_nom_pi <- -lambda_tips_shape
  
  list(
    lambda_nom = cbind(d = lambda_nom_d, M = lambda_nom_M, pi = lambda_nom_pi),
    lambda_tips = cbind(d = lambda_tips_d, M = lambda_tips_M, pi = lambda_tips_pi)
  )
}

make_piecewise_knots_from_issuance <- function(I, H, relevance_share = 0.025) {
  level <- colMeans(abs(I[, 1:H, drop = FALSE]), na.rm = TRUE)
  cutoff <- relevance_share * max(level, na.rm = TRUE)
  relevant <- which(level >= cutoff)
  # Under I_{t,h} = s_{t,h} - s_{t-1,h+1}, issuance at h marks a break
  # between the schedule buckets h and h+1.
  knots <- unique(c(1, H, relevant, pmin(H, relevant + 1)))
  sort(knots[knots >= 1 & knots <= H])
}

make_lambda_spec_with_TIPS <- function(profile_data,
                                       H,
                                       lambda_mode = c("full", "piecewise", "debt_only"),
                                       knot_relevance_share = 0.025,
                                       nominal_knots = NULL,
                                       tips_knots = NULL,
                                       maturity_curvature = 1,
                                       maturity_curvature_bounds = c(0.25, 4)) {
  lambda_mode <- match.arg(lambda_mode)
  if (lambda_mode == "full") {
    return(list(mode = "full", H = H))
  }
  
  if (is.null(nominal_knots)) {
    nominal_knots <- make_piecewise_knots_from_issuance(
      profile_data$I_nom, H, relevance_share = knot_relevance_share
    )
  }
  if (is.null(tips_knots)) {
    tips_knots <- make_piecewise_knots_from_issuance(
      profile_data$I_tips, H, relevance_share = knot_relevance_share
    )
  }

  if (lambda_mode == "debt_only") {
    if (length(maturity_curvature_bounds) != 2L ||
        any(!is.finite(maturity_curvature_bounds)) ||
        maturity_curvature_bounds[[1L]] <= 0 ||
        maturity_curvature_bounds[[1L]] >= maturity_curvature_bounds[[2L]]) {
      stop("Invalid maturity-curvature bounds.", call. = FALSE)
    }
    if (length(maturity_curvature) != 1L ||
        !is.finite(maturity_curvature) ||
        maturity_curvature < maturity_curvature_bounds[[1L]] ||
        maturity_curvature > maturity_curvature_bounds[[2L]]) {
      stop("maturity_curvature must lie within maturity_curvature_bounds.",
           call. = FALSE)
    }
  }
  
  list(
    mode = lambda_mode,
    H = H,
    nominal_knots = sort(unique(as.integer(nominal_knots))),
    tips_knots = sort(unique(as.integer(tips_knots))),
    knot_relevance_share = knot_relevance_share,
    maturity_curvature = if (lambda_mode == "debt_only") {
      as.numeric(maturity_curvature)
    } else {
      NULL
    },
    maturity_curvature_bounds = if (lambda_mode == "debt_only") {
      as.numeric(maturity_curvature_bounds)
    } else {
      NULL
    },
    tips_profile = if (lambda_mode == "debt_only") {
      make_monotone_decreasing_profile(
        colMeans(profile_data$S_tips[, seq_len(H), drop = FALSE], na.rm = TRUE)
      )
    } else {
      NULL
    },
    tips_share = if (lambda_mode == "debt_only") {
      avg_nom <- sum(colMeans(profile_data$S_nom[, seq_len(H), drop = FALSE],
                              na.rm = TRUE))
      avg_tips <- sum(colMeans(profile_data$S_tips[, seq_len(H), drop = FALSE],
                               na.rm = TRUE))
      avg_tips / (avg_nom + avg_tips)
    } else {
      NULL
    }
  )
}

make_monotone_maturity_tilt <- function(H, curvature = 1) {
  if (length(curvature) != 1L || !is.finite(curvature) || curvature <= 0) {
    stop("Maturity curvature must be a finite positive scalar.", call. = FALSE)
  }
  # Paper notation:
  #   q_h(kappa_M) = sign(h-hbar) |h-hbar|^kappa_M,
  #   tau_h = (q_h - mean(q)) / sum_j (q_j - mean(q))_+.
  # The demeaning is numerically redundant on a symmetric maturity grid but
  # keeps the zero-sum restriction explicit for any H.
  centered_h <- seq_len(H) - mean(seq_len(H))
  raw <- sign(centered_h) * abs(centered_h)^curvature
  raw <- raw - mean(raw)
  positive_mass <- sum(pmax(raw, 0))
  if (!is.finite(positive_mass) || positive_mass <= 0) {
    stop("Could not normalize the maturity tilt.", call. = FALSE)
  }
  raw / positive_mass
}

pack_maturity_curvature <- function(curvature, bounds) {
  if (length(bounds) != 2L || any(!is.finite(bounds)) ||
      bounds[[1L]] <= 0 || bounds[[1L]] >= bounds[[2L]]) {
    stop("Invalid maturity-curvature bounds.", call. = FALSE)
  }
  share <- (curvature - bounds[[1L]]) / diff(bounds)
  share <- pmin(pmax(share, 1e-8), 1 - 1e-8)
  log(share / (1 - share))
}

unpack_maturity_curvature <- function(theta, bounds) {
  bounds[[1L]] + diff(bounds) / (1 + exp(-theta))
}

make_debt_only_lambdas_with_TIPS <- function(lambda_nom_d,
                                             tips_profile,
                                             tips_share,
                                             maturity_curvature = 1) {
  H <- length(lambda_nom_d)
  if (length(tips_profile) != H || H < 2L) {
    stop("The nominal debt and fixed TIPS profiles must have length H >= 2.",
         call. = FALSE)
  }

  lambda_nom_d <- make_monotone_decreasing_profile(lambda_nom_d)
  tips_profile <- make_monotone_decreasing_profile(tips_profile)
  if (length(tips_share) != 1L || !is.finite(tips_share) ||
      tips_share < 0 || tips_share > 1) {
    stop("tips_share must be a finite scalar in [0, 1].", call. = FALSE)
  }

  # A unit total-debt innovation scales nominal debt and TIPS in their average
  # sample proportions and with their respective average maturity profiles.
  # The debt factor is therefore a pure scale factor rather than a nominal-only
  # supply factor.
  lambda_nom_d <- (1 - tips_share) * lambda_nom_d
  lambda_tips_d <- tips_share * tips_profile

  # A unit maturity-factor innovation reallocates one unit of nominal debt from
  # short to long maturities. Curvature changes the monotone cross-maturity
  # shape, while zero-sum/unit-positive-mass normalization fixes its scale.
  maturity_tilt <- make_monotone_maturity_tilt(H, maturity_curvature)
  lambda_nom_M <- maturity_tilt
  lambda_tips_M <- numeric(H)

  # A unit indexation-factor innovation replaces nominal debt with TIPS maturity by
  # maturity. Both legs use the fixed average TIPS schedule, so the total debt
  # schedule and its average maturity are unchanged at every horizon.
  lambda_nom_pi <- -tips_profile
  lambda_tips_pi <- tips_profile

  list(
    lambda_nom = cbind(d = lambda_nom_d, M = lambda_nom_M, pi = lambda_nom_pi),
    lambda_tips = cbind(d = lambda_tips_d, M = lambda_tips_M, pi = lambda_tips_pi)
  )
}

interpolate_loading <- function(knots, values, H) {
  approx(x = knots, y = values, xout = seq_len(H), rule = 2)$y
}

apply_piecewise_constraints <- function(lambda_nom, lambda_tips) {
  lambda_nom[, "M"] <- lambda_nom[, "M"] - mean(lambda_nom[, "M"])
  lambda_tips[, "M"] <- lambda_tips[, "M"] - mean(lambda_tips[, "M"])
  
  total_d <- sum(lambda_nom[, "d"]) + sum(lambda_tips[, "d"])
  if (is.finite(total_d) && abs(total_d) > 1e-10) {
    lambda_nom[, "d"] <- lambda_nom[, "d"] / total_d
    lambda_tips[, "d"] <- lambda_tips[, "d"] / total_d
  }
  
  sum_nom_pi <- sum(lambda_nom[, "pi"])
  if (is.finite(sum_nom_pi) && abs(sum_nom_pi) > 1e-10) {
    lambda_nom[, "pi"] <- -lambda_nom[, "pi"] / sum_nom_pi
  }
  sum_tips_pi <- sum(lambda_tips[, "pi"])
  if (is.finite(sum_tips_pi) && abs(sum_tips_pi) > 1e-10) {
    lambda_tips[, "pi"] <- lambda_tips[, "pi"] / sum_tips_pi
  }
  
  list(lambda_nom = lambda_nom, lambda_tips = lambda_tips)
}

pack_lambdas_with_TIPS <- function(lambda_nom, lambda_tips) {
  H <- nrow(lambda_nom)
  c(
    lambda_nom[1:(H - 1), "d"],
    lambda_tips[, "d"],
    lambda_nom[1:(H - 1), "M"],
    lambda_tips[1:(H - 1), "M"],
    lambda_nom[1:(H - 1), "pi"],
    lambda_tips[1:(H - 1), "pi"]
  )
}

pack_piecewise_lambdas_with_TIPS <- function(lambda_nom, lambda_tips, lambda_spec) {
  c(
    lambda_nom[lambda_spec$nominal_knots, "d"],
    lambda_tips[lambda_spec$tips_knots, "d"],
    lambda_nom[lambda_spec$nominal_knots, "M"],
    lambda_tips[lambda_spec$tips_knots, "M"],
    lambda_nom[lambda_spec$nominal_knots, "pi"],
    lambda_tips[lambda_spec$tips_knots, "pi"]
  )
}

pack_debt_only_lambdas_with_TIPS <- function(lambda_nom, lambda_tips, lambda_spec) {
  debt_knots <- lambda_nom[lambda_spec$nominal_knots, "d"]
  debt_knots <- make_monotone_decreasing_profile(as.numeric(debt_knots))
  debt_knots <- pmax(debt_knots, .Machine$double.eps)
  curvature <- if (is.null(lambda_spec$maturity_curvature)) {
    1
  } else {
    lambda_spec$maturity_curvature
  }
  curvature_bounds <- if (is.null(lambda_spec$maturity_curvature_bounds)) {
    c(0.25, 4)
  } else {
    lambda_spec$maturity_curvature_bounds
  }
  # There are K parameters for K nominal knots: K-1 logits of successive
  # height ratios and one bounded curvature. Each ratio lies in (0,1), so the
  # interpolated nominal profile is positive and decreasing by construction.
  successive_ratios <- debt_knots[-1L] / debt_knots[-length(debt_knots)]
  successive_ratios <- pmin(pmax(successive_ratios, 1e-8), 1 - 1e-8)
  c(
    stats::qlogis(successive_ratios),
    maturity_curvature = pack_maturity_curvature(curvature, curvature_bounds)
  )
}

unpack_full_lambdas_with_TIPS <- function(theta_lambda, H) {
  idx <- 0
  take <- function(n) {
    out <- theta_lambda[(idx + 1):(idx + n)]
    idx <<- idx + n
    out
  }
  
  lambda_nom_d <- numeric(H)
  lambda_tips_d <- numeric(H)
  lambda_nom_M <- numeric(H)
  lambda_tips_M <- numeric(H)
  lambda_nom_pi <- numeric(H)
  lambda_tips_pi <- numeric(H)
  
  lambda_nom_d[1:(H - 1)] <- take(H - 1)
  lambda_tips_d[] <- take(H)
  lambda_nom_d[H] <- 1 - sum(lambda_nom_d[1:(H - 1)]) - sum(lambda_tips_d)
  
  lambda_nom_M[1:(H - 1)] <- take(H - 1)
  lambda_tips_M[1:(H - 1)] <- take(H - 1)
  lambda_nom_M[H] <- -sum(lambda_nom_M[1:(H - 1)])
  lambda_tips_M[H] <- -sum(lambda_tips_M[1:(H - 1)])
  
  lambda_nom_pi[1:(H - 1)] <- take(H - 1)
  lambda_tips_pi[1:(H - 1)] <- take(H - 1)
  lambda_nom_pi[H] <- -1 - sum(lambda_nom_pi[1:(H - 1)])
  lambda_tips_pi[H] <- 1 - sum(lambda_tips_pi[1:(H - 1)])
  
  list(
    lambda_nom = cbind(d = lambda_nom_d, M = lambda_nom_M, pi = lambda_nom_pi),
    lambda_tips = cbind(d = lambda_tips_d, M = lambda_tips_M, pi = lambda_tips_pi)
  )
}

unpack_piecewise_lambdas_with_TIPS <- function(theta_lambda, lambda_spec) {
  H <- lambda_spec$H
  nominal_knots <- lambda_spec$nominal_knots
  tips_knots <- lambda_spec$tips_knots
  n_nom <- length(nominal_knots)
  n_tips <- length(tips_knots)
  
  idx <- 0
  take <- function(n) {
    out <- theta_lambda[(idx + 1):(idx + n)]
    idx <<- idx + n
    out
  }
  
  lambda_nom <- cbind(
    d = interpolate_loading(nominal_knots, take(n_nom), H),
    M = NA_real_,
    pi = NA_real_
  )
  lambda_tips <- cbind(
    d = interpolate_loading(tips_knots, take(n_tips), H),
    M = NA_real_,
    pi = NA_real_
  )
  lambda_nom[, "M"] <- interpolate_loading(nominal_knots, take(n_nom), H)
  lambda_tips[, "M"] <- interpolate_loading(tips_knots, take(n_tips), H)
  lambda_nom[, "pi"] <- interpolate_loading(nominal_knots, take(n_nom), H)
  lambda_tips[, "pi"] <- interpolate_loading(tips_knots, take(n_tips), H)
  
  apply_piecewise_constraints(lambda_nom, lambda_tips)
}

unpack_debt_only_lambdas_with_TIPS <- function(theta_lambda, lambda_spec) {
  H <- lambda_spec$H
  nominal_knots <- lambda_spec$nominal_knots
  n_nom <- length(nominal_knots)
  expected <- n_nom
  if (length(theta_lambda) != expected) {
    stop("Debt-only loading vector has length ", length(theta_lambda),
         "; expected ", expected, ".", call. = FALSE)
  }

  # The first nominal knot is the scale reference. Successive knot heights
  # equal the preceding height times a logistic ratio in (0,1), which imposes
  # monotonicity directly and leaves normalization to the loading constructor.
  debt_theta <- theta_lambda[seq_len(n_nom - 1L)]
  curvature_bounds <- if (is.null(lambda_spec$maturity_curvature_bounds)) {
    c(0.25, 4)
  } else {
    lambda_spec$maturity_curvature_bounds
  }
  maturity_curvature <- unpack_maturity_curvature(
    theta_lambda[[n_nom]], curvature_bounds
  )
  successive_ratios <- stats::plogis(as.numeric(debt_theta))
  knot_heights <- cumprod(c(1, successive_ratios))
  nominal_d <- interpolate_loading(
    nominal_knots, knot_heights[seq_len(n_nom)], H
  )
  out <- make_debt_only_lambdas_with_TIPS(
    nominal_d,
    tips_profile = lambda_spec$tips_profile,
    tips_share = lambda_spec$tips_share,
    maturity_curvature = maturity_curvature
  )
  out$maturity_curvature <- maturity_curvature
  out
}

pack_lambdas_with_TIPS_mode <- function(lambda_nom, lambda_tips, lambda_spec) {
  if (lambda_spec$mode == "full") {
    return(pack_lambdas_with_TIPS(lambda_nom, lambda_tips))
  }
  if (lambda_spec$mode == "debt_only") {
    return(pack_debt_only_lambdas_with_TIPS(
      lambda_nom, lambda_tips, lambda_spec
    ))
  }
  pack_piecewise_lambdas_with_TIPS(lambda_nom, lambda_tips, lambda_spec)
}

unpack_lambdas_with_TIPS <- function(theta_lambda, H, lambda_spec = NULL) {
  if (is.null(lambda_spec) || lambda_spec$mode == "full") {
    return(unpack_full_lambdas_with_TIPS(theta_lambda, H))
  }
  if (lambda_spec$mode == "debt_only") {
    return(unpack_debt_only_lambdas_with_TIPS(theta_lambda, lambda_spec))
  }
  unpack_piecewise_lambdas_with_TIPS(theta_lambda, lambda_spec)
}

check_lambda_constraints <- function(lambda_nom, lambda_tips) {
  c(
    total_d = sum(lambda_nom[, "d"]) + sum(lambda_tips[, "d"]),
    nominal_M = sum(lambda_nom[, "M"]),
    tips_M = sum(lambda_tips[, "M"]),
    nominal_pi = sum(lambda_nom[, "pi"]),
    tips_pi = sum(lambda_tips[, "pi"]),
    total_pi = sum(lambda_nom[, "pi"]) + sum(lambda_tips[, "pi"])
  )
}
