# Regression checks for the factorized preferred-habitat equilibrium solver.

suppressPackageStartupMessages(library(Rcpp))

source("Scripts/model/functions/complete_model_functions.R")
sourceCpp(
  "Scripts/model/functions/functions_matrix.cpp",
  rebuild = TRUE,
  showOutput = FALSE
)
source("Scripts/model/functions/functions_matrix.R")

# Check the two algebraic substitutions independently of the model solution.
set.seed(4821)
N <- 240L
n <- 8L
Theta_star <- matrix(rnorm(N * n), N, n)
Sigma <- crossprod(matrix(rnorm(n * n), n, n)) / n
kappa <- exp(rnorm(N, sd = 0.1))
mu_pi1 <- rnorm(n)
Theta_star[1L, ] <- -mu_pi1
mathcalB <- rnorm(N)
mathcalA <- matrix(rnorm(N * n), N, n)

cov_returns <- diag(kappa) %*% Theta_star %*% Sigma %*% t(Theta_star) %*% diag(kappa)
M_dense <- sweep(cov_returns, 2L, cov_returns[1L, ], `-`)

weighted_Theta <- sweep(Theta_star, 1L, kappa, `*`)
risk_left <- (
  weighted_Theta + kappa[1L] * tcrossprod(rep(1, N), mu_pi1)
) %*% Sigma

factorized_B <- risk_left %*% (
  t(Theta_star) %*% (kappa * mathcalB)
)
factorized_A <- risk_left %*% (
  t(Theta_star) %*% sweep(mathcalA, 1L, kappa, `*`)
)

stopifnot(
  isTRUE(all.equal(
    as.vector(M_dense %*% mathcalB),
    as.vector(factorized_B),
    tolerance = 1e-11
  )),
  isTRUE(all.equal(
    M_dense %*% mathcalA,
    factorized_A,
    tolerance = 1e-11
  ))
)

H_test <- 120L
rhs <- matrix(rnorm(H_test * 3L), H_test, 3L)
Gamma_minus1 <- matrix(0, H_test, H_test)
Gamma_minus1[cbind(2:H_test, 1:(H_test - 1L))] <- 1

stopifnot(isTRUE(all.equal(
  solve(Gamma_minus1 - diag(H_test), rhs),
  -apply(rhs, 2L, cumsum),
  tolerance = 1e-13
)))

# Check complete solutions from the optimized C++ and reference R paths at
# both the legacy ten-year horizon and the benchmark thirty-year horizon.
solution_fields <- c(
  "A_dollar", "B_dollar", "A_pi", "B_pi", "C", "D", "Theta",
  "kappa", "M", "Ew", "Vw", "error_path"
)

for (H in c(40L, 120L)) {
  model <- make_complete_model_example(H = H, freq = 4)
  answer_cpp <- solve_ph_bonds_cpp_eigen(
    model,
    tol = 1e-10,
    max_iter = 1000L,
    damping = 1,
    verbose = FALSE
  )
  answer_r <- solve_ph_bonds(
    model,
    tol = 1e-10,
    max_iter = 1000L,
    damping = 1,
    verbose = FALSE
  )

  stopifnot(
    isTRUE(answer_cpp$converged),
    isTRUE(answer_r$converged),
    as.integer(answer_cpp$iter) == as.integer(answer_r$iter),
    all(answer_cpp$M[1L, ] == 0),
    all(answer_r$M[1L, ] == 0),
    isTRUE(all.equal(as.numeric(answer_cpp$A_dollar[1L, ]), as.numeric(model$a1))),
    isTRUE(all.equal(as.numeric(answer_cpp$B_dollar[1L]), as.numeric(model$b1)))
  )
  for (field in solution_fields) {
    stopifnot(isTRUE(all.equal(
      as.numeric(answer_cpp[[field]]),
      as.numeric(answer_r[[field]]),
      tolerance = 1e-11
    )))
  }

  fast <- solve_ph_bonds_cpp_eigen(model, tol = 1e-11, max_iter = 500L,
                                  verbose = FALSE, accelerate = TRUE)
  coefficients <- c("A_dollar", "B_dollar", "A_pi", "B_pi")
  checked <- solve_ph_bonds_cpp_eigen(model, init = fast[coefficients], tol = 1e-11,
                                     max_iter = 1L, verbose = FALSE)
  stopifnot(fast$converged, checked$converged,
            max(abs(unlist(fast[coefficients]) -
                    unlist(answer_cpp[coefficients]))) < 1e-8)

  # Construct the portfolio first-order condition directly, without M or
  # the price update. Its components must equal the same multiplier.
  real_exposure <- sweep(answer_cpp$Theta, 2L, as.numeric(model$mu_pi1), `-`)
  return_cov <- real_exposure %*% model$Sigma %*% t(real_exposure)
  gross_cov <- return_cov * tcrossprod(as.numeric(answer_cpp$kappa))
  holdings_slope <- rbind(model$mathcalA_dollar_G - model$mathcalA_dollar_P,
                          model$mathcalA_pi_G - model$mathcalA_pi_P)
  holdings_intercept <- c(model$mathcalB_dollar_G - model$mathcalB_dollar_P,
                          model$mathcalB_pi_G - model$mathcalB_pi_P)
  for (w in list(answer_cpp$Ew, answer_cpp$Ew + 0.01)) {
    log_mean <- answer_cpp$C - model$mu_pi0 + answer_cpp$D %*% w +
      real_exposure %*% (model$mu + model$Phi %*% w) + diag(return_cov) / 2
    holdings <- holdings_intercept + holdings_slope %*% w
    score <- log_mean - model$gamma * gross_cov %*% holdings
    stopifnot(max(abs(score - score[1L])) < 1e-10)
  }

  # A tiny step cannot certify the underlying equilibrium equations.
  stopifnot(
    !solve_ph_bonds_cpp_eigen(model, max_iter = 1L, damping = 1e-12,
                              verbose = FALSE)$converged,
    !solve_ph_bonds(model, max_iter = 1L, damping = 1e-12,
                    verbose = FALSE)$converged
  )
}

model <- make_complete_model_example(H = 40L)
model$mu_pi0 <- 0.002
legacy <- model
legacy$inflation_deflation <- NULL

for (weight in c(0, 0.35, 1)) {
  model$inflation_deflation <- weight
  cpp <- solve_complete_model(model, use_eh_only = FALSE, tol = 1e-12)
  reference <- solve_ph_bonds(model, tol = 1e-12, verbose = FALSE)
  stopifnot(cpp$converged, reference$converged)
  for (field in c("B_dollar", "B_pi", "A_dollar", "A_pi", "kappa", "M")) {
    stopifnot(isTRUE(all.equal(as.numeric(cpp[[field]]), as.numeric(reference[[field]]), tolerance = 1e-11)))
  }
  fast <- solve_complete_model(model, use_eh_only = FALSE, tol = 1e-12,
                               accelerate = TRUE)
  stopifnot(fast$converged, max(abs(unlist(fast[coefficients]) -
                                  unlist(cpp[coefficients]))) < 1e-9)
  adjusted <- sweep(cpp$Theta, 2L, weight * as.numeric(model$mu_pi1), "-")
  stopifnot(all(cpp$M[1L, ] == 0),
            isTRUE(all.equal(unname(cpp$Theta_adjusted), unname(adjusted))))
  variance <- diag(adjusted %*% model$Sigma %*% t(adjusted))
  expected_log_gross <- drop(cpp$C - weight * model$mu_pi0 + cpp$D %*% cpp$Ew +
    adjusted %*% (model$mu + model$Phi %*% cpp$Ew)) + variance / 2
  net <- c(model$mathcalB_dollar_G - model$mathcalB_dollar_P,
           model$mathcalB_pi_G - model$mathcalB_pi_P) +
    rbind(model$mathcalA_dollar_G - model$mathcalA_dollar_P,
          model$mathcalA_pi_G - model$mathcalA_pi_P) %*% cpp$Ew
  compensated <- expected_log_gross - model$gamma * cpp$M %*% net
  stopifnot(max(abs(compensated - compensated[1])) < 1e-10)
  risk <- cpp$prices_of_risk
  portfolio_risk <- -model$gamma * crossprod(adjusted, as.numeric(cpp$kappa) * net)
  stopifnot(max(abs(risk$eta0 + risk$eta1 %*% cpp$Ew -
                      (portfolio_risk - weight * model$mu_pi1))) < 1e-10,
            max(abs(risk$eta0_real - risk$eta0_nominal - model$mu_pi1)) < 1e-12)
}
stopifnot(isTRUE(all.equal(cpp$B_pi, solve_complete_model(
  legacy, use_eh_only = FALSE, tol = 1e-12)$B_pi, tolerance = 1e-13)))

model$log_return_covariance <- TRUE
model$inflation_deflation <- 0.35
cpp <- solve_complete_model(model, FALSE, tol = 1e-12, accelerate = TRUE)
reference <- solve_ph_bonds(model, tol = 1e-12, verbose = FALSE)
stopifnot(cpp$converged, reference$converged, all(cpp$kappa == 1),
          max(abs(cpp$mean_gross_return - 1)) > 1e-5)
for (field in c(coefficients, "mean_gross_return", "M")) {
  stopifnot(max(abs(cpp[[field]] - reference[[field]])) < 1e-9)
}
adjusted <- cpp$Theta_adjusted
expected_M <- sweep(adjusted, 2L, adjusted[1L, ], `-`) %*%
  model$Sigma %*% t(adjusted)
stopifnot(max(abs(cpp$M - expected_M)) < 1e-12)
model$mathcalB_dollar_G[c(4L, 40L), 1L] <- c(-0.03, 0.03)
shifted <- solve_complete_model(model, FALSE, tol = 1e-12, init = cpp)
stopifnot(shifted$converged, max(abs(shifted$A_dollar - cpp$A_dollar)) < 1e-10,
          max(abs(shifted$A_pi - cpp$A_pi)) < 1e-10,
          max(abs(shifted$B_dollar - cpp$B_dollar)) > 1e-5)

cat("Equilibrium-solver optimization checks passed.\n")
