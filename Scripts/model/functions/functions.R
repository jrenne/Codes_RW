solve_a_b <- function (model, max_iter = 50)
{
  H <- length(model$xi)
  mu <- matrix(model$mu, ncol = 1)
  Phi <- model$Phi
  Sigma <- model$Sigma
  n <- sqrt(length(model$Phi))
  W <- model$W
  
  beta <- matrix(model$beta, ncol = 1)
  alpha <- matrix(model$alpha, nrow = H)
  xi <- model$xi
  xi_bar <- matrix(c(xi)/(1:H), ncol = 1)
  
  pi0 <- model$pi0
  pi1 <- matrix(model$pi1, ncol = 1)
  
  muA0 <- model$muA0                   ###
  muA1 <- matrix(model$muA1, ncol = 1) ###
  
  a1 <- matrix(model$a1, ncol = 1)
  b1 <- model$b1
  gamma <- model$gamma
  
  Gamma <- matrix(0, H, H)
  Gamma[2:H, 1:(H - 1)] <- diag(H - 1)
  
  # initialize A and B
  A <- matrix(0, H, n)  # row h is a_h'
  B <- matrix(0, H, 1)  # entry h is b_h
  
  A[1, ] <- - c(t(a1)) ## is it really a minus ?? yes
  B[1, ] <- - b1       ## is it really  a minus ?? yes
  
  # start as if gamma = 0 => muQ = mu, phiQ = phi
  for (k in 2:H){
    A[k,] <-  c(t(a1)) +  A[k-1,] %*% Phi 
    B[k,] <-  b1 +  B[k-1,] +  A[k-1,]   %*%  mu +  (t(A[k-1,] - pi1) %*% Sigma  %*% (A[k-1,] - pi1))/2 - (t(pi1) %*% Sigma  %*% pi1)/2
  }
  for (i in 1:max_iter){
    
    mathcalB <- beta + xi_bar * B
    mathcalA <- alpha +  (xi_bar %*% t(rep(1, n))) * A
    
    Theta <- Gamma %*% A
    
    lambda0 <- - gamma * t(Theta) %*% mathcalB + gamma * muA0 * pi1  # gamma * W * pi1
    lambda1 <- - gamma * t(Theta) %*% mathcalA + gamma * pi1 %*% t(muA1)
    
    muQ  <- mu  + Sigma %*% lambda0
    PhiQ <- Phi + Sigma %*% lambda1
    
    for (k in 2:H){
      
      A[k,] <- A[1,] + A[k-1,] %*% PhiQ 
      
      a_k_col <- matrix(A[k-1,], ncol = 1) 
      
      B[k,] <- (B[1,] + B[k-1,] + A[k-1,]   %*%  muQ 
                + (t(a_k_col - pi1) %*% Sigma  %*% (a_k_col - pi1))/2 - (t(pi1) %*% Sigma  %*% pi1)/2)
    }
  }
  a_yield <- -A/matrix(1:H, H, n)
  b_yield <- -B/matrix(1:H, H, 1)
  
  # compute alpha_1, beta_1:
  aux <- matrix(mathcalA[2:H, ], H - 1, n)
  alpha[1, ] <- muA1 -c(apply(aux, 2, sum)) - c(xi[1] * a1)
  
  beta[1] <- muA0 - sum(mathcalB[2:H]) - xi[1] * b1
  
  mathcalB <- beta + xi_bar * B
  mathcalA <- alpha + (xi_bar %*% t(rep(1, n))) * A
  
  return(list(A = A, B = B, a_yield = a_yield, b_yield = b_yield, alpha = alpha, beta = beta, 
              muQ = muQ, PhiQ = PhiQ, lambda0 = lambda0, lambda1 = lambda1,
              mathcalB = mathcalB, mathcalA = mathcalA))
}

solve_a_b_wpy <- function (model, max_iter = 50)
{
  H <- length(model$xi)
  mu <- matrix(model$mu, ncol = 1)
  Phi <- model$Phi
  Sigma <- model$Sigma
  n <- sqrt(length(model$Phi))
  W <- model$W
  
  beta <- matrix(model$beta, ncol = 1)
  alpha <- matrix(model$alpha, nrow = H)
  xi <- model$xi
  xi_bar <- matrix(c(xi)/(1:H), ncol = 1)
  
  pi0 <- model$pi0
  pi1 <- matrix(model$pi1, ncol = 1)
  
  a1 <- matrix(model$a1, ncol = 1)
  b1 <- model$b1
  gamma <- model$gamma
  
  Gamma <- matrix(0, H, H)
  Gamma[2:H, 1:(H - 1)] <- diag(H - 1)
  
  # initialize A and B
  A <- matrix(0, H, n)  # row h is a_h'
  B <- matrix(0, H, 1)  # entry h is b_h
  
  A[1, ] <- - c(t(a1)) ## is it really a minus ?? yes
  B[1, ] <- - b1       ## is it really  a minus ?? yes
  
  # start as if gamma = 0 => muQ = mu, phiQ = phi
  for (k in 2:H){
    A[k,] <-  c(t(a1)) +  A[k-1,] %*% Phi 
    B[k,] <-  b1 +  B[k-1,] +  A[k-1,]   %*%  mu +  (t(A[k-1,] - pi1) %*% Sigma  %*% (A[k-1,] - pi1))/2 - (t(pi1) %*% Sigma  %*% pi1)/2
  }
  for (i in 1:max_iter){
    
    mathcalB <- beta + xi_bar * B
    mathcalA <- alpha +  (xi_bar %*% t(rep(1, n))) * A
    
    Theta <- Gamma %*% A
    
    lambda0 <- - gamma * t(Theta) %*% mathcalB + gamma * W * pi1
    lambda1 <- - gamma * t(Theta) %*% mathcalA 
    
    muQ  <- mu  + Sigma %*% lambda0
    PhiQ <- Phi + Sigma %*% lambda1
    
    for (k in 2:H){
      
      A[k,] <- A[1,] + A[k-1,] %*% PhiQ 
      
      a_k_col <- matrix(A[k-1,], ncol = 1) 
      
      B[k,] <- (B[1,] + B[k-1,] + A[k-1,]   %*%  muQ 
                + (t(a_k_col - pi1) %*% Sigma  %*% (a_k_col - pi1))/2 - (t(pi1) %*% Sigma  %*% pi1)/2)
    }
  }
  a_yield <- -A/matrix(1:H, H, n)
  b_yield <- -B/matrix(1:H, H, 1)
  
  # compute alpha_1, beta_1:
  aux <- matrix(mathcalA[2:H, ], H - 1, n)
  alpha[1, ] <- -c(apply(aux, 2, sum)) - c(xi[1] * a1)
  
  beta[1] <- W - sum(mathcalB[2:H]) - xi[1] * b1
  
  mathcalB <- beta + xi_bar * B
  mathcalA <- alpha + (xi_bar %*% t(rep(1, n))) * A
  
  return(list(A = A, B = B, a_yield = a_yield, b_yield = b_yield, alpha = alpha, beta = beta, 
              muQ = muQ, PhiQ = PhiQ, lambda0 = lambda0, lambda1 = lambda1,
              mathcalB = mathcalB, mathcalA = mathcalA))
}

compute_portfolios <- function(model, W, P, Y, max_iter=50) {
  
  res <- solve_a_b(model,
                   max_iter = max_iter)
  
  H <- nrow(res$A)
  n <- ncol(res$A)
  T <- nrow(W) - 1
  
  # Storage
  Wealth <- numeric(T + 1)
  W_PY   <- numeric(T + 1)
  z_list <- vector("list", T)
  
  # Matrices used in wealth recursion
  F <- matrix(c(0, res$B[1:(H - 1)]), ncol = 1) -
    matrix(res$B, ncol = 1)
  
  G <- matrix(0, H, n)
  G[2:H, ] <- res$A[1:(H - 1), ]
  
  J <- matrix(res$A, H, n)
  
  # ---- Wealth process without exogenous in/outflows --------------------------
  
  W_PY0 <- model$muA0 + t(model$muA1) %*% matrix(W[1,],ncol=1)
  
  # Initial conditions
  W_PY[1]   <- W_PY0
  Wealth[1] <- W_PY[1] * P[1] * Y[1]
  
  # Main loop
  for (t in 1:T) {
    
    # Portfolio z_t
    z_t <- matrix(0, H, 1)
    z_t[2:H] <- res$mathcalA[2:H, ] %*%
      matrix(W[t, ], ncol = 1) +
      res$mathcalB[2:H, ]
    
    z_t[1] <- W_PY[t] - sum(z_t[2:H])
    
    z_list[[t]] <- z_t
    
    # Wealth update
    Wealth[t + 1] <- as.numeric(
      t(z_t) %*%
        exp(F + G %*% W[t + 1, ] - J %*% W[t, ])
    ) * P[t] * Y[t]
    
    # Normalized wealth
    W_PY[t + 1] <- Wealth[t + 1] / (P[t + 1] * Y[t + 1])
  }
  
  Wealth_v0 <- Wealth
  W_PY_v0   <- W_PY
  z_list_v0 <- z_list
  
  # ---- Wealth process with exogenous in/outflows -----------------------------
  
  W_PY_v1 <- model$muA0 + W %*% model$muA1
  Wealth_v1 <- W_PY_v1 * P * Y
  
  W_PY_v1_noExogFlows <- NaN * W_PY_v1
  
  for (t in 1:T) {
    
    # Portfolio z_t
    z_t <- res$mathcalA[, ] %*% matrix(W[t,], ncol = 1) + res$mathcalB[,]
    z_list[[t]] <- z_t
    
    # Wealth update
    Wealth[t + 1] <- as.numeric(
      t(z_t) %*%
        exp(F + G %*% W[t + 1, ] - J %*% W[t, ])
    ) * P[t] * Y[t]
    
    # Normalized wealth
    W_PY_v1_noExogFlows[t + 1] <- Wealth[t + 1] / (P[t + 1] * Y[t + 1])
    
  }
  
  Wealth_v1_noExogFlows <- Wealth
  z_list_v1 <- z_list
  
  return(list(
    z_v0      = z_list_v0,
    z_v1      = z_list_v1,
    W_PY_v0   = W_PY_v0,
    W_PY_v1   = W_PY_v1,
    W_PY_v1_noExogFlows   = W_PY_v1_noExogFlows,
    Wealth_v0 = Wealth_v0,
    Wealth_v1 = Wealth_v1,
    Wealth_v1_noExogFlows = Wealth_v1_noExogFlows
  ))
}


compute_yields <- function(model, scale = 1, W) {
  res <- solve_a_b(model)
  yields <- W %*% t(res$a_yield) * scale +
    matrix(1, nrow(W), 1) %*% t(res$b_yield)
  list(yields = yields, res = res)
}


simulate_VAR <- function(mu, phi, sigma, T, w0){
  
  K <- length(mu)
  w <- matrix(NA, T, K)
  w[1,] <- w0
  
  for (t in 2:T) {
    eps <- mvrnorm(1, mu = rep(0, K), Sigma = sigma)
    w[t, ] <- mu + phi %*% w[t - 1, ] + eps
  }
  return(w)
}

