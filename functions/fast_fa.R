# A function to fit FA models quickly. ------------------------------------
fast_fa <- function(y, 
                    X,
                    num_factors) {
  
  # Note that the X should NOT contain the column associated with the intercept
  n <- nrow(y)
  
  X_design <- cbind(Intercept = 1, X) |> as.matrix()
  fit_stage1 <- lm(y ~ X_design - 1)
  get_raw_residuals <- residuals(fit_stage1, type = "response")
  
  fit_stage2 <- factanal(x = get_raw_residuals, factors = num_factors)
  
  
  out <- list(Bhat = t(coef(fit_stage1)),
              Psihat = fit_stage2$uniquenesses * apply(get_raw_residuals, 2, var)*(n-1)/n) #' Rescaling the uniqueness back to the scale of the responses, and also to account for the fact that [var()] uses n-1 in the denominator
  
  estLoadings <- (fit_stage2$loadings * sqrt(apply(residuals(fit_stage1, type = "response"), 2, var)*(n-1)/n)) #' Rescaling the uniqueness back to the scale of the responses, and also to account for the fact that [var()] uses n-1 in the denominator
  
  #' Rotate loadings to have corner constraint
  estLoadings <- estLoadings %>% 
    t %>% 
    qr %>% 
    qr.R %>% 
    t
  out$Lambdahat <- estLoadings
  
  #' Obtain predictions of LVs
  V <- tcrossprod(out$Lambdahat) + diag(out$Psihat)
  out$Fhat <- t(crossprod(out$Lambdahat, solve(V)) %*% t(get_raw_residuals))
  
  #' Constrain diagonals of Lambdas to be positive
  for(k0 in 1:num_factors) {
    if(out$Lambdahat[k0,k0] < 0) {
      out$Lambdahat[,k0] <- -out$Lambdahat[,k0]
      out$Fhat[,k0] <- -out$Fhat[,k0]
    }
  }
  
  return(out)    
}


# A function to fit FA models quickly. ------------------------------------
fast_fa_p_larger_n <- function(y, 
                    X,
                    num_factors) {
  
  # Note that X should NOT contain the column associated with the intercept
  y <- as.matrix(y)
  X <- as.matrix(X)
  
  n <- nrow(y)
  p <- ncol(y)
  m <- num_factors
  
  X_design <- cbind(Intercept = 1, X) |> as.matrix()
  fit_stage1 <- lm(y ~ X_design - 1)
  get_raw_residuals <- residuals(
    fit_stage1,
    type = "response"
  )
  
  S <- crossprod(get_raw_residuals) / n
  
  # PCA-based initial values
  eig <- eigen(S, symmetric = TRUE)
  
  initial_loading <- eig$vectors[, 1:m, drop = FALSE] %*%
    diag(sqrt(pmax(eig$values[1:m], 0)),nrow = m)
  
  initial_psi <- diag(S) - rowSums(initial_loading^2)
  initial_psi <- pmax(initial_psi, 0.1 * diag(S), 1e-6)
  
  # Optimise over log(psi) so that psi is always positive
  initial_par <- c(as.vector(initial_loading), log(initial_psi))
  
  negative_loglikelihood <- function(par) {
    Lambda <- matrix(par[1:(p * m)], nrow = p, ncol = m)
    
    psi <- exp(par[p * m + 1:p])
    
    Psi_inv_Lambda <- Lambda / psi
    M <- diag(m) + crossprod(Lambda, Psi_inv_Lambda)
    
    logdet_M <- as.numeric(
      determinant(M, logarithm = TRUE)$modulus
    )
    
    # First part:
    # sum_i r_i^T Psi^{-1} r_i
    quadratic_1 <- sum(sweep(get_raw_residuals^2, 2, psi, "/"))
    
    # Second part:
    # sum_i r_i^T Psi^{-1} Lambda
    # M^{-1} Lambda^T Psi^{-1} r_i
    U <- get_raw_residuals %*% Psi_inv_Lambda
    quadratic_2 <- sum(U * (U %*% solve(M)))
    
    # Output
    n/2 * (sum(log(psi)) + logdet_M) + 1/2 * (quadratic_1 - quadratic_2)
  }
  
  fit_stage2 <- nlminb(
    start = initial_par,
    objective = negative_loglikelihood,
    control = list(
      iter.max = 2000,
      eval.max = 10000,
      rel.tol = 1e-8
    )
  )
  
  estLoadings <- matrix(
    fit_stage2$par[1:(p * m)],
    nrow = p,
    ncol = m
  )
  
  Psihat <- exp(
    fit_stage2$par[p * m + 1:p]
  )
  
  out <- list(
    Bhat = t(coef(fit_stage1)),
    Psihat = Psihat
  )
  
  # Rotate loadings to have corner constraint
  estLoadings <- estLoadings %>% 
    t() %>% 
    qr() %>% 
    qr.R() %>% 
    t()
  
  out$Lambdahat <- estLoadings
  
  # Obtain predictions of latent variables
  V <- tcrossprod(out$Lambdahat) + diag(out$Psihat)
  
  out$Fhat <- t(
    crossprod(out$Lambdahat, solve(V)) %*% t(get_raw_residuals))
  
  # Constrain diagonals of Lambda to be positive
  for (k0 in 1:num_factors) {
    if (out$Lambdahat[k0, k0] < 0) {
      out$Lambdahat[, k0] <- -out$Lambdahat[, k0]
      out$Fhat[, k0] <- -out$Fhat[, k0]
    }
  }
  
  out$logLik <- -fit_stage2$objective
  out$convergence <- fit_stage2$convergence
  out$message <- fit_stage2$message
  
  return(out)
}