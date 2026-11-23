Get_PIs_joint <- function(Lambda, 
                          B, 
                          X, 
                          C_list, 
                          Kappa_list, 
                          VE, 
                          do_bootstrap_SPI = TRUE,
                          no.boot = 1000, 
                          S = 1000, 
                          alpha = 0.05,
                          check.ord.switch = TRUE,
                          use_g1 = TRUE,
                          use_g2 = FALSE){
  
  m <- ncol(Lambda)  # number of factors
  p <- nrow(Lambda)  # number of features
  q <- ncol(X)      # number of covariates
  n <- nrow(X)
  tr_tcrs_lambda <- diag(tcrossprod(Lambda))
  b <- (1-VE) / VE * tr_tcrs_lambda
  Psi <- diag(x = b, nrow = p) 
  V <- tcrossprod(Lambda) + Psi
  d <- ncol(C_list[[1]])
  L <- length(C_list)
  
  beta <- as.vector(t(B))
  true_F <- rmvnorm(n, sigma = diag(m)) # factors
  f <- as.vector(true_F)  # vectorised factors
  
  
  # Observations and designed matrices --------------------------------------
  E <- rmvnorm(n, sigma = Psi) # systematic errors
  
  Y <- tcrossprod(X, B) + tcrossprod(true_F, Lambda) + E 
  y <- as.vector(Y)
  
  # Fit the FA model ----------------------------------------------------------
  X_nointercept <- X[, -1] %>%
    as.data.frame()
  colnames(X_nointercept) <- paste0("X", 1:(q-1))  
  
  # Fit the LVM using the fast_fa() function
  orig_fit <- fast_fa(y = Y, 
                      X = X_nointercept,
                      num_factors = m)
  Bhat <- orig_fit$Bhat
  betahat <- as.vector(t(Bhat))
  Lambdahat <- orig_fit$Lambdahat
  Psihat <- orig_fit$Psihat |> diag()
  Fhat <- orig_fit$Fhat
  fhat <- as.vector(Fhat)
  
  # muhat <- lapply(1:L, function(l) {
  #   as.vector(t(C_list[[l]]) %*% betahat + t(Kappa_list[[l]]) %*% fhat)
  # })
  muhat <- crossprod(bdiag(C_list), kronecker(Diagonal(L), betahat)) + crossprod(bdiag(Kappa_list), kronecker(Diagonal(L), fhat))
  muhat <- lapply(1:L, function(l) {
    muhat[(l*ncol(C_list[[1]])-ncol(C_list[[1]])+1):(l*ncol(C_list[[1]])), l]
  })
  # true_mu <- lapply(1:L, function(l) {
  #   as.vector(t(C_list[[l]]) %*% beta + t(Kappa_list[[l]]) %*% f)
  # })
  true_mu <- crossprod(bdiag(C_list), kronecker(Diagonal(L), beta)) + crossprod(bdiag(Kappa_list), kronecker(Diagonal(L), f))
  true_mu <- lapply(1:L, function(l) {
    true_mu[(l*ncol(C_list[[1]])-ncol(C_list[[1]])+1):(l*ncol(C_list[[1]])), l]
  })
  orig_PMSE <- MSE_multilde_vec2(C_list = C_list,     
                                 X = X |> as.matrix(), 
                                 Lambda = Lambdahat,
                                 Psi = Psihat,
                                 Kappa_list = Kappa_list,
                                 use_g1 = use_g1,
                                 use_g2 = use_g2)

  
  
  # CPR in this case can be adapted from Ito's article by using a Chi-sq 
  # distribution to approximate the critical value
  sqrt_mahalanobis_all <- sapply(1:L, function(l){
    sqrt(mahalanobis(muhat[[l]], true_mu[[l]], orig_PMSE[[l]]))
  })
  
  # bootstrap
  message("Calculating Bootstrap SPR...")
  if(do_bootstrap_SPI) {
    # Bootstrapping ------------------------------------------------------------
    tau_BS_collect <- numeric(no.boot)
    for (b_index in 1:no.boot) {
      # Create bootstrap data set
      boot_E <- rmvnorm(n, sigma = Psihat) 
      boot_F <- rmvnorm(n, sigma = diag(m)) 
      boot_f <- as.vector(boot_F)   
      boot_Y <- tcrossprod(X, Bhat) + tcrossprod(boot_F, Lambdahat) + boot_E 
      
      # Fit the lvm again and extract the bootstrap estimations & predictions
      boot_fit <- tryCatch(
        fast_fa(boot_Y, X_nointercept, m),
        error = function(e) NULL
      )
      
      if (is.null(boot_fit)) {
        tau_BS_collect[b_index] <- NA
        next
      }
      
      boot_Bhat <- boot_fit$Bhat
      boot_betahat <- as.vector(t(boot_Bhat))
      boot_Lambdahat <- boot_fit$Lambdahat
      boot_Psihat <- boot_fit$Psihat |> diag()
      boot_Fhat <- boot_fit$Fhat
      
      # Check order switching
      if (check.ord.switch){
        if (m == 2){
        cor11 <- cor(boot_Fhat[,1], boot_F[,1])
        cor12 <- cor(boot_Fhat[,1], boot_F[,2])
        cor22 <- cor(boot_Fhat[,2], boot_F[,2])
        cor21 <- cor(boot_Fhat[,2], boot_F[,1])
        if ((abs(cor11) + abs(cor22)) < abs(cor12) + abs(cor21)){ # if the cross cor is larger, change the order
          boot_Fhat <- boot_Fhat[,c(2,1), drop = FALSE]
          boot_Lambdahat <- boot_Lambdahat[,c(2,1), drop = FALSE]
        }
      }
      # Check sign switching
      for (j in 1:m){
        if (cor(boot_Fhat[,j], boot_F[,j]) < 0){
          boot_Fhat[,j] <- -boot_Fhat[,j]
          boot_Lambdahat[,j] <- -boot_Lambdahat[,j]
        }
      }
        }
      
      
      boot_fhat <- as.vector(boot_Fhat)
      boot_PMSE_list <- MSE_multilde_vec2(C_list = C_list,
                                          X = X |> as.matrix(),
                                          Lambda = boot_Lambdahat,
                                          Psi = boot_Psihat,
                                          Kappa_list = Kappa_list,
                                          use_g1 = use_g1,
                                          use_g2 = use_g2)

      # mu_star <- lapply(1:L, function(l) {
      #   as.vector(t(C_list[[l]]) %*% betahat + t(Kappa_list[[l]]) %*% boot_f)
      #   })
      mu_star <- crossprod(bdiag(C_list), kronecker(Diagonal(L), betahat)) + crossprod(bdiag(Kappa_list), kronecker(Diagonal(L), boot_f))
      mu_star <- lapply(1:L, function(l) {
        mu_star[(l*ncol(C_list[[1]])-ncol(C_list[[1]])+1):(l*ncol(C_list[[1]])), l]
      })
      # muhat_star <- lapply(1:L, function(l) {
      #   as.vector(t(C_list[[l]]) %*% boot_betahat + t(Kappa_list[[l]]) %*% boot_fhat)
      #   })
      muhat_star <- crossprod(bdiag(C_list), kronecker(Diagonal(L), boot_betahat)) + crossprod(bdiag(Kappa_list), kronecker(Diagonal(L), boot_fhat))
      muhat_star <- lapply(1:L, function(l) {
        muhat_star[(l*ncol(C_list[[1]])-ncol(C_list[[1]])+1):(l*ncol(C_list[[1]])), l]
      })
      
      mahalanobis_coll <- sapply(1:L, function(l){
        sqrt(as.numeric(t(mu_star[[l]] - muhat_star[[l]]) %*% solve(boot_PMSE_list[[l]]) %*% (mu_star[[l]] - muhat_star[[l]])))
      }) |> as.vector()
      
      tau <- max(mahalanobis_coll)
      tau_BS_collect[b_index] <- tau
      }
    
    # Bootstrap SPR critical value ----------------------------------------
    cv_BS <- quantile(tau_BS_collect, 1 - alpha, na.rm = TRUE)
    

    BS_coverage <- all(sqrt_mahalanobis_all < cv_BS)
  }
  else {
    BS_coverage <- NULL
  }
  gc()
  
  
  message("Calculate MC SPR...")
  K.hat <- kronecker(Psihat, Diagonal(n))
  A.hat <- cbind(kronecker(Diagonal(p), X), kronecker(Lambdahat, Diagonal(n)))
  top_left  <- matrix(0, nrow = q*p, ncol = q*p)
  top_right <- matrix(0, nrow = q*p, ncol = n*m)
  bottom_left  <- matrix(0, nrow = n*m, ncol = q*p)
  bottom_right <- Diagonal(n*m)
  Bmatrix <- rbind(
    cbind(top_left,  top_right),
    cbind(bottom_left, bottom_right))
  Sampling_covar <- as.matrix(solve(crossprod(A.hat, solve(K.hat)) %*% A.hat + Bmatrix))
  delta <- rmvnorm(S, sigma = Sampling_covar)
  
  tau_MC_collect <- numeric(S)
  for (s in 1:S){
    sample_delta <- t(delta[s, , drop = FALSE])
    mahalanobis_coll_MC <- sapply(1:L, function(l){
      design_mat <- rbind(C_list[[l]], Kappa_list[[l]])
      centered.mu <- t(design_mat) %*% sample_delta
      sqrt(t(centered.mu) %*% solve(orig_PMSE[[l]]) %*% (centered.mu))
    }) |> as.vector()
    tau_MC_collect[s] <- max(mahalanobis_coll_MC)
  }
  cv_MC <- quantile(tau_MC_collect, 1 - alpha)
  MC_coverage <- all(sqrt_mahalanobis_all < cv_MC)
  
  
  message("Calculate BO SPR...")
  cv_BO <- sqrt(qchisq(1-alpha/(L), df = d))
  BO_coverage <- all(sqrt_mahalanobis_all < cv_BO)
  
  message("Calculate CPR...")
  cv_CPR <- sqrt(qchisq(1-alpha, df = d))
  CPR_coverage <- all(sqrt_mahalanobis_all < cv_CPR)
  # Calculate the volumes of ellipsoid by each methods
  
  V_BS_all <- sapply(1:L,function(l){
    ellipsoid_volume(orig_PMSE[[l]], cv_BS)})
  V_MC_all <- sapply(1:L,function(l){
    ellipsoid_volume(orig_PMSE[[l]], cv_MC)})
  V_BO_all <- sapply(1:L,function(l){
    ellipsoid_volume(orig_PMSE[[l]], cv_BO)})
  V_CPR_all <- sapply(1:L,function(l){
    ellipsoid_volume(orig_PMSE[[l]], cv_CPR)})
  
  out <- data.frame(
    simu_round = i,
    levels_id = 1:L,
    M_distance = sqrt_mahalanobis_all,
    CPR_coverage = CPR_coverage,
    BS_coverage = BS_coverage,
    BO_coverage = BO_coverage,
    MC_coverage = MC_coverage,
    cv_CPR = cv_CPR,
    cv_BS = cv_BS,
    cv_MC = cv_MC,
    cv_BO = cv_BO,
    Volume_CPR = V_CPR_all,
    Volume_BS = V_BS_all,
    Volume_MC = V_MC_all,
    Volume_BO = V_BO_all)
  
  return(out)
}

ellipsoid_volume <- function(Sigma, c) {
  d <- nrow(Sigma)
  log_det_Sigma <- as.numeric(determinant(Sigma, logarithm = TRUE)$modulus)
  unit_ball_volume <- pi^(d / 2) / gamma(d / 2 + 1)
  
  volume <- unit_ball_volume * c^d * exp(0.5 * log_det_Sigma)
  
  return(volume)
}

 