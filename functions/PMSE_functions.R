MSE_multilde_vec2 <- function(C_list, 
                              X, 
                              Lambda, 
                              Psi, 
                              Kappa_list,
                              use_g1 = TRUE, 
                              use_g2 = TRUE) {
  if (!use_g1 && !use_g2) {
    stop("At least one of g1 or g2 must be used to calculate PMSE.")
  }
  
  # Dimensions
  L <- length(C_list)
  n <- nrow(X)
  V <- tcrossprod(Lambda) + Psi
  V_inv <- solve(V)
  XtXi <- solve(crossprod(X))
  
  # A = (Lambda^T V^{-1} Lambda) \kron I_n
  middle_mat <- crossprod(Lambda, V_inv %*% Lambda)
  g1_central <- kronecker(middle_mat, diag(n))
  g1_central <- as(g1_central, "sparseMatrix")
  Kappa_list_bdiag <- bdiag(Kappa_list)
  
  r <- ncol(C_list[[1]])   # dimension of multivariate target
  if (use_g1) {
    #G1 <- crossprod(K_l) - crossprod(K_l, g1_central %*% K_l)
    G1 <- crossprod(Kappa_list_bdiag) - crossprod(Kappa_list_bdiag, kronecker(Diagonal(L), g1_central) %*% Kappa_list_bdiag)
    
    starts <- seq(1, nrow(G1), by = r)
    G1 <- lapply(starts, function(i) {
      G1[i:(i + r - 1), i:(i + r - 1)] |> as.matrix()
      })
    }
  if (use_g2) {
    Var_beta <- kronecker(V, XtXi)
    KronVinvLambdatX <- kronecker(V_inv %*% Lambda, t(X))
    
    D_l <- bdiag(C_list) - kronecker(Diagonal(L), KronVinvLambdatX) %*% Kappa_list_bdiag
    G2 <- crossprod(D_l, kronecker(Diagonal(L), Var_beta) %*% D_l)
    
    starts <- seq(1, nrow(G2), by = r)
    G2 <- lapply(starts, function(i) {
      G2[i:(i + r - 1), i:(i + r - 1)] |> as.matrix()
      })
    }

  if(use_g1 & use_g2) {
    Sigma_l <- mapply(function(g1, g2) g1 + g2, G1, G2, SIMPLIFY = FALSE)
  } else if (use_g1) {
    Sigma_l <- G1
  } else if (use_g2) {
    Sigma_l <- G2
  }
  
  return(Sigma_l)
  }


MSE_mutilde2 <- function(C, 
                         X, 
                         Lambda, 
                         Psi, 
                         Kappa, 
                         use_g1 = TRUE, 
                         use_g2 = TRUE) {
  if(!use_g1 & !use_g2) {
    stop("At least one of g1 or g2 must be used to calculate PMSE.")
  }
  n <- nrow(X)
  
  V <- tcrossprod(Lambda) + Psi
  V_inv <- solve(V)
  XtXi <- solve(crossprod(X))
  middle_mat <- crossprod(Lambda, V_inv) %*% Lambda
  g1_central <- kronecker(middle_mat, Diagonal(n))
  
  L <- ncol(C)
  all_mse <- numeric(L)
  if(use_g1)
    g1_all <- colSums(Kappa^2) - diag(t(Kappa) %*% g1_central %*% Kappa)
  if(use_g2) {
    Var_beta <- kronecker(V, XtXi)
    KronVinvLambdatX <- kronecker(V_inv %*% Lambda, t(X))
    
    g2_outer_all <- C - (KronVinvLambdatX %*% Kappa)
    g2_all <- colSums(g2_outer_all * (Var_beta %*% g2_outer_all))
  }
  
  if(use_g1 & use_g2) {
    all_mse <- g1_all + g2_all
  } else if (use_g1) {
    all_mse <- g1_all
  } else if (use_g2) {
    all_mse <- g2_all
  }
  return(all_mse)
}



