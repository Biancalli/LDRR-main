MLDA_ben <- function(Y, X, B, scale = FALSE){
  n <- dim(Y)[1]
  # Center X
  X_m <- colMeans(X)
  X <- scale(X, center = TRUE, scale = scale)
  
  # D_pi: diag(pi), pi: classes distribution
  D_pi_hat <- 1/n * t(Y) %*% Y
  pi_hat <- diag(D_pi_hat)
  
  mu_hat <- crossprod(X, Y) %*% diag(1/pi_hat) / n

  fit <- X %*% B
  
  H_hat <- D_pi_hat - crossprod(fit) / n
  
  if(det(H_hat) != 0){
    Omega_hat <- solve(H_hat)
  } else {
    Omega_hat <- MASS::ginv(H_hat)
  }
  
  B_star_hat <- B %*% Omega_hat
  if(scale){
    return(list(B_star = B_star_hat, pi = pi_hat, mu = mu_hat,
                grand_mean = attr(X, 'scaled:center'),
                Omega = Omega_hat, grand_scale = attr(X, "scaled:scale")))
  }else{
    return(list(B_star = B_star_hat, pi = pi_hat, mu = mu_hat,
                grand_mean = attr(X, 'scaled:center'),
                Omega = Omega_hat))    
  }
  
}

MLDA_FDA_ben <- function(Y, X, B, scale = FALSE){
  n <- dim(Y)[1]
  m <- dim(Y)[2]
  #K = m - 1
  # Center X
  X <- scale(X, center = TRUE, scale = scale)
  
  # D_pi: diag(pi), pi: classes distribution
  D_pi_hat <- 1/n * t(Y) %*% Y
  pi_hat <- diag(D_pi_hat)
  D_pi_hat_inv <- diag(1/pi_hat)
  
  mu_hat <- t(X) %*% Y %*% D_pi_hat_inv / n
  
 
  
  fit <-  X %*% B
  
  Sigma_t <- t(fit) %*% fit / n #fit=XB
  YXB <- t(Y) %*% fit / n
  Sigma_b <- t(YXB) %*% diag(pi_hat ** (-1)) %*% YXB #?
  Sigma_w <- Sigma_t - Sigma_b
  
  res_eig <- eigen(Sigma_w)
  ell <- sum(res_eig$values >= 1e-7)
  square_inv_Sigma_w <- res_eig$vectors[,1:ell, drop = F] %*% 
    diag((res_eig$values[1:ell])**(-1/2), ell) %*% t(res_eig$vectors[,1:ell, drop = F])
  
  
  res_eig_prod <- square_inv_Sigma_w %*% Sigma_b %*% square_inv_Sigma_w
  V_hat <- square_inv_Sigma_w %*% svd(res_eig_prod, nu = ell, nv = 0)$u
  
  B_star_hat <- B %*% V_hat 
  
  return(list(B_star = B_star_hat, pi = pi_hat, mu = mu_hat,
              grand_mean = attr(X, "scaled:center")))
  
  if(scale){
    return(list(B_star = B_star_hat, pi = pi_hat, mu = mu_hat,
                grand_mean = attr(X, 'scaled:center'),
                grand_scale = attr(X, "scaled:scale")))
  }else{
    return(list(B_star = B_star_hat, pi = pi_hat, mu = mu_hat,
                grand_mean = attr(X, 'scaled:center')))    
  }
  
}



pred_ben1 <- function(X, mu, probs, Sigma_w){
  n <- dim(X)[1]
  B_star <- solve(Sigma_w) %*% mu

  G <-t(diag(t(mu) %*% B_star) - 2*log(probs)  - 2 * t(X %*% B_star)) 
  predict_label <- apply(G, 1, which.min)
  return(predict_label)
}

pred_ben2 <- function(X, mu, probs, Sigma_w, B){
  G <- function(x){
    g <- diag(t(x-mu) %*% B %*% MASS::ginv(t(B)%*%Sigma_w%*%B) %*% t(B) %*% (x-mu)) - 2*log(probs)
    which.min(g)
  }
  
  predict_label <- apply(X, 1, G)
  return(predict_label)
}


