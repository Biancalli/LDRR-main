## Our method
### Use H inverse
### Use FDA
source('RRRidge.R')
source('glmRR.R')
source('glmE.R')
library(glmnet)
library(rrpack)

B_reg <- function(Y, X, K = NULL, pen_type = 'lasso', refit = FALSE){
  # The design matrix has been standardized
  # Args:
  #   data: Y n*m
  #         X n*p
  #         pen_type: 'lasso', 'glasso' 
  #Return:
  #   B_hat
  n <- dim(Y)[1]
  m <- dim(Y)[2]
  p <- dim(X)[2]
  B_hat <- matrix(0, nrow = p, ncol = m)
  best_lambda <- rep(0, m)
  best_gamma <- rep(NULL, m)
  
  if (pen_type == 'lasso') {
    if (is.null(K) || length(K) == 0 || K >= m) {
      for(i in 1:m){
        # alpha = 1: lasso penalty
        cv_fit_i <- cv.glmnet(X, Y[,i], alpha = 1, intercept = FALSE)
        B_hat[,i] <- coef(cv_fit_i, s = cv_fit_i$lambda.min)[-1]
        best_lambda[i] <- cv_fit_i$lambda.min
      
      }
    } else {
      
      s <- svd(X)
      D <- diag(s$d)
      Vk <- s$v[,1:K]
      Xk <- X %*% Vk
      
      for (i in 1:m) {
        # alpha = 1: lasso penalty
        Btidle_hat <- matrix(0, nrow = K, ncol = m)
        cv_fit_i <- cv.glmnet(Xk, Y[,i], alpha = 1, intercept = FALSE)
        Btidle_hat[,i] <- coef(cv_fit_i, s = cv_fit_i$lambda.min)[-1]
        best_lambda[i] <- cv_fit_i$lambda.min
      }
      B_hat <- Vk %*% Btidle_hat
    }
  
  } else if (pen_type == 'glasso') {
    
    cv_fit_i <- cv.glmnet(X, Y, family = "mgaussian", intercept = FALSE)
    coef_list <- coef(cv_fit_i, s = cv_fit_i$lambda.min)
    B_hat <- sapply(coef_list, function(x) {as.array(x[-1,])}, simplify = "array") 
  
  } else if (pen_type == 'reduced_rank') {

    if (is.null(K)) {
      rfit <- cv.rrr(Y, X)
      B_hat <- rfit$coef
      K <- rfit$rank
      cat('Reduced rank = ',K)
    } else {
      M <- MASS::ginv(t(X) %*% X)
      PY <- X %*% M %*% t(X) %*% Y
      s <- svd(PY, nu = 0, nv = K)
      B_hat <- M %*% t(X) %*% Y %*% s$v[, 1:K] %*% t(s$v[, 1:K])
      fit <- X %*% B_hat
    }
    
  } else if (pen_type == 'elasticnet') {
    #B_hat <- elasticnet_glm_v(Y, X) # real data analysis
    
    if (T) {
      for(i in 1:m){
          cv_fit_i <- elasticnet_glm(Y[,i], X)
          B_hat[,i] <- coef(cv_fit_i, s = cv_fit_i$lambda.min)[-1]
          best_lambda[i] <- cv_fit_i$lambda.min
        
      }
    }

  } else if (pen_type=='elasticnet_g') {
      cv_fit_i <- elasticnet_glm(Y, X, family = 'mgaussian')
      coef_list <- coef(cv_fit_i, s = cv_fit_i$lambda.min)
      B_hat <- sapply(coef_list, function(x) {as.array(x[-1,])}, simplify = "array")      
  
  } else if(pen_type == 'rrridge') {
    B_hat <- cv.glmrrridge(Y, X, K)
    
  } else {
    cat("Unknown penalty function!\n")
  }
  
  if(refit) {
    for(i in 1:m) {
      support_i <- which(B_hat[,i] != 0)
      if(length(support_i) >= 1) {
        X_i <- X[, support_i, drop = F]
#        cv_fit_i <- cv.glmnet(X_i, Y[,i], alpha = 0, intercept = FALSE)
#        B_hat[support_i, i] <- coef(cv_fit_i, s = cv_fit_i$lambda.min)[-1]
        B_hat[support_i, i] <- solve(crossprod(X_i), crossprod(X_i, Y[,i]))
      }
    }
  }
  
  return(list(B = B_hat, fit = X %*% B_hat, lbd = best_lambda))
}


MLDA <- function(Y, X, K=NULL, pen_type = 'lasso', scale = FALSE){
  n <- dim(Y)[1]
  
  # Center X
  X <- scale(X, center = TRUE, scale = scale)
  
  # D_pi: diag(pi), pi: classes distribution
  D_pi_hat <- 1/n * t(Y) %*% Y
  pi_hat <- diag(D_pi_hat)
  
  mu_hat <- crossprod(X, Y) %*% diag(1/pi_hat) / n
  
  # Estimate regression matrix B
  res_reg <- B_reg(Y, X, K=K, pen_type)
  B_hat <- res_reg$B
  fit <- res_reg$fit # XB

  #H_hat <- D_pi_hat - crossprod(fit) / n
  #H_hat <- (H_hat + t(H_hat))/2
  H_hat <-D_pi_hat - (t(Y) %*% fit + t(fit) %*% Y)/(2*n)
  
  if(det(H_hat) != 0){
    Omega_hat <- solve(H_hat)
  } else {
    Omega_hat <- MASS::ginv(H_hat)
  }
  
  B_star_hat <- B_hat %*% Omega_hat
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

MLDA_FDA <- function(Y, X, K = NULL, pen_type = 'lasso', scale = FALSE){
  n <- dim(Y)[1]
  m <- dim(Y)[2]
  p <- dim(X)[2]
  #K = m - 1
  # Center X
  X <- scale(X, center = TRUE, scale = scale)
  
  # D_pi: diag(pi), pi: classes distribution
  D_pi_hat <- 1/n * t(Y) %*% Y
  pi_hat <- diag(D_pi_hat)
  D_pi_hat_inv <- diag(1/pi_hat)
  
  mu_hat <- t(X) %*% Y %*% D_pi_hat_inv / n
  
  res_reg <- B_reg(Y, X, K = K, pen_type)
  B_hat <- res_reg$B
  fit <- res_reg$fit #XB

  Sigma_t <- t(fit) %*% fit / n #fit=XB
  YXB <- t(Y) %*% fit / n
  Sigma_b <- t(YXB) %*% diag(pi_hat ** (-1)) %*% YXB #?
  Sigma_w <- Sigma_t - Sigma_b
  
  res_eig <- eigen(Sigma_w)
  ell <- sum(res_eig$values >= 1e-7)
  #ell <- sum(res_eig$values >= 1e-60)
 # while(res_eig$values[length(res_eig$values)]<0){
    #res_eig$values[res_eig$values < 0] <- 1e-20
  #  near_pd_result <- nearPD(Sigma_w)
    
    # Extract the adjusted positive definite matrix
  #   Sigma_w <- as.matrix(near_pd_result$mat)
  #  res_eig <- eigen(Sigma_w)
     #ell <- sum(res_eig$values >= 1e-60)
  #}
  while(ell == 0){
    X <- X + matrix(rnorm(n*p, mean = 0, sd = 0.3), nrow = n, ncol = p)
    res_reg <- B_reg(Y, X, K = K, pen_type)
    B_hat <- res_reg$B
    fit <- res_reg$fit #XB
    
    Sigma_t <- t(fit) %*% fit / n #fit=XB
    YXB <- t(Y) %*% fit / n
    Sigma_b <- t(YXB) %*% diag(pi_hat ** (-1)) %*% YXB 
    Sigma_w <- Sigma_t - Sigma_b
    
    res_eig <- eigen(Sigma_w)
    ell <- sum(res_eig$values >= 1e-7)
  }
  
  if(ell > 0 ){
    square_inv_Sigma_w <- res_eig$vectors[,1:ell, drop = F] %*% diag((res_eig$values[1:ell])**(-1/2), ell) %*%
      t(res_eig$vectors[,1:ell, drop = F])
    
    res_eig_prod <- square_inv_Sigma_w %*% Sigma_b %*% square_inv_Sigma_w
    V_hat <- square_inv_Sigma_w %*% svd(res_eig_prod, nu = ell, nv = 0)$u
    
    B_star_hat <- B_hat %*% V_hat    
  }else{
    
    B_star_hat <- matrix(0, p, m)
  }

  
  
  if(scale){
    return(list(B_star = B_star_hat, pi = pi_hat, mu = mu_hat,
                grand_mean = attr(X, 'scaled:center'),
               grand_scale = attr(X, "scaled:scale")))
  }else{
    return(list(B_star = B_star_hat, pi = pi_hat, mu = mu_hat,
                grand_mean = attr(X, 'scaled:center')))    
  }
  
}



# Classify
Predict <- function(fitted_model, X, scale = FALSE){
  n <- dim(X)[1]
  mu <- fitted_model$mu
  pi <- fitted_model$pi
  B_star <- fitted_model$B_star
  
  # Center X
  X <- t(t(X) - fitted_model$grand_mean)
  if(scale){
    # Center and Scale X
    X <- t((t(X) - fitted_model$grand_mean)/fitted_model$grand_scale)
    
  }
  
  G <-t(diag(t(mu) %*% B_star) - 2*log(pi)  - 2 * t(X %*% B_star)) 
  predict_label <- apply(G, 1, which.min)
  return(predict_label)
}

Predict_FDA <- function(fitted_model, X, k = NULL, scale = FALSE) {

  if(scale){
    # Center and Scale X
    X <- t((t(X) - fitted_model$grand_mean)/fitted_model$grand_scale)
    
  }else{
    X <- t(t(X) - fitted_model$grand_mean)
  }
  B_star <- fitted_model$B_star
  
  if (is.null(k)){
        k <- ncol(B_star)
  # the total # of discriminant directions
  }else if(k > ncol(B_star)){
    k <- ncol(B_star)
    cat('The total # of discriminant directions',k, '\n')
  }
  
  
  B_k <- B_star[,1:k, drop = F]
  prod_mu_B_k <- t(fitted_model$mu) %*% B_k
  intercept_vec_k <- diag(tcrossprod(prod_mu_B_k))  - 2 * log(fitted_model$pi)
  fitted_mat_k <- t( - 2*t(X %*% B_k %*% t(prod_mu_B_k)) + intercept_vec_k) 
  predict_label <- apply(fitted_mat_k, 1, which.min) 
  return(predict_label)
}

elasticnet_glm <- function(Y, X, family = 'gaussian', relax = FALSE){
  #Cross validate alpha
  
  # Prepare your data
  # x <- matrix of predictor variables
  # y <- response variable vector
  
  # Create a vector of alpha values to test
  alpha_values <- seq(0,1, by=0.1) # Example sequence from 0 (ridge) to 1 (lasso)
    # Create a vector for fold assignments
  #foldid <- sample(1:10, size=dim(Y)[1], replace=TRUE) # For 10-fold CV
  
  # Initialize a list to store CV results
  cv_results <- list()

  if(relax){
    for(alpha in alpha_values){
      cv_fit <- cv.glmnet(X, Y, alpha=alpha,
                          family = "gaussian", intercept = FALSE, relax = relax) 
      statlist <- cv_fit$relaxed$statlist
      gamma <- cv_fit$relaxed$gamma
      l <- getOptcv.relaxed(statlist, gamma)
      
      # Store the results
      cv_results[[as.character(alpha)]] <- list(
        cvmin= l$cvmin, 
        lambda_min = cv_fit$relaxed$lambda.min, # value of lambda that gives minimum cvm
        gamma_min = cv_fit$relaxed$gamma.min,
        cvfit=cv_fit # The entire cv.glmnet object for further inspection if needed
      )
    }

  }else{
    # Loop over alpha values
    for (alpha in alpha_values) {
      
      # Perform cross-validation for the current alpha value
      if(family == 'gaussian'){
        cv_fit <- cv.glmnet(X, Y, alpha=alpha,
                         family = "gaussian", intercept = FALSE, relax = relax)
      }else if(family == 'mgaussian'){
              cv_fit <- cv.glmnet(X, Y, alpha=alpha,
                        family = "mgaussian", intercept = FALSE)
      }
      

      
      # Store the results
      cv_results[[as.character(alpha)]] <- list(
        #      cvm=cv_fit$cvm, # Mean cross-validated error for each lambda
        cvmin = min(cv_fit$cvm),
        #      lambda=cv_fit$lambda, # The lambda values tested,
        lambda_min = cv_fit$lambda.min, # value of lambda that gives minimum cvm
        cvfit=cv_fit # The entire cv.glmnet object for further inspection if needed
      )
    }
    
  }
  
  
  cvmins <- sapply(cv_results, function(x) x$cvmin)
  best_alpha_index <- which.min(cvmins)
  best_alpha <- alpha_values[best_alpha_index]
  fit <- cv_results[[as.character(best_alpha)]]$cvfit
  return(fit)
}

getOptcv.relaxed <-function (statlist, gamma){
    index=matrix(NA,2,2,dimnames=list(c("min","1se"),c("Lambda","Gamma")))
    cvm=lapply(statlist,"[[","cvm")
    nlams=sapply(cvm,length)
    index.lambda=unlist(lapply(nlams,seq))
    cvm=unlist(cvm)
    lambdas=unlist(lapply(statlist,"[[","lambda"))
    cvsd=unlist(lapply(statlist,"[[","cvsd"))
    nzero=unlist(lapply(statlist,"[[","nzero"))
    gammas=rep(gamma,nlams)
    index.gamma = rep(seq(along=gamma),nlams)
    names(lambdas)=NULL
    names(gammas)=NULL
 #   if(match(cvname,c("AUC","C-index"),0))cvm=-cvm
    
    cvmin = min(cvm, na.rm = TRUE)
    idmin = cvm <= cvmin
    which=order(lambdas[idmin],gammas[idmin],decreasing=TRUE)[1]
    lambda.min = lambdas[idmin][which]
    gamma.min= gammas[idmin][which]
    index["min","Lambda"]=index.lambda[idmin][which]
    index["min","Gamma"]=index.gamma[idmin][which]
    nzero.min=nzero[idmin][which]
    idmin=seq(along=lambdas)[idmin][which]
    semin = (cvm + cvsd)[idmin]
    idmin = cvm <= semin
    which=order(lambdas[idmin],gammas[idmin],decreasing=TRUE)[1]
    lambda.1se = lambdas[idmin][which]
    gamma.1se= gammas[idmin][which]
    index["1se","Lambda"]=index.lambda[idmin][which]
    index["1se","Gamma"]=index.gamma[idmin][which]
    nzero.1se=nzero[idmin][which]
    list(lambda.min = lambda.min, lambda.1se = lambda.1se, gamma.min=gamma.min,
         gamma.1se=gamma.1se,nzero.min=nzero.min,nzero.1se=nzero.1se, index=index,
         cvmin = cvmin, semin = semin)
  }
