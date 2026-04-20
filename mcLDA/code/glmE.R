elasticnet_glm_v <- function(Y, X, family = 'gaussian'){
  #Cross validate alpha
  L <- dim(Y)[2]
  p <- dim(X)[2]
  # Prepare your data: vectorize
  ytilde <- as.vector(Y)
  Xtilde <- blockdiag(X, L)

  # Create a vector of alpha values to test
  alpha_values <- seq(0,1, by=0.1) # sequence from 0 (ridge) to 1 (lasso)
  
  # Initialize a list to store CV results
  cv_results <- list()
  # Loop over alpha values
  for (alpha in alpha_values) {
    
    # Perform cross-validation for the current alpha value
    cv_fit <- cv.glmnet(Xtilde, ytilde, alpha=alpha,
                          family = "gaussian", intercept = FALSE)

    # Store the results
    cv_results[[as.character(alpha)]] <- list(
      #      cvm=cv_fit$cvm, # Mean cross-validated error for each lambda
      cvmin = min(cv_fit$cvm),
      #      lambda=cv_fit$lambda, # The lambda values tested,
      lambda_min = cv_fit$lambda.min, # value of lambda that gives minimum cvm
      cvfit=cv_fit # The entire cv.glmnet object for further inspection if needed
    )
  }
  
  
  
  cvmins <- sapply(cv_results, function(x) x$cvmin)
  best_alpha_index <- which.min(cvmins)
  best_alpha <- alpha_values[best_alpha_index]
  fit <- cv_results[[as.character(best_alpha)]]$cvfit
  B_hat_v <- coef(fit, s = fit$lambda.min)[-1]
  B_hat <- matrix(B_hat_v, nrow = p, ncol = L)
  return(B_hat)
}

blockdiag <- function(X, L){
  # Create a list with L copies of X
  block_list <- replicate(L, X, simplify = FALSE)
  
  # Create the block diagonal matrix
  block_diag_X <- Matrix::bdiag(block_list)
  
  return(block_diag_X)
}


