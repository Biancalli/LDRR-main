library(rrpack)

cv.glmrrridge <- function(Y, X, K = NULL, nfolds = 5){
  if(!is.null(K)) cat('cv.glmrrridge rank known',K,'\n')
  n <- dim(Y)[1]
  m <- dim(Y)[2]
  p <- dim(X)[2]
  if(F | p/n <= 0.3){
    # Rather than using a static grid of lambda values,
    # you can adaptively refine the grid based on preliminary results
    lambda_values <- seq(0,2, by=0.1) # real data analysis(n*lambda)
    lambda_values <- n * lambda_values
    #lambda_values <- seq(0,10, by = 0.5)
    #lambda_values <- seq(0,200, by=0.5) #low rank model (1) (lambda)
    # Create a vector for fold assignments
    fold_indices <- sample(1:nfolds, size = n, replace=TRUE) # For nfolds CV
    errors <- numeric(nfolds)
    
    # Initialize a list to store CV results
    cv_results <- list()
    errors <- numeric(nfolds)
    
    for (i in 1:length(lambda_values)) {
      lambda <- lambda_values[i]
      # Perform cross-validation for the current lambda value
      for (fold in 1:nfolds) {
        # Index for the test set
        test_idx <- which(fold_indices == fold)
        # Index for the training set
        train_idx <- setdiff(1:n, test_idx)
        
        # Prepare training and test data
        Y_train <- Y[train_idx, ]
        X_train <- X[train_idx, ]
        Y_test <- Y[test_idx, ]
        X_test <- X[test_idx, ]
        
        #n1 <- dim(X_train)[1]
        #Y_star_train <- rbind(Y_train, matrix(0, nrow = p, ncol = m))
        #X_star_train <- rbind(X_train, sqrt(n1 * lambda)*diag(x = 1, nrow = p, ncol = p)) # real data 
        #X_star_train <- rbind(X_train, sqrt(lambda)*diag(x = 1, nrow = p, ncol = p)) #Low rank 1
        
        # Fit model using training data
        if(is.null(K)) {
          n1 <- dim(X_train)[1]
          Y_star_train <- rbind(Y_train, matrix(0, nrow = p, ncol = m))
          X_star_train <- rbind(X_train, sqrt(n1 * lambda)*diag(x = 1, nrow = p, ncol = p)) # real data 
          fit <- cv.rrr(Y_star_train, X_star_train)
          B_hat_R <- fit$coef
          K <- fit$rank
          PY_R <- X_star_train %*% B_hat_R
          s <- svd(PY_R, nu = 0, nv = K)
          Pr <- s$v[,1:K] %*% t(s$v[,1:K])
          B_hat <-B_hat_R %*%  Pr
        }else if (K == m){
          n1 <- dim(X_train)[1]
          Y_star_train <- rbind(Y_train, matrix(0, nrow = p, ncol = m))
          X_star_train <- rbind(X_train, sqrt(n1 * lambda)*diag(x = 1, nrow = p, ncol = p)) # real data 
          #M <- solve(t(X_star_train) %*% X_star_train)
          M <- MASS::ginv(t(X_star_train) %*% X_star_train)
          B_hat_R <- M %*% t(X_star_train) %*% Y_star_train
          PY_R <- X_star_train %*% B_hat_R
          s <- svd(PY_R, nu = 0, nv = K)
          B_hat <- B_hat_R
        } else {
          n1 <- dim(X_train)[1]
          Y_star_train <- rbind(Y_train, matrix(0, nrow = p, ncol = m))
          X_star_train <- rbind(X_train, sqrt(n1 * lambda)*diag(x = 1, nrow = p, ncol = p)) # real data 
          #M <- solve(t(X_star_train) %*% X_star_train)
          M <- MASS::ginv(t(X_star_train) %*% X_star_train)
          B_hat_R <- M %*% t(X_star_train) %*% Y_star_train
          PY_R <- X_star_train %*% B_hat_R
          s <- svd(PY_R, nu = 0, nv = K)
          #s <- svd(PY_R)
          Pr <- s$v[,1:K] %*% t(s$v[,1:K])
          B_hat <-B_hat_R %*%  Pr
          # Fit model using training data
          #fit_lam <- RRRidge(X_train, Y_train, lambda, K)
          #B_hat <- fit_lam$B_hat
          
        }
        
        
        # Predict on test set
        Y_hat_test <- X_test %*% B_hat
        
        # Calculate error on the test set
        errors[fold] <- mean((Y_test - Y_hat_test)^2)
        #errors[fold] <- sqrt(psych::tr((Y_test-Y_hat_test)%*%t(Y_test-Y_hat_test)/n))
      }
      
      # Store the results
      cv_results[[i]] <- list(
        lambda = lambda,
        cvm = mean(errors) # Mean cross-validated error for each lambda
      )
    }
    
    # Analyze results
    # Find the lambda that gives the lowest cross-validated error
    cvm <- sapply(cv_results, function(r) r$cvm)
    best_lambda_index <- which.min(cvm)
    best_lambda <- lambda_values[best_lambda_index]
    best_lambda <- cv_results[[best_lambda_index]]$lambda
    cat('best lambda:',best_lambda, '\n')
    
    # Estimate the B_hat by best_lambda
    X_star <- rbind(X, sqrt(n*best_lambda)*diag(x = 1, nrow = p, ncol = p))
    X_star <- rbind(X, sqrt(best_lambda)*diag(x = 1, nrow = p, ncol = p)) # low rank 1
    Y_star <- rbind(Y, matrix(0, nrow = p, ncol = m))
    M <- MASS::ginv(t(X)%*%X)
    B_hat_R <- M %*% t(X_star) %*% Y_star
    PY_R <- X_star %*% B_hat_R
    s <- svd(PY_R, nu = 0, nv = K)
    #s <- svd(PY_R)
    Pr <- s$v[,1:K] %*% t(s$v[,1:K])
    B_hat <- B_hat_R %*%  Pr
    #fit_bst <- RRRidge(X_train, Y_train, lambda = best_lambda, K)
    #B_hat <- fit_bst$B_hat
  } else {
    cv_fit <- cv.glmnet(X, Y, family = "mgaussian", intercept = FALSE, alpha = 0)
    coef_list <- coef(cv_fit, s = cv_fit$lambda.min)
    B_hat_R <- sapply(coef_list, function(x) {as.array(x[-1,])}, simplify = "array") 
    lambda <- cv_fit$lambda.min
    cat('ridge, rr',lambda, '\n')
    X_star <- rbind(X, sqrt(n*lambda)*diag(x = 1, nrow = p, ncol = p))
    Y_star <- rbind(Y, matrix(0, nrow = p, ncol = m))
    
    if(is.null(K)) {
      fit <- cv.rrr(Y_star, X_star)
      B_hat_R <- fit$coef
      K <- fit$rank
      PY_R <- X_star %*% B_hat_R
      #s <- svd(PY_R)
      s <- svd(PY_R, nu = 0, nv = K)
      Pr <- s$v[,1:K] %*% t(s$v[,1:K])
      B_hat <-B_hat_R %*%  Pr
    }else if (K == m){
      B_hat <- B_hat_R
    }else{
      PY_R <- X_star %*% B_hat_R
      #s <- svd(PY_R)
      s <- svd(PY_R, nu = 0, nv = K)
      Pr <- s$v[,1:K] %*% t(s$v[,1:K])
      B_hat <-B_hat_R %*%  Pr
    }
  }
  
  if(F){ #Low rank model (2)

    cv_fit <- cv.glmnet(X, Y, family = "mgaussian", intercept = FALSE, alpha = 0)
    coef_list <- coef(cv_fit, s = cv_fit$lambda.min)
    B_hat_R <- sapply(coef_list, function(x) {as.array(x[-1,])}, simplify = "array") 
    lambda <- cv_fit$lambda.min
    cat('ridge, rr',lambda, '\n')
    X_star <- rbind(X, sqrt(n*lambda)*diag(x = 1, nrow = p, ncol = p))
    Y_star <- rbind(Y, matrix(0, nrow = p, ncol = m))
    
    if(is.null(K)) {
      fit <- cv.rrr(Y_star, X_star)
      B_hat_R <- fit$coef
      K <- fit$rank
      PY_R <- X_star %*% B_hat_R
      #s <- svd(PY_R)
      s <- svd(PY_R, nu = 0, nv = K)
      Pr <- s$v[,1:K] %*% t(s$v[,1:K])
      B_hat <-B_hat_R %*%  Pr
    }else if (K == m){
      B_hat <- B_hat_R
    }else{
      PY_R <- X_star %*% B_hat_R
      #s <- svd(PY_R)
      s <- svd(PY_R, nu = 0, nv = K)
      Pr <- s$v[,1:K] %*% t(s$v[,1:K])
      B_hat <-B_hat_R %*%  Pr
    }
  }
  
  return(B_hat)
}

RRRidge <- function(X, Y, lambda, K){
  n <- dim(Y)[1]
  m <- dim(Y)[2]
  p <- dim(X)[2]
  cv_fit <- glmnet(X, Y, family = 'mgaussian', alpha = 0, lambda = lambda, intercept = FALSE)
  coef_list <- coef(cv_fit)
  B_hat_R <- sapply(coef_list, function(x) {as.array(x[-1,])}, simplify = "array") 
  X_star <- rbind(X, sqrt(n*lambda)*diag(x = 1, nrow = p, ncol = p))
  PY_R <- X_star %*% B_hat_R
  s <- svd(PY_R, nu = 0, nv = K)
  Pr <- s$v[,1:K] %*% t(s$v[,1:K])
  B_hat <-B_hat_R %*%  Pr
  return(list(B_hat = B_hat, lambda = lambda))
}
