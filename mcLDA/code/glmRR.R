library(psych)  # for tr function

# Reduced rank regression function
RR <- function(Y, X, K) {
  M <- MASS::ginv(t(X) %*% X)
  PY <- X %*% M %*% t(X) %*% Y
  s <- svd(PY, nu = 0, nv = K)
  B_hat <- M %*% t(X) %*% Y %*% s$v[, 1:K] %*% t(s$v[, 1:K])
  fit <- X %*% B_hat
  
  # Calculate error (mean squared prediction error)
  mse = mean((Y - Y_hat)^2)
  return(list(B_hat = B_hat, Y_hat = Y_hat, mse = mse))
}

# Cross-validation function for Reduced Rank Regression
cross_validation_RR <- function(Y, X, N_folds = 10) {
  n <- dim(Y)[1]
  m <- dim(Y)[2]
  p <- dim(X)[2]
  
  max_K <- min(m, p)
  K_folds <- 2:max_K
  cv_errors <- matrix(0, nrow = length(K_folds), ncol = 2)

  fold_indices <- cut(seq(1, n), breaks = N_folds, labels = FALSE)
  indices <- sample(1:n)
  
  for (i in 1:length(K_folds)) {
    K <- K_folds[i]
    errors <- numeric(N_folds)
    
    for (fold in 1:N_folds) {
      # Index for the test set
      test_idx <- which(fold_indices == fold)
      # Index for the training set
      train_idx <- setdiff(1:n, test_idx)
      
      # Prepare training and test data
      Y_train <- Y[train_idx, ]
      X_train <- X[train_idx, ]
      Y_test <- Y[test_idx, ]
      X_test <- X[test_idx, ]
      
      # Fit model using training data
      fit <- RR(Y_train, X_train, K)
      
      # Predict on test set
      Y_hat_test <- X_test %*% fit$B_hat
      
      # Calculate error on the test set
      errors[fold] <- mean((Y_test - Y_hat_test)^2)
    }
    print(errors)
    # Store the mean of errors for this K
    cv_errors[i, ] <- c(K, mean(errors))
  }
  
  # Find the K with the minimum mean error
  best_K <- cv_errors[which.min(cv_errors[,2]),1]
  print(cv_errors)
  
  
  
  return(best_K)
}


