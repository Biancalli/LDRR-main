SLDA <- function(X, Y, y){
  library(CVXR)
  
  # Inputs:
  # X: n x p data matrix
  # y: class labels (1,...,K)
  # K: number of classes
  
  # S be the pooled sample covariance matrix from all K class samples
  # M be the between-class scatter matrix
  
  # Step 1: compute S, M, S_rho
  
  compute_S_and_M <- function(X, Y) {
    # S be the pooled sample covariance matrix from all K class samples
    # M be the between-class scatter matrix
    n <- nrow(X)
    p <- ncol(X)
    K = ncol(Y)

    # Class means
    Mm <- t(X) %*% Y / matrix(rep(colSums(Y), each = p), nrow = p)
    
    # Within-class covariance
    Sig_W <- matrix(0, nrow = p, ncol = p)
    for (ll in 1:K) {
      ind.ll <- which(Y[, ll] == 1)
      X_ll <- X[ind.ll, , drop = FALSE]
      n_ll <- length(ind.ll)
      
      diff <- t(t(X_ll) - Mm[, ll])
      
      Sig_W <- Sig_W + (t(diff) %*% diff) / n 
    }
    
    # Between-class covariance (direct formula)
    Sigma_B <- matrix(0, nrow = p, ncol = p)
    mu <- colMeans(X)
    for (ll in 1:K) {
      ind.ll <- which(Y[, ll] == 1)
      X_k <- X[ind.ll, , drop = FALSE]
      n_k <- nrow(X_k)
      mu_k <- colMeans(X_k)
      diff <- matrix(mu_k - mu, ncol = 1)
      Sigma_B <- Sigma_B + (n_k / n) * (diff %*% t(diff))
    }

    pi = colMeans(Y)
    
    list(S = Sig_W, M = Sigma_B, pi = pi, Mm = Mm)
  }
  
  K <- ncol(Y)
  d <- ncol(X)
  n <- nrow(X)
  
  res <- compute_S_and_M(X, y, K)
  S <- res$S
  M <- res$M
  
  rho <- sqrt(log(d) / n)
  S_rho <- S + rho * diag(d)
  
  # Step 2: Solve optimization for beta_k
  
  solve_beta_k <- function(S_rho, u_k, lambda_k, beta_prev = list()) {
    p <- ncol(S_rho)
    
    beta <- Variable(p)
    
    inf_norm_constraint <- max_entries(abs(S_rho %*% beta - u_k)) <= lambda_k
    
    orthogonality_constraints <- list()
    if (length(beta_prev) > 0) {
      for (j in 1:length(beta_prev)) {
        orthogonality_constraints[[j]] <- t(beta_prev[[j]]) %*% S_rho %*% beta == 0
      }
    }
    
    objective <- Minimize(norm1(beta))
    
    problem <- Problem(objective, c(list(inf_norm_constraint), orthogonality_constraints))
    
    result <- solve(problem)
    
    result$getValue(beta)
  }
  
  # Step 3: Grid search over lambda_k
  
  grid_search_beta_k <- function(S_rho, u_k, beta_prev = list(), n_grid = 30) {
    d <- ncol(S_rho)
    n <- nrow(S_rho)
    
    lambda_min <- log(d) / n
    lambda_max <- norm(u_k, "I") # infinity norm
    
    # log10 scale grid
    lambda_grid <- 10^(seq(log10(lambda_min), log10(lambda_max), length.out = n_grid))
    
    beta_list <- list()
    
    for (lambda_k in lambda_grid) {
      beta_k <- solve_beta_k(S_rho, u_k, lambda_k, beta_prev)
      beta_list[[length(beta_list) + 1]] <- list(lambda = lambda_k, beta = beta_k)
    }
    
    beta_list
  }
  
  # Example for one u_k:
  # Suppose you have computed eigenvectors of S_rho^{-1} M or used the u_k from the algorithm
  # Example u_k = the k-th eigenvector of inv(S_rho) %*% M
  
  eig <- eigen(solve(S_rho) %*% M)
  u_k <- eig$vectors[, 1]  # for example, first component
  
  # Run grid search
  beta_prev <- list()  # for k = 1
  beta_candidates <- grid_search_beta_k(S_rho, u_k, beta_prev, n_grid = 30)
  
  # Now you can select the best beta_k from beta_candidates based on validation performance
  
}


library(caret)  # for createFolds

# Function to compute classification error using nearest-centroid rule
compute_classification_error <- function(X_train, y_train, X_test, y_test, beta_k) {
  # Project data
  Z_train <- X_train %*% beta_k
  Z_test <- X_test %*% beta_k
  nL = ncol(y_train)
  # Compute centroids in projected space
  class_labels <- 1:nL
  centroids <- sapply(class_labels, function(cls) {
    mean(Z_train[y_train == cls])
  })
  
  # Predict test samples
  predictions <- sapply(Z_test, function(z) {
    class_labels[which.min(abs(z - centroids))]
  })
  
  # Misclassification rate
  mean(predictions != y_test)
}

# Cross-validation wrapper for selecting best beta_k
select_best_beta_k_cv <- function(X, y, beta_candidates, n_folds = 5) {
  folds <- createFolds(y, k = n_folds, list = TRUE)
  
  lambda_errors <- numeric(length(beta_candidates))
  
  for (i in seq_along(beta_candidates)) {
    beta_k <- beta_candidates[[i]]$beta
    fold_errors <- numeric(n_folds)
    
    for (fold_idx in seq_along(folds)) {
      test_idx <- folds[[fold_idx]]
      train_idx <- setdiff(seq_along(y), test_idx)
      
      X_train <- X[train_idx, , drop = FALSE]
      y_train <- y[train_idx]
      X_test <- X[test_idx, , drop = FALSE]
      y_test <- y[test_idx]
      
      fold_errors[fold_idx] <- compute_classification_error(X_train, y_train, X_test, y_test, beta_k)
    }
    
    lambda_errors[i] <- mean(fold_errors)
  }
  
  # Find lambda with lowest CV error
  best_idx <- which.min(lambda_errors)
  
  list(
    best_beta = beta_candidates[[best_idx]]$beta,
    best_lambda = beta_candidates[[best_idx]]$lambda,
    cv_errors = lambda_errors,
    beta_candidates = beta_candidates
  )
}

# Example usage:
# beta_candidates was computed by grid_search_beta_k() for u_k

cv_result <- select_best_beta_k_cv(X, y, beta_candidates, n_folds = 5)

# The best beta_k is:
best_beta_k <- cv_result$best_beta
best_lambda_k <- cv_result$best_lambda
