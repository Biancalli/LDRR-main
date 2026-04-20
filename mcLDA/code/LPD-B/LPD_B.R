library(CVXR)
library(caret)
library(MASS)  # for mvrnorm if needed for simulating data

# Compute S and M matrices
compute_S_and_M <- function(X, y, K) {
  # S be the pooled sample covariance matrix from all K class samples(within-class)
  # M be the between-class scatter matrix
  n <- nrow(X)
  p <- ncol(X)
  
  mu_hat <- colMeans(X)
  
  S <- matrix(0, p, p)
  M <- matrix(0, p, p)
  Mean <- matrix(0, p, K)
  pi_hat <- rep(0, K)
  for (k in 1:K) {
    X_k <- X[y == k, , drop = FALSE]
    n_k <- nrow(X_k)
    mu_k <- colMeans(X_k)
    Mean[,k] <- mu_k
    pi_hat[k] <- n_k / n
    # S matrix
    #for (j in 1:n_k) {
    #  x_kj <- X_k[j, ]
    #  S <- S + (x_kj - mu_k) %*% t(x_kj - mu_k)
    #}
    S <- S + (t(X_k) - mu_k) %*% t(t(X_k) - mu_k) 
    
    # M matrix
    M <- M + n_k * (mu_k - mu_hat) %*% t(mu_k - mu_hat) 
  }
  
  S <- S / n
  M <- M / n
  
  list(S = S, M = M, Mean = Mean, pi = pi_hat)
}

# Solve beta_k optimization problem
solve_beta_k_old <- function(S_rho, u_k, lambda_k, beta_prev = list()) {
  p <- ncol(S_rho)
  
  beta <- Variable(p, 1)  
  
  inf_norm_constraint <- max_entries(abs(S_rho %*% beta - as.matrix(u_k))) <= lambda_k
  
  orthogonality_constraints <- list()
  if (length(beta_prev) > 0) {
    for (j in 1:length(beta_prev)) {
      orthogonality_constraints[[j]] <- t(beta_prev[[j]]) %*% S_rho %*% beta == 0
    }
  }
  
  objective <- Minimize(norm1(beta))
  
  if (length(beta_prev) == 0){
    problem <- Problem(objective, list(inf_norm_constraint))
    
  } else {
    problem <- Problem(objective, c(list(inf_norm_constraint), orthogonality_constraints))
    
  }
  
  result <- solve(problem,   solver = "ECOS") 
  #result <- solve(problem, solver = 'SCS')
  if (result$status == "optimal") {
    beta_hat <- result$getValue(beta)
    return(beta_hat)
  } else {
    warning("Solver did not converge, status = ", result$status)
    return(rep(NA, p))
  }
}

solve_beta_k <- function(S_rho, u_k, lambda_k, beta_prev = list()) {
  # LP
  p <- ncol(S_rho)
  
  beta <- Variable(p, 1)
  t <- Variable(p, 1)   # auxiliary variables for |beta_i|
  
  # L1-norm via auxiliary variables:
  l1_constraints <- list(beta <= t, beta >= -t)
  
  # Infinity-norm constraint:
  inf_norm_constraint <- list(S_rho %*% beta - as.matrix(u_k) <= lambda_k,
                              S_rho %*% beta - as.matrix(u_k) >= -lambda_k)
  
  # Orthogonality constraints:
  orthogonality_constraints <- list()
  if (length(beta_prev) > 0) {
    for (j in 1:length(beta_prev)) {
      orthogonality_constraints[[j]] <- t(beta_prev[[j]]) %*% S_rho %*% beta == 0
    }
  }
  
  # Objective: sum(t), which is equivalent to L1 norm of beta
  objective <- Minimize(sum(t))
  
  # All constraints:
  constraints <- c(l1_constraints, inf_norm_constraint, orthogonality_constraints)
  
  # Define problem
  problem <- Problem(objective, constraints)
  
  # Solve — can now use OSQP or ECOS or SCS
  result <- solve(problem, solver = "OSQP")  # You can also try ECOS or SCS here
  
  # Return solution
  if (result$status == "optimal") {
    beta_hat <- result$getValue(beta)
    return(beta_hat)
  } else {
    warning("Solver did not converge, status = ", result$status)
    return(rep(NA, p))
  }
}


# Grid search over lambda_k
grid_search_beta_k <- function(S_rho, u_k, beta_prev = list(), n_grid = 30) {
  d <- ncol(S_rho)
  n <- nrow(S_rho)
  
  lambda_min <-  log(d) / n
  #lambda_max <- norm(u_k, "I")  # infinity norm
  lambda_max <- max(abs(u_k))
  lambda_grid <- 10^(seq(log10(lambda_min), log10(lambda_max), length.out = n_grid))
  
  beta_list <- list()
  
  for (lambda_k in lambda_grid) {
    beta_k <- solve_beta_k(S_rho, u_k, lambda_k, beta_prev)
    if(!anyNA(beta_k)) beta_list[[length(beta_list) + 1]] <- list(lambda = lambda_k, beta = beta_k)
    
  }
  
  
  beta_list
}

# Compute classification error
compute_classification_error <- function(X_train, y_train, X_test, y_test, beta_k) {
  Z_train <- X_train %*% beta_k
  Z_test <- X_test %*% beta_k
  
  class_labels <- unique(y_train)
  centroids <- sapply(class_labels, function(cls) {
    mean(Z_train[y_train == cls])
  })
  
  predictions <- sapply(Z_test, function(z) {
    class_labels[which.min(abs(z - centroids))]
  })
  
  mean(predictions != y_test)
}

# Select best beta_k using CV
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
  
  #best_idx <- which.min(lambda_errors)
  
  #list(
  # best_beta = beta_candidates[[best_idx]]$beta,
  #  best_lambda = beta_candidates[[best_idx]]$lambda,
  #  cv_errors = lambda_errors,
  #  beta_candidates = beta_candidates
  #)
  
  # Find ALL indices with minimal error (allowing for multiple)
  min_error <- min(lambda_errors)
  best_indices <- which(abs(lambda_errors - min_error) < 1e-8)  # tolerance
  
  # Median lambda among the best ones
  lambda_values <- sapply(beta_candidates[best_indices], function(obj) obj$lambda)
  median_lambda <- median(lambda_values)
  
  # Find the beta corresponding to median lambda
  # (Find index in original grid that matches median_lambda)
  median_idx <- which.min(abs(sapply(beta_candidates, function(obj) obj$lambda) - median_lambda))
  
  list(
    best_beta = beta_candidates[[median_idx]]$beta,
    best_lambda = beta_candidates[[median_idx]]$lambda
    #cv_errors = lambda_errors
    #beta_candidates = beta_candidates
  )
}



# MASTER FUNCTION: Run full LPD-B
run_LPD_B <- function(X, y, K, n_grid = 30, n_folds = 5) {
  n <- nrow(X)
  d <- ncol(X)
  
  # Step 1: Compute S, M, S_rho
  res <- compute_S_and_M(X, y, K)
  S <- res$S
  M <- res$M
  
  rho <- sqrt(log(d) / n)
  S_rho <- S + rho * diag(d)
  
  # Step 2: Compute eigenvectors of M
  eig <- eigen(M)
  
  # Step 3: Iteratively compute beta_k
  beta_list <- list()
  lambda_list <- numeric(K - 1)
  #cv_error_list <- list()
  
  beta_prev <- list()
  
  for (k in 1:(K - 1)) {
    cat("Processing beta_", k, "...\n")
    
    u_k <- eig$vectors[, k]
    
    beta_candidates <- grid_search_beta_k(S_rho, u_k, beta_prev, n_grid)
    
    cv_result <- select_best_beta_k_cv(X, y, beta_candidates, n_folds)
    
    beta_list[[k]] <- cv_result$best_beta
    lambda_list[k] <- cv_result$best_lambda
    #cv_error_list[[k]] <- cv_result$cv_errors
    
    beta_prev[[k]] <- cv_result$best_beta
  }
  
  list(
    beta_list = beta_list,
    lambda_list = lambda_list
    #cv_error_list = cv_error_list
  )
  
}

LPD_B_prediction <- function(X, y, newX){
  K <- length(unique(y))
  rs <- compute_S_and_M(X, y, K)
  result <- run_LPD_B(X, y, K)
  beta_list <- result$beta_list
  
  Ff_k <- sapply(result$beta_list, cbind)
  prod_mu_Ff_k <- t(rs$Mean) %*% Ff_k
  intercept_vec_k <- diag(tcrossprod(prod_mu_Ff_k))  - 2 * log(rs$pi)
  fitted_mat_k <- t( - 2*t(newX %*% Ff_k %*% t(prod_mu_Ff_k)) + intercept_vec_k) 
  predict_label <- apply(fitted_mat_k, 1, which.min) 
  return(predict_label)
}
