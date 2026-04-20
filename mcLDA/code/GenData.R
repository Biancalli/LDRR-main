####### Data Generating mechanism #########


GenCov <- function(K, rho) {
  simC <- diag(rep(1, K))
  for (i in 1:(K-1)) {
    for (j in (i+1):K) {
      #simC[i, j] <- simC[j, i] <- (-1)^{i+j} * rho^{abs(i-j)}
      simC[i, j] <- simC[j,i] <- rho^{abs(i-j)}
      
    }
  }
  return(simC)
}

GenA <- function(p, K, sigma_A) {
  matrix(rnorm(p * K, 0, sigma_A), p, K)
}


GenY <- function(n, probs) {
  m <- length(probs)
  L <- sample(1:m, size = n, replace = T, prob = probs)
  Y <- matrix(0, nrow = n, ncol = m)
  for (i in 1:m) 
    Y[L == i, i] <- 1
  return(list(Y = Y, L = L))
}


Data_gen_multi <- function(n, p, mu, probs, Sigma) {
   
  m <- length(probs)
  data_Y <- GenY(n, probs)
  Y <- data_Y$Y

  X <- MASS::mvrnorm(n, rep(0, p), Sigma)
  X <- X  + Y %*% t(mu)


  return(list(Y = Y, X = X, L = data_Y$L))
}








