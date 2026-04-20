# Example

# Simulate data as before
source('LPD_B.R')
set.seed(123)

n_per_class <- 50
K <- 3
d <- 20
n <- n_per_class * K

mu_list <- lapply(1:K, function(k) {
  rnorm(d, mean = (k - 1) * 2)
})

Sigma <- diag(d)
Sigma[lower.tri(Sigma)] <- 0.3
Sigma[upper.tri(Sigma)] <- t(Sigma)[upper.tri(Sigma)]

X <- matrix(0, nrow = n, ncol = d)
y <- rep(1:K, each = n_per_class)

for (k in 1:K) {
  idx <- ((k - 1) * n_per_class + 1):(k * n_per_class)
  X[idx, ] <- MASS::mvrnorm(n_per_class, mu = mu_list[[k]], Sigma = Sigma)
}

X <- scale(X)

# Run LPD-B
result <- run_LPD_B(X, y, K)

# View results
str(result)