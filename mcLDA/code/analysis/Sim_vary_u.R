rm(list = ls())
# Vary u
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1, BLAS_NUM_THREADS = 1, LAPACK_NUM_THREADS = 1)
source('simulation.R')
set.seed(123)
## Initialize
m = 10
n = 300
p = 500
rho = 0.6
### mu
mu <- matrix(0, nrow = p, ncol = m)
sigma_mu = 2
s <- 5
for (l in 1:m) {
  index_row <- 1:s + (l - 1) * s
  mu[index_row, l] <- rnorm(s, 0, sigma_mu)
}
### pi
probs <- rep(1/m, m) # Uniform
#probs <- c(gtools::rdirichlet(1, rep(3,m)))

N_sim = 50

methods <- c("Benchmark","MLDA", 'MLDA_FDA','MLDA_elasticnet',
             'MLDA_FDA_elasticnet','PenalizedLDA','PAMR', 'RDA', 'MSDA', 'SLDTR')
u_grid <- c(0.6, 0.9, 1.2, 1.5, 1.8)
diag_Sigma <- sqrt(runif(p, 1, 3))
Sigma1 <-diag(diag_Sigma) %*% GenCov(p, rho) %*% diag(diag_Sigma)
# Set core numbers
num_cores <- 20
cl <- makeCluster(num_cores)
registerDoParallel(cl)
error <- matrix(NA, length(u_grid), length(methods))
colnames(error) <- methods
rownames(error) <- u_grid
sd_mat <- matrix(NA, length(u_grid), length(methods))


colnames(sd_mat) <- methods

for(i in 1:length(u_grid)){
 
  ### Sigma
  u <- u_grid[i]
  Sigma <-u^2* Sigma1
  clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh"))
  iter <- foreach(j = 1:N_sim, .packages = c('glmnet', 'penalizedLDA', 'pamr', 
                                             'rda', 'MASS', 'msda', 'caret',
                                             'parallel', "geigen", 'CVXR'), .combine = rbind) %dopar% {
    tryCatch({
      set.seed(123+j)
      Sim_once(methods, n, p, mu, probs, Sigma, n_test = 500)
    }, error = function(e) {
      return(rbind('risk' = rep(NA, length(methods))))
    })
  }
  
  print(iter)
  error[i,] <- apply(iter, 2, function(x) mean(x, na.rm =TRUE))
  sd_mat[i,] <-apply(iter, 2, function(x) sd(x, na.rm = TRUE))
  cat("Finished the setting u =", u, "\n")
}

stopCluster(cl)

print(error)
print(sd_mat)

result <- list(error = error, sd_mat = sd_mat, n = n, p = p, m = m, s=s,
               rho = rho, probs = probs, N_sim=N_sim, u=u_grid )
# Save data to an RData file
if (!file.exists("../results/simulation/results_vary_u.RData")) {
  # Create your data
  results <- list(result)
  # Save the data to an RData file
  save(results, file = "../results/simulation/results_vary_u.RData")
} else {
  # If the file exists, load the data from the RData file
  load("../results/simulation/results_vary_u.RData")
  results <- append(results, list(result))
  save(results, file = '../results/simulation/results_vary_u.RData')
}

