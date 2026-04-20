rm(list = ls())
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1, BLAS_NUM_THREADS = 1, LAPACK_NUM_THREADS = 1)
source('simulation.R')
set.seed(123)
# Simulation: Vary alpha
## Initialize
m = 5
n = 500
rho = 0.6
p = 500
cat('n=',n)
### mu
mu <- matrix(0, nrow = p, ncol = m)
sigma_mu = 2
s <- 5
for (l in 1:m) {
  index_row <- 1:s + (l - 1) * s
  mu[index_row, l] <- rnorm(s, 0, sigma_mu)
}

### Sigma
u <- 1
diag_Sigma <- sqrt(runif(p, 1, 3))
Sigma <- u^2 * diag(diag_Sigma) %*% GenCov(p, rho) %*% diag(diag_Sigma)

N_sim = 50

methods <- c("Benchmark","MLDA", 'MLDA_FDA','MLDA_elasticnet',
             'MLDA_FDA_elasticnet','PenalizedLDA','PAMR', 'RDA', 'MSDA', 'SLDTR')
alpha_grid <- c(0, 0.4, 0.8, 1.2, 1.6)
#alpha_grid <- c(1.2, 1.6)
nu <- runif(m, 0,1)

# Set core numbers
num_cores <- 20
cl <- makeCluster(num_cores)
registerDoParallel(cl)

error <- matrix(NA, length(alpha_grid), length(methods))
colnames(error) <- methods
rownames(error) <- alpha_grid
sd_mat <- matrix(NA, length(alpha_grid), length(methods))
colnames(sd_mat) <- methods
rownames(sd_mat) <- alpha_grid

for (i in 1:length(alpha_grid)) {

  alpha <- alpha_grid[i] 
  probs <- nu^alpha/sum(nu^alpha)
  #probs <- c(gtools::rdirichlet(1, rep(alpha,m)))
  clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh", "POIcv", "POIv", "seig",
                                "POIlim", "POI", "LDA_sig", "LDA_POI"))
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
  cat("Finished the setting alpha =", alpha, "\n")
}

stopCluster(cl)

cat('Error Rate:\n')
print(error)
cat('SD: \n')
print(sd_mat)

result <- list(error = error, sd_mat = sd_mat, n = n, 
               p = p,alpha=alpha_grid, m = m, rho = rho, probs = probs,sigma_mu=sigma_mu, s=s, N_sim=N_sim)
# Save data to an RData file
if (!file.exists("../results/simulation/results_vary_alpha.RData")) {
  # Create your data
  results <- list(result)
  # Save the data to an RData file
  save(results, file = "../results/simulation/results_vary_alpha.RData")
} else {
  # If the file exists, load the data from the RData file
  load("../results/simulation/results_vary_alpha.RData")
  results <- append(results, list(result))
  save(results, file = "../results/simulation/results_vary_alpha.RData")
}



