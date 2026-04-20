rm(list = ls())
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1, BLAS_NUM_THREADS = 1, LAPACK_NUM_THREADS = 1)
set.seed(123)
source('simulation.R')
# Simulation: Vary n
## Initialize
m = 5
p = 500
rho = 0.6

### Sigma
diag_Sigma <- sqrt(runif(p, 1, 3))
#diag_Sigma <- rep(1,p)
#Sigma <- diag(diag_Sigma) %*% GenCov(p, rho) %*% diag(diag_Sigma)
u <- 1
Sigma <- u^2 * diag(diag_Sigma) %*% GenCov(p, rho) %*% diag(diag_Sigma)

### mu
mu <- matrix(0, nrow = p, ncol = m)
sigma_mu = 2
s <- 5
for(l in 1:m){
  index_row <- 1:s + (l - 1) * s
  mu[index_row, l] <- rnorm(s, 0, sigma_mu)
}

#for(l in 1:(m/2)){
#  index_row <- 1:s + (l - 1) * s
#  mu[index_row, l] <- rnorm(s, 0, sigma_mu)
#  mu[index_row, (m/2+l)] <- -mu[index_row, l]
#}

probs <- rep(1/m, m) # Uniform
#probs <- c(gtools::rdirichlet(1, rep(2,m)))

n_grid = c(100, 300, 500, 700, 900)

N_sim = 50


methods <- c("Benchmark","MLDA", 'MLDA_FDA','MLDA_elasticnet',
             'MLDA_FDA_elasticnet','PenalizedLDA','PAMR', 'RDA', 'MSDA', 'SLDTR')

error <- matrix(NA, length(n_grid), length(methods))
colnames(error) <- methods
rownames(error) <- n_grid

sd_mat <- matrix(NA, length(n_grid), length(methods))
colnames(sd_mat) <- methods
rownames(sd_mat) <- n_grid


# Set core numbers
num_cores <- 20
cl <- makeCluster(num_cores)
registerDoParallel(cl)

for (i in 1:length(n_grid)) {
  
  n <- n_grid[i]
  clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh", "POIcv", "POIv", "seig",
                                "POIlim", "POI", "LDA_sig", "LDA_POI"))
  iter <- foreach(j = 1:N_sim, .packages = c('glmnet', 'penalizedLDA', 'pamr', 
                                             'rda', 'MASS', 'msda',
                                             'caret', 'parallel', "geigen", 'CVXR'), .combine = rbind) %dopar% {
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
  cat("Finished the setting n =", n, "\n")
}

stopCluster(cl)

cat('Error Rate:\n')
print(error)
cat('SD: \n')
print(sd_mat)

# Save data to an RData file
result <- list(error = error, sd_mat = sd_mat, n = n_grid, p = p, m = m, 
               rho = rho, u=u, probs = probs,sigma_mu = sigma_mu, s = s, N_sim = N_sim)
if (!file.exists("../results/simulation/results_vary_n.RData")) {
  # Create your data
  results <- list(result)
  # Save the data to an RData file
  save(results, file = "../results/simulation/results_vary_n.RData")
} else {
  # If the file exists, load the data from the RData file
  load("../results/simulation/results_vary_n.RData")
  results <- append(results, list(result ))
  save(results, file = '../results/simulation/results_vary_n.RData')
}




