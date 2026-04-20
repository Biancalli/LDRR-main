## Vary L
rm(list = ls())
set.seed(123)
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 2, BLAS_NUM_THREADS = 2, LAPACK_NUM_THREADS = 2)
source('simulation.R')

K = 3
n = 1000
p = 100 
#u_A = 1 # Low rank setting 1
u_A = 2 # Low rank setting 2

#rho <- 0.6
#diag_Sigma <- sqrt(runif(K, 1, 3))
#Sigma_z <- diag(diag_Sigma) %*% GenCov(K, rho) %*% diag(diag_Sigma) 

sigma_alpha = 2


methods <- c('Benchmark','MLDA_FDA_PCA','MLDA_FDA_RRR', 'MLDA_FDA_RRRidge', 'PAMR','PenalizedLDA', 'RDA','MSDA', 'SLDTR')
nms <- c('Benchmark', 'PCLDA', 'LDRR-F(RR)', 'LDRR-F(RR+L2)', 'PAMR', 'PenalizedLDA', 'RDA', 'MSDA', 'SLDTR')

N_sim = 50
L_grid <- c(5, 15, 25, 35, 45)
# Set core numbers
num_cores <- 20
cl <- makeCluster(num_cores)
registerDoParallel(cl)
error <- matrix(NA, length(L_grid), length(methods))
colnames(error) <- methods
rownames(error) <- L_grid
sd_mat <- matrix(NA, length(L_grid), length(methods))
colnames(sd_mat) <- methods
rownames(sd_mat) <- L_grid

for (i in 1:length(L_grid)) {
  
  L <- L_grid[i]
  probs <- rep(1 / L, L)
  alphas = matrix(rnorm(L * K, 0, sigma_alpha), L, K) / sqrt(K / 8)
  
  clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh", "POIcv", "POIv", "seig",
                                "POIlim", "POI", "LDA_sig", "LDA_POI"))
  iter <- foreach(j = 1:N_sim, .packages = c('glmnet', 'penalizedLDA',
                                             'pamr', 'rda', 'MASS','rrpack',
                                             'msda', 'caret', 'parallel', "geigen"), .combine = rbind) %dopar% {
    tryCatch({
      set.seed(123+j)
      Sim_once_K(methods, n, p, alphas, probs, u_A = u_A, rho_z = 0.6, n_test = 500)
    }, error = function(e) {
      # Return error information
      return(rbind('risk' = rep(NA, length(methods))))
    })
    
    
                                             }
  print(iter)
  error[i,] <- apply(iter, 2, function(x) mean(x, na.rm =TRUE))
  sd_mat[i,] <-apply(iter, 2, function(x) sd(x, na.rm = TRUE))
  cat("Finished the setting L =", L, "\n")
}

stopCluster(cl)

colnames(error) <- nms
colnames(sd_mat) <- nms
print(error)
print(sd_mat)


if(F){ #Under low-rank structure of conditional mean
  # Save data to an RData file
  if (!file.exists("../results/simulation/results_lr_vary_L1.RData")) {
    # Create your data
    results <- list(list(error = error, sd_mat = sd_mat, n = n, p=p, L = L_grid, K=K
    , probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
    # Save the data to an RData file
    save(results, file = "../results/simulation/results_lr_vary_L1.RData")
  } else {
    # If the file exists, load the data from the RData file
    load("../results/simulation/results_lr_vary_L1.RData")
    results <- append(results, 
                      list(list(error = error, sd_mat = sd_mat, n = n, p = p, K=K,
                                L = L_grid, probs = probs, 
                                sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
    save(results, file = '../results/simulation/results_lr_vary_L1.RData')
  }
}

if(T){
  # Save data to an RData file
  if (!file.exists("../results/simulation/results_lr_vary_L2.RData")) {
    # Create your data
    results <- list(list(error = error, sd_mat = sd_mat, n = n, p=p, L = L_grid, K=K
    , probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
    # Save the data to an RData file
    save(results, file = "../results/simulation/results_lr_vary_L2.RData")
  } else {
    # If the file exists, load the data from the RData file
    load("../results/simulation/results_lr_vary_L2.RData")
    results <- append(results, 
                      list(list(error = error, sd_mat = sd_mat, n = n, p = p, K=K,
                                L = L_grid, probs = probs, 
                                sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
    save(results, file = '../results/simulation/results_lr_vary_L2.RData')
  }
}

