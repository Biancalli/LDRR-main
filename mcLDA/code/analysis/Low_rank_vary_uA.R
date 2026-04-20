## Vary eta
rm(list = ls())
set.seed(123)
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 2, BLAS_NUM_THREADS = 2, LAPACK_NUM_THREADS = 2)
source('simulation.R')


n = 500
p = 100
m = 10
K = 3

#uA_grid <- c(0.3, 0.6, 0.9, 1.2, 1.5) # Low rank setting 1
uA_grid <- c( 0.5,1,2, 4,6) #Low rank setting 2

#rho <- 0.6
#diag_Sigma <- sqrt(runif(K, 1, 3))
#Sigma_z <- diag(diag_Sigma) %*% GenCov(K, rho) %*% diag(diag_Sigma) 

sigma_alpha = 2

probs <- rep(1 / m, m)
#probs <- rdirichlet(1, rep(2,m))

# dense alphas
alphas = matrix(rnorm(m * K, 0, sigma_alpha), m, K) / sqrt(K / 8)


methods <- c('Benchmark','MLDA_FDA_RRR', 'MLDA_FDA_RRRidge', 'PAMR','PenalizedLDA', 'RDA', 'MSDA')
nms <- c('Benchmark', 'LDRR-F(RR)', 'LDRR-F(RR+L2)', 'PAMR', 'PenalizedLDA', 'RDA', 'MSDA')
# methods <- c('Benchmark','MLDA_FDA_PCA','MLDA_FDA_RRR', 'MLDA_FDA_RRRidge', 'PAMR','PenalizedLDA', 'RDA')
# nms <- c('Benchmark', 'PCLDA', LDRR-F(RR)', 'LDRR-F(RR+L2)', 'PAMR', 'PenalizedLDA', 'RDA')
methods <- c('Benchmark','MLDA_FDA_PCA','MLDA_FDA_RRR', 'MLDA_FDA_RRRidge', 'PAMR','PenalizedLDA', 'RDA','MSDA', 'SLDTR')
nms <- c('Benchmark', 'PCLDA', 'LDRR-F(RR)', 'LDRR-F(RR+L2)', 'PAMR', 'PenalizedLDA', 'RDA', 'MSDA', 'SLDTR')

if(T){
  N_sim = 50
  num_cores <- 20
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  error <- matrix(NA, length(uA_grid), length(methods))
  colnames(error) <- methods
  rownames(error) <- uA_grid
  sd_mat <- matrix(NA, length(uA_grid), length(methods))
  colnames(sd_mat) <- methods
  rownames(sd_mat) <- uA_grid
  
  for (i in 1:length(uA_grid)) {
    
    u_A <- uA_grid[i]
    cat('uA:', u_A)
    
    clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh", "POIcv", "POIv", "seig",
                                  "POIlim", "POI", "LDA_sig", "LDA_POI"))
    iter <- foreach(j = 1:N_sim, .packages = c('glmnet', 'penalizedLDA', 'pamr',
                                               'rda', 'MASS', 'rrpack', 'msda',
                                               'caret', 'parallel', "geigen"), .combine = rbind) %dopar% {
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
    cat("Finished the setting u_A =", u_A, "\n")
  }
  
  stopCluster(cl)
  
  colnames(error) <- nms
  colnames(sd_mat) <- nms
  print(error)
  print(sd_mat)
}

if(F){
    # Save data to an RData file
  if (!file.exists("../results/simulation/results_lr_vary_uA1.RData")) {
  # Create your data
  results <- list(list(error = error, sd_mat = sd_mat, n = n, p = p, m = m, K=K, uA = uA_grid, probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
  # Save the data to an RData file
  save(results, file = "../results/simulation/results_lr_vary_uA1.RData")
  } else {
  # If the file exists, load the data from the RData file
  load("../results/simulation/results_lr_vary_uA1.RData")
  results <- append(results, 
                    list(list(error = error, sd_mat = sd_mat, n = n, p = p, K=K, uA = uA_grid,
                              m = m, probs = probs, 
                              sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
  save(results, file = '../results/simulation/results_lr_vary_uA1.RData')
  }
}

if(T){
    # Save data to an RData file
  if (!file.exists("../results/simulation/results_lr_vary_uA2.RData")) {
  # Create your data
  results <- list(list(error = error, sd_mat = sd_mat, n = n, p = p, m = m, K=K, uA = uA_grid, probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
  # Save the data to an RData file
  save(results, file = "../results/simulation/results_lr_vary_uA2.RData")
  } else {
  # If the file exists, load the data from the RData file
  load("../results/simulation/results_lr_vary_uA2.RData")
  results <- append(results, 
                    list(list(error = error, sd_mat = sd_mat, n = n, p = p, K=K, uA = uA_grid,
                              m = m, probs = probs, 
                              sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
  save(results, file = '../results/simulation/results_lr_vary_uA2.RData')
  }
}