## Vary p
rm(list = ls())
set.seed(123)
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 2, BLAS_NUM_THREADS = 2, LAPACK_NUM_THREADS = 2)
source('simulation.R')

K = 3
m = 10
n = 1000
#u_A = 1 # Low rank setting 1
u_A = 2 # Low rank setting 2
#rho <- 0.6
#diag_Sigma <- sqrt(runif(K, 1, 3))
#Sigma_z <- diag(diag_Sigma) %*% GenCov(K, rho) %*% diag(diag_Sigma) 

sigma_alpha = 2

probs <- rep(1 / m, m)
#probs <- rdirichlet(1, rep(2,m))

# dense alphas
alphas = matrix(rnorm(m * K, 0, sigma_alpha), m, K) / sqrt(K / 8)


methods <- c('Benchmark','MLDA_FDA_PCA','MLDA_FDA_RRR', 'MLDA_FDA_RRRidge', 'PAMR','PenalizedLDA', 'RDA','MSDA', 'SLDTR')
nms <- c('Benchmark', 'PCLDA', 'LDRR-F(RR)', 'LDRR-F(RR+L2)', 'PAMR', 'PenalizedLDA', 'RDA', 'MSDA', 'SLDTR')

nms <- methods
if(T){
  N_sim = 50
  p_grid <- c(100, 200, 300, 400, 500)
  # Set core numbers
  num_cores <- 20
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  error <- matrix(NA, length(p_grid), length(methods))
  colnames(error) <- methods
  rownames(error) <- p_grid
  sd_mat <- matrix(NA, length(p_grid), length(methods))
  colnames(sd_mat) <- methods
  rownames(sd_mat) <- p_grid
  
  for (i in 1:length(p_grid)) {
    
    p <- p_grid[i]
    clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh", "POIcv", "POIv", "seig",
                                  "POIlim", "POI", "LDA_sig", "LDA_POI"))
    iter <- foreach(j = 1:N_sim, .packages = c('glmnet',
                                               'penalizedLDA', 'pamr', 'rda',
                                               'MASS','rrpack', 'msda', 'caret',
                                               'parallel', "geigen"), .combine = rbind) %dopar% {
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
    cat("Finished the setting p =", p, "\n")
  }
  
  stopCluster(cl)
  
  colnames(error) <- nms
  colnames(sd_mat) <- nms
  print(error)
  print(sd_mat)
}

if(F){# low-rank structure of conditional mean
    # Save data to an RData file
  if (!file.exists("../results/simulation/results_lr_vary_p1.RData")) {
    # Create your data
    results <- list(list(error = error, sd_mat = sd_mat, n = n, eta=u_A, p = p_grid, m = m, K=K
    , probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
    # Save the data to an RData file
    save(results, file = "../results/simulation/results_lr_vary_p1.RData")
  } else {
    # If the file exists, load the data from the RData file
    load("../results/simulation/results_lr_vary_p1.RData")
    results <- append(results, 
                      list(list(error = error, sd_mat = sd_mat, n = n, eta = u_A, p = p_grid, K=K,
                                m = m, probs = probs, 
                                sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
    save(results, file = '../results/simulation/results_lr_vary_p1.RData')
  }
}

if(T){# latent models
    # Save data to an RData file
  if (!file.exists("../results/simulation/results_lr_vary_p2.RData")) {
    # Create your data
    results <- list(list(error = error, sd_mat = sd_mat, n = n, eta = u_A, p = p_grid, m = m, K=K, eta = u_A
    , probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
    # Save the data to an RData file
    save(results, file = "../results/simulation/results_lr_vary_p2.RData")
  } else {
    # If the file exists, load the data from the RData file
    load("../results/simulation/results_lr_vary_p2.RData")
    results <- append(results, 
                      list(list(error = error, sd_mat = sd_mat, n = n, eta = u_A, p = p_grid, K=K, eta = u_A,
                                m = m, probs = probs, 
                                sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
    save(results, file = '../results/simulation/results_lr_vary_p2.RData')
  }
}
