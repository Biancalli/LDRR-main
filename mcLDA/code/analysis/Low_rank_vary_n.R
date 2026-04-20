## Vary n
rm(list = ls())
set.seed(123)
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 2, BLAS_NUM_THREADS = 2, LAPACK_NUM_THREADS = 2)
source('simulation.R')
K = 3
m = 10
p = 100 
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

if(T){
  N_sim = 50
  n_grid <- c(300, 500, 700, 900, 1100)
  # Set core numbers
  num_cores <- 20
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  error <- matrix(NA, length(n_grid), length(methods))
  colnames(error) <- methods
  rownames(error) <- n_grid
  sd_mat <- matrix(NA, length(n_grid), length(methods))
  colnames(sd_mat) <- methods
  rownames(sd_mat) <- n_grid
  
  for (i in 1:length(n_grid)) {
    
    n <- n_grid[i]
    
    clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh", "POIcv", "POIv", "seig",
                                  "POIlim", "POI", "LDA_sig", "LDA_POI"))
    iter <- foreach(j = 1:N_sim, .packages = c('glmnet', 'penalizedLDA', 
                                               'pamr', 'rda', 'MASS', 'msda',
                                               'caret', 'parallel', "geigen"),
                    .combine = rbind) %dopar% {
      tryCatch({
        set.seed(123+j)
        Sim_once_K(methods, n, p, alphas, probs, u_A = u_A, rho_z=0.6, n_test = 500)
      }, error = function(e) {
        #return(list(error = e$message, index = j))
        return(rbind('risk' = rep(NA, length(methods))))
      } )
      
    }
    print(iter)
    error[i,] <- apply(iter, 2, function(x) mean(x, na.rm =TRUE))
    sd_mat[i,] <-apply(iter, 2, function(x) sd(x, na.rm = TRUE))
    cat("Finished the setting n =", n, "\n")
  }
  
  stopCluster(cl)
  
  colnames(error) <- nms
  colnames(sd_mat) <- nms
  print(error)
  print(sd_mat)
}


if(F){ #Under low-rank structure of conditional mean
  # Save data to an RData file
  if (!file.exists("../results/simulation/results_lr_vary_n1.RData")) {
    # Create your data
    results <- list(list(error = error, sd_mat = sd_mat, n = n_grid, p=p, m = m, K=K
    , probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
    # Save the data to an RData file
    save(results, file = "../results/simulation/results_lr_vary_n1.RData")
  } else {
    # If the file exists, load the data from the RData file
    load("../results/simulation/results_lr_vary_n1.RData")
    results <- append(results, 
                      list(list(error = error, sd_mat = sd_mat, n = n_grid, p = p, K=K,
                                m = m, probs = probs, 
                                sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
    save(results, file = '../results/simulation/results_lr_vary_n1.RData')
  }
}

if(T){# Low rank setting 2
  # Save data to an RData file
  if (!file.exists("results_lr_vary_n2.RData")) {
    # Create your data
    results <- list(list(error = error, sd_mat = sd_mat, n = n_grid, p=p, m = m, K=K
    , probs = probs,sigma_alpha=sigma_alpha, N_sim=N_sim))
    # Save the data to an RData file
    save(results, file = "../results/simulation/results_lr_vary_n2.RData")
  } else {
    # If the file exists, load the data from the RData file
    load("results_lr_vary_n2.RData")
    results <- append(results, 
                      list(list(error = error, sd_mat = sd_mat, n = n_grid, p = p, K=K,
                                m = m, probs = probs, 
                                sigma_alpha=sigma_alpha, N_sim=N_sim ) ))
    save(results, file = '../results/simulation/results_lr_vary_n2.RData')
  }
}

