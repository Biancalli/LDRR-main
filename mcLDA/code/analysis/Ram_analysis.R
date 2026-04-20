rm(list = ls())
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1, BLAS_NUM_THREADS = 1, LAPACK_NUM_THREADS = 1)
source('Real_data_analysis.R')
library(caret)
## Ramaswamy.RData
if(T){
  ### A data set consisting of 16,063 gene expression measurements and
  ### 198 samples belonging to 14 distinct cancer subtypes (Ramaswamy et al. 2001).

  load('../Data/Ramaswamy.RData')
  cat('Ramaswamy\n')
  X <- dataset$X
  Y <- dataset$Y
  L <- dataset$L
  n <- dim(X)[1]

  
  
  methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g',
               'MLDA_FDA_rrridge','PAMR', 'PenalizedLDA','RDA',  'SLDTR', 'MSDA')
  nms <- c('LDRR-F(L1+L2)','LDRR-F(L12+L2)',
           'LDRR-F(RR+L2)', 'PAMR','PenalizedLDA', 'RDA',  'SLDTR', 'MSDA')
  
  dataname <- 'Ramaswamy'
  cat(methods, '\n')
  if(T){
    # Set core numbers
    num_cores <- 10
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    niter <- 50
    clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh"))
    iter <- foreach(j = 1:niter, .packages = c('glmnet', 'penalizedLDA', 'pamr', 
                                            'rda', 'MASS','rrpack', 'msda',
                                            'caret', 'parallel'),  .combine = rbind) %dopar% {
      tryCatch({
        set.seed(j)
        train_sample_ind <- samplem(L)
        train_data <- list(Y = Y[train_sample_ind,], X = X[train_sample_ind,], L = L[train_sample_ind])
        test_data <- list(Y = Y[-train_sample_ind,], X = X[-train_sample_ind,], L = L[-train_sample_ind])
        Real_data_analysis(methods, train_data, test_data, K = 14)
      }, error = function(e) {
        # Return or save error information
        return(list(error = e$message, index = j))
      })
    }
    
    stopCluster(cl)
    print(iter) 
    error <- apply(iter, 2, mean)
    sd_mat <- apply(iter, 2, sd)
    names(error) <- nms
    names(sd_mat) <- nms
    print(error)
    print(sd_mat)
    
    result <- list(dataname = dataname, iter = iter, error = error, sd = sd_mat)
    
    #Save data to an RData file
    if(!file.exists('../results/real/results_Ram.RData')){
      results <- list(result)
      save(results, file = '../results/real/results_Ram.RData')
    } else {
      load('../results/real/results_Football.RData')
      results <- append(results, list(result))
      save(results, file = '../results/real/results_Ram.RData')
    }
  
  }
  
  if(F){
    set.seed(123)
    methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g','MLDA_FDA_rrridge','PAMR', 'PenalizedLDA','RDA')
    nms <- c('LDRR-F(L1+L2)','LDRR-F(L12+L2)','LDRR-F(RR+L2)','PenalizedLDA', 'PAMR', 'RDA')
    train_sample_ind <- samplem(L)
    train_data <- list(Y=Y[train_sample_ind,], X=X[train_sample_ind,], L=L[train_sample_ind])
    test_data <- list(Y=Y[-train_sample_ind,], X=X[-train_sample_ind,], L=L[-train_sample_ind])
    risk_vec <- Real_data_analysis(methods, train_data, test_data, K =14)
    names(risk_vec) <- nms
    print(risk_vec)
  }
  
  
}



