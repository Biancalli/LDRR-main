rm(list = ls())
Sys.setenv(OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 2, BLAS_NUM_THREADS = 2, LAPACK_NUM_THREADS = 2)
source('Real_data_analysis.R')
# Analysis Brain_A
set.seed(2024)
if(T){
  # load data set
  dataname <- 'Gravier'
  load('../Data/Brain_A.RData')
  X <- dataset$X
  Y <- dataset$Y
  L <- dataset$L

  methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g',
               'MLDA_FDA_rrridge','PAMR', 'PenalizedLDA','RDA',  'SLDTR', 'MSDA')
  nms <- c('LDRR-F(L1+L2)','LDRR-F(L12+L2)',
           'LDRR-F(RR+L2)', 'PAMR','PenalizedLDA', 'RDA',  'SLDTR', 'MSDA')
  print(methods)
  n <- length(L)
  if(T){
    # Set core numbers
    num_cores <- 20
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    niter <- 60
    cat('iteration time:', niter, '\n')
    clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh"))
    iter <- foreach(j = 1:niter, .packages = c('glmnet', 'penalizedLDA', 'pamr',
                                               'rda', 'MASS', 'rrpack', 'msda',
                                               'caret', 'parallel'),  .combine = rbind) %dopar% {
      tryCatch({
        set.seed(j)
        #train_sample_ind <- createDataPartition(y = L, p = 0.75, list = FALSE, times = 1)
        train_sample_ind <- samplem(L)
        #train_sample_ind <- sample(1:n, size = 0.75*n)
        train_data <- list(Y = Y[train_sample_ind,], X = X[train_sample_ind,], L = L[train_sample_ind])
        test_data <- list(Y = Y[-train_sample_ind,], X = X[-train_sample_ind,], L = L[-train_sample_ind])
        Real_data_analysis(methods, train_data, test_data, K = 4)
      }, error = function(e) {
        # Return or save error information
        return(rbind('risk' = rep(NA, length(methods))))
        #return(list(error = e$message, index = j))
      })
    }
    stopCluster(cl)
    print(iter)
    save(iter, file = 'iter_brainA_msda.RData')
    error <- apply(iter, 2, function(x) mean(x, na.rm =TRUE))
    sd_mat <-apply(iter, 2, function(x) sd(x, na.rm = TRUE))
    #names(error) <- nms
    #names(sd_mat) <- nms
    print(error)
    print(sd_mat)
    
    result <- list(dataname = dataname, iter = iter, error = error, sd = sd_mat)
    
    #Save data to an RData file
    if(!file.exists('../results/real/results_Brain_A.RData')){
      results <- list(result)
      save(results, file = '../results/real/results_Brain_A.RData')
    } else {
      load('../results/real/results_Gravier.RData')
      results <- append(results, list(result))
      save(results, file = '../results/real/results_Brain_A.RData')
    }
  }
  
  if(F){
    set.seed(123 + 1)
    #methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g','MLDA_FDA_rrridge','PAMR', 'PenalizedLDA','RDA')
    #nms <- c('LDRR-F(L1+L2)','LDRR-F(L12+L2)','LDRR-F(RR+L2)','PenalizedLDA', 'PAMR', 'RDA')
    methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g','RDA', 'MSDA','SLDTR')
    methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g', 'MSDA','SLDTR')
    methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g','SLDTR')
    n <- length(L)
    #train_sample_ind <- sample(1:n,size=3/4*n)
    train_sample_ind <- samplem(L)
    train_data <- list(Y=Y[train_sample_ind,], X=X[train_sample_ind,], L=L[train_sample_ind])
    test_data <- list(Y=Y[-train_sample_ind,], X=X[-train_sample_ind,], L=L[-train_sample_ind])
    risk_vec <- Real_data_analysis(methods, train_data, test_data, K = 3)
    #names(risk_vec) <- nms
    print(risk_vec)
  }
}
