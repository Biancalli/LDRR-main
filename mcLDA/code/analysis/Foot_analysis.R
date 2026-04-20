source('Real_data_analysis.R')
## Football
if(T){
  load('../Data/Football.RData')
  #load('Football_nation.RData')
  print('Analyze Football Data')
  
  
  X <- dataset$X
  Y <- dataset$Y
  L <- dataset$L
  
  methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g',
               'MLDA_FDA_rrridge','PAMR', 'PenalizedLDA','RDA',  'SLDTR', 'MSDA')
  nms <- c('LDRR-F(L1+L2)','LDRR-F(L12+L2)',
           'LDRR-F(RR+L2)', 'PAMR','PenalizedLDA', 'RDA',  'SLDTR', 'MSDA')
  
  dataname <- 'Football'
  n <- length(L)
  if(T){
    # Set core numbers
    num_cores <- 50
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh"))
    iter <- foreach(j = 1:50, .packages = c('glmnet', 'penalizedLDA', 'pamr', 
                                            'rda', 'MASS','rrpack', 'msda',
                                            'caret', 'parallel'),  .combine = rbind) %dopar% {
      
      tryCatch({
        set.seed(123+j)
        #train_sample_ind <- sample(1:n,size=3/4 * n)
        train_sample_ind <- samplem(L)
        train_data <- list(Y=Y[train_sample_ind,], X=X[train_sample_ind,], L=L[train_sample_ind])
        test_data <- list(Y=Y[-train_sample_ind,], X=X[-train_sample_ind,], L=L[-train_sample_ind])
        
        Real_data_analysis(methods, train_data, test_data, K = 3)
      }, error = function(e) {
        # Return or save error information
        return(rbind('risk' = rep(NA, length(methods))))
        #return(list(error = e$message, index = j))
      })
    }
    stopCluster(cl)
    print(iter)
    error <- apply(iter, 2, function(x) mean(x, na.rm =TRUE))
    sd_mat <-apply(iter, 2, function(x) sd(x, na.rm = TRUE))
    print(error)
    print(sd_mat)
    
    result <- list(dataname = dataname, iter = iter, error = error, sd = sd_mat)
    
    #Save data to an RData file
    if(!file.exists('../results/real/results_Football.RData')){
      results <- list(result)
      save(results, file = '../results/real/results_Football.RData')
    } else {
      load('../results/real/results_Football.RData')
      results <- append(results, list(result))
      save(results, file = '../results/real/results_Football.RData')
    }

  }
  
  
  if(T){
    set.seed(123)
    methods <- c('MLDA_FDA_elasticnet','MLDA_FDA_elasticnet_g','MLDA_FDA_rrridge','PAMR', 'PenalizedLDA','RDA')
    nms <- c('LDRR-F(L1+L2)','LDRR-F(L12+L2)','LDRR-F(RR+L2)','PenalizedLDA', 'PAMR', 'RDA')
    methods <- 'MSDA'
    dataname <- 'Football'
    n <- length(L)
    train_sample_ind <- sample(1:n,size=3/4*n)
    train_data <- list(Y = Y[train_sample_ind,], X=X[train_sample_ind,], L=L[train_sample_ind])
    test_data <- list(Y = Y[-train_sample_ind,], X=X[-train_sample_ind,], L=L[-train_sample_ind])
    risk_vec <- Real_data_analysis(methods, train_data, test_data, K = 3)
    names(risk_vec) <- nms
    print(risk_vec)
  }
}