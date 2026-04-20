# Real data
#rm(list = ls())
#Sys.setenv(OMP_NUM_THREADS = 2, MKL_NUM_THREADS = 2, BLAS_NUM_THREADS = 2, LAPACK_NUM_THREADS = 2)
set.seed(2024)
source('Algorithm_LDA.R')
source('loadpack.R')
library(parallel)
library(foreach)
library(doParallel)
library(sparseLDA)
library(pamr)
library(rda)
library(penalizedLDA)

#library(caret)

Real_data_analysis <- function(methods, train_data, test_data, K = NULL){
  if(is.null(K)) print('K is null')
  risk_vec <- rep(NA, length(methods))
  # Trian
  Y1 <- train_data$Y
  X1 <- train_data$X
  nL <- length(unique(train_data$L))
  # Test
  Y2 <- test_data$Y
  X2 <- test_data$X
  
  for(i in 1:length(methods)){
    method_m <- methods[i]
    
    if(method_m == 'MLDA'){
      cat('MLDA\n')
      MLDA_fitted <- MLDA(Y1, X1, K = NULL,scale = FALSE)
      label_vec <- Predict(MLDA_fitted, X2, scale = FALSE)
      
    }else if(method_m == 'MLDA_glasso'){
      cat('MLDA_glasso\n')
      MLDA_fitted <- MLDA(Y1, X1, K = NULL ,pen_type = 'glasso',scale = FALSE)
      label_vec <- Predict(MLDA_fitted, X2, scale = FALSE)
      
    }else if(method_m == 'MLDA_FDA'){
      cat('MLDA_FDA \n')
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X1, K = NULL)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2)
      
    }else if(method_m == 'MLDA_FDA_glasso'){
      cat('MLDA_FDA_glasso \n')
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X1, K = NULL,pen_type = 'glasso', scale = F)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2, scale = F)
    
    }else if(method_m == 'MLDA_elasticnet'){
      cat('MLDA_elasticnet \n')
      MLDA_fitted <- MLDA(Y1, X1, K = NULL,pen_type = 'elasticnet', scale = F)
      label_vec <- Predict(MLDA_fitted, X2, scale = F)
    
    }else if(method_m == 'MLDA_FDA_elasticnet'){
      cat('MLDA_FDA_elasticnet \n')
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X1, K =NULL, pen_type = 'elasticnet', scale = F)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2, scale = F)      
    
    }else if(method_m == 'MLDA_FDA_elasticnet_g'){
      cat('MLDA_FDA_elasticnet_g \n')
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X1, K =NULL, pen_type = 'elasticnet_g', scale = F)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2, scale = F)  
    
    } else if (method_m == 'MSDA'){
      cat('MSDA \n')
      obj.cv <- cv.msda(x = train_data$X, y = train_data$L)
      lambda.min<-obj.cv$lambda.min
      obj <- msda(x = train_data$X, y = train_data$L, lambda = lambda.min)
      label_vec <- predict(obj,test_data$X)
      
    } else if (method_m == 'dmSLDA'){
      cat('dmSLDA \n')
      data.train.dmSLDA <- data_preprocess_dmSLDA(train_data)
      W.dmSLDA <- dmSLDA(data.train.dmSLDA, K = nL - 1)
      label_vec <- classifier.lda(W.dmSLDA, train_data$X, Y.train = train_data$Y, data.test = X2)
      
    } else if (method_m == 'SLDTR') {
      cat('SLDTR \n')
      label_vec <- sldtr_pred(train_data, test_data, ncores = 2)$pred_te
      
    } else if(method_m == 'RDA'){ # RDA use package rda
      cat('RDA \n')
      
      if(T){
      RDA_fitted <- rda(t(X1), train_data$L)
      cv_RDA <- rda.cv(RDA_fitted, t(X1), train_data$L, nfold = 4)
      index <- which(cv_RDA$cv.err == min(cv_RDA$cv.err), arr.ind = TRUE)
      alpha <- cv_RDA$alpha[index[1,1]]
      delta <- cv_RDA$delta[index[1,2]]   
      label_vec <- predict.rda(RDA_fitted, t(X1), train_data$L,
                               xnew = t(X2), alpha = alpha, delta = delta)
      }

      if(F){
        RDA_fitted <- rda(t(X1), train_data$L)
        index <- which(RDA_fitted$cv.err == min(cv_RDA$cv.err), arr.ind = TRUE)
        alpha <- cv_RDA$alpha[index[1,1]]
        delta <- cv_RDA$delta[index[1,2]]   
        label_vec <- predict.rda(RDA_fitted, t(X1), train_data$L,
                                 xnew = t(X2), alpha = alpha, delta = delta)       
      }
      
    } else if(method_m == 'PAMR'){ # NSC use package pamr
      cat('PAMR \n')
      tmp_train_data <- list(x = t(train_data$X), y = train_data$L)
      res_PAMR <- pamr.train(tmp_train_data)
      cv_PAMR <- pamr.cv(res_PAMR, tmp_train_data)
      label_vec <- pamr.predict(res_PAMR, newx = t(test_data$X),
                                threshold = cv_PAMR$threshold[which.min(cv_PAMR$error)], type = "class")     
      
    } else if(method_m == 'PenalizedLDA'){ #PenLDA use package penalizedLDA
      cat('Penalized \n')
      cv_PenalizedLDA <- PenalizedLDA.cv(train_data$X, train_data$L)
      res_PenalizedLDA <- PenalizedLDA(train_data$X, train_data$L, xte = test_data$X,
                                       lambda = cv_PenalizedLDA$bestlambda, K = cv_PenalizedLDA$bestK)
      #res_PenalizedLDA <- PenalizedLDA(train_data$X, train_data$L, xte = test_data$X,lambda = .5)
      label_vec <- res_PenalizedLDA$ypred[, res_PenalizedLDA$K]
    }else if (method_m == "SLDA") {
      cat('SLDA \n')
      # res_sda <- sda(data_list$X, as.factor(data_list$L), verbose = F)
      # pred_sda <- predict(res_sda, test_data_list$X, verbose = F)
      # label_vec <- pred_sda$class 
      
      X_norm <- normalize(train_data$X)
      colnames(train_data$Y) = 1:ncol(train_data$Y) 
      res_sda <- try(sda(X_norm$Xc, y = train_data$Y), silent = T)
      if (class(res_sda)[1] == "try-error")
        label_vec <- rep(0, n_test)
      else {
        label_vec <- predict(res_sda, normalizetest(test_data$X, X_norm))$class
      }
      
    }else if(method_m == 'MLDA_rrridge'){
      print('MLDA_RRRidge')
      MLDA_RRRidge_fitted <- MLDA(train_data$Y, train_data$X, K = K,
                                  pen_type = 'rrridge')
      label_vec <- Predict(MLDA_RRRidge_fitted, test_data$X)
    
    }else if(method_m == 'MLDA_FDA_rrridge'){
      print('MLDA_FDA_RRRidge')
      MLDA_RRRidge_fitted <- MLDA_FDA(train_data$Y, train_data$X, K = K,
                                      pen_type = 'rrridge')
      label_vec <- Predict_FDA(MLDA_RRRidge_fitted, test_data$X)
    
    }else if(method_m == 'MLDA_FDA_PCA'){
      print('MLDA_FDA_PCA')
      MLDA_FDA_fitted <- MLDA_FDA(train_data$Y, X1, K = K)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2)
    
    }else if(method_m == 'MLDA_FDA_RRR'){
      print('MLDA_FDA_RRR')
      MLDA_FDA_RRR_fitted <- MLDA_FDA(Y1, X1, K = K, pen_type = 'reduced_rank')
      label_vec <- Predict_FDA(MLDA_FDA_RRR_fitted, X2)
   
    }else{
      stop('Invalid method name. \n')
    }
    
    risk_vec[i] <- mean(label_vec != test_data$L)
  }
  
  names(risk_vec) <- methods
  rbind('risk' = risk_vec)
  
  return(risk_vec)
}

Re_PCA_k <- function(X, K){
  s <- svd(X)
  D <- diag(s$d)
  #Xk <- s$u[,1:K] %*% D[1:K, 1:K] %*% t(s$v[,1:K])
  Xk <- X %*% s$v[,1:K]
  return(Xk)
}

Ymatrix <- function(L) { # Turn Y_vec into Y_matrix
  m <- length(unique(L))
  n <- length(L)
  Y <- matrix(0, nrow = n, ncol = m)
  for (i in 1:m) 
    Y[L == i, i] <- 1
  return(Y = Y)
}

samplem <- function(L, p = 0.75){
  nL <- length(unique(L))
  ind <- NULL
  for (l in 1:nL) {
    index_set <- which(L == l)
    ind <- c(ind, sample(index_set, size = 0.75*length(index_set)))
  }
  
  return(ind)
}


