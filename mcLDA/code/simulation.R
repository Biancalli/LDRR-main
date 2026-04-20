source('Algorithm_LDA.R')
source('GenData.R')
source('benchmark_pred.R')
source('loadpack.R')
library(sparseLDA)
library(pamr)
library(rda)
library(penalizedLDA)
library(parallel)
library(foreach)
library(doParallel)
library(msda)


##################################################################
# The nearest shrunken centroids (NSC; Tibshirani et al. 2002, 2003) method was performed
# using the R package pamr, and the shrunken centroids regularized discriminant analysis
# (RDA; Guo et al. 2007) method was performed using the rda R package.
##################################################################

Sim_once <- function(methods, n, p, mu, probs, Sigma, n_test = 200){
  Sigma1 <- Sigma + mu %*% diag(probs) %*% t(mu)
  B <- solve(Sigma1) %*% mu %*% diag(probs)
  
  data_list <- Data_gen_multi(n, p, mu, probs, Sigma)
  test_data_list <- Data_gen_multi(n_test, p, mu, probs, Sigma)
  risk_vec <- rep(NA, length(methods))
  # Trian
  Y1 <- data_list$Y
  X1 <- data_list$X
  # Test
  Y2 <- test_data_list$Y
  X2 <- test_data_list$X
  
  for(i in 1:length(methods)){
    method_m <- methods[i]
    print(method_m)
    if(method_m == 'MLDA'){
      MLDA_fitted <- MLDA(Y1, X1)
      label_vec <- Predict(MLDA_fitted, X2)
      
    } else if(method_m == 'MLDA_glasso'){
      MLDA_fitted <- MLDA(Y1, X1, pen_type='glasso')
      label_vec <- Predict(MLDA_fitted, X2)
      
    } else if(method_m == 'MLDA_FDA'){
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X1)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2)
      
    } else if(method_m == 'Benchmark'){
      label_vec <- pred_ben1(X2, mu, probs, Sigma)
      
    } else if(method_m == 'MLDA_elasticnet'){
      MLDA_fitted <- MLDA(Y1, X1, pen_type = 'elasticnet')
      label_vec <- Predict(MLDA_fitted, X2)
      
    } else if(method_m == 'MLDA_FDA_elasticnet'){
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X1, pen_type = 'elasticnet')
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2)
      
    } else if(method_m == 'RDA'){ 
      # RDA use package rda
      RDA_fitted <- rda(t(X1), data_list$L)
      cv_RDA <- rda.cv(RDA_fitted, t(X1), data_list$L)
      index <- which(cv_RDA$cv.err == min(cv_RDA$cv.err), arr.ind = TRUE)
      alpha <- cv_RDA$alpha[index[1,1]]
      delta <- cv_RDA$delta[index[1,2]]
      label_vec <- predict.rda(RDA_fitted, t(X1), data_list$L,
                               xnew = t(X2), alpha = alpha, delta = delta)
      
    } else if (method_m == 'MSDA'){
      obj.cv <- cv.msda(x = data_list$X, y = data_list$L)
      lambda.min<-obj.cv$lambda.min
      obj <- msda(x = data_list$X, y = data_list$L, lambda = lambda.min)
      label_vec <- predict(obj,test_data_list$X)
      
    } else if (method_m == 'dmSLDA'){
      L <- ncol(mu)
      data.train.dmSLDA <- data_preprocess_dmSLDA(data_list)
      W.dmSLDA <- dmSLDA(data.train.dmSLDA, K = L - 1)
      label_vec <- classifier.lda(W.dmSLDA, data_list$X, Y.train = data_list$Y, data.test = X2)
      
    } else if (method_m == 'SLDTR') {
      label_vec <- sldtr_pred(data_list, test_data_list)$pred_te
    }else if(method_m == 'PAMR'){ 
      # NSC use package pamr
      tmp_data_list <- list(x = t(data_list$X), y = data_list$L)
      res_PAMR <- pamr.train(tmp_data_list)
      cv_PAMR <- pamr.cv(res_PAMR, tmp_data_list)
      label_vec <- pamr.predict(res_PAMR, newx = t(test_data_list$X),
                                threshold = cv_PAMR$threshold[which.min(cv_PAMR$error)], type = "class")     
      
    } else if(method_m == 'PenalizedLDA'){
      #PenLDA use package penalizedLDA
      cv_PenalizedLDA <- PenalizedLDA.cv(data_list$X, data_list$L)
      res_PenalizedLDA <- PenalizedLDA(data_list$X, data_list$L, xte = test_data_list$X,
                                       lambda = cv_PenalizedLDA$bestlambda, K = cv_PenalizedLDA$bestK)
      label_vec <- res_PenalizedLDA$ypred[, res_PenalizedLDA$K]
    
    } else if (method_m == "SLDA") {
      # res_sda <- sda(data_list$X, as.factor(data_list$L), verbose = F)
      # pred_sda <- predict(res_sda, test_data_list$X, verbose = F)
      # label_vec <- pred_sda$class 
      
      X_norm <- normalize(data_list$X)
      colnames(data_list$Y) = 1:ncol(data_list$Y) 
      res_sda <- try(sda(X_norm$Xc, y = data_list$Y), silent = T)
      if (class(res_sda)[1] == "try-error")
        label_vec <- rep(0, n_test)
      else {
        label_vec <- predict(res_sda, normalizetest(test_data_list$X, X_norm))$class
      }
   
    } else if (method_m == 'FastPOI-C'){
      rs <- LDA_sig(X1, Y1)
      Sig_B = rs$Sig_B
      Sig_w = rs$Sig_w
      result <- seig(X1, Y1, A = Sig_B, B = Sig_w, k = ncol(Y1)-1, option = "D")
      Ff <- result$q
      label_vec <- LDA_POI(X = X2, rs, Ff)
      
    } else if (method_m == 'FastPOI-L'){
      rs <- LDA_sig(X1, Y1)
      Sig_B = rs$Sig_B
      Sig_w = rs$Sig_w
      result <- seig(X1, Y1, A = Sig_B, B = Sig_w, k = ncol(Y1)-1, option = "Da")
      Ff <- result$q
      label_vec <- LDA_POI(X = X2, rs, Ff)
    } else if (method_m == 'LPD-B') {
      print('LPD-B')
      label_vec <- LPD_B_prediction(X1, y = data_list$L, newX = X2)
    }else {
      stop('Invalid method name. \n')
    }
    
    risk_vec[i] <- mean(label_vec != test_data_list$L)
  }
  
  names(risk_vec) <- methods
  rbind('risk' = risk_vec)
  return(risk_vec)
}

Sim_once_K <- function(methods, n, p, alphas, probs, rho_z=0.6, u_A = 1,
                       pen_type = 'reduced_rank',rho_e=0.2,n_test = 200){
  
  ## Generate Simulation data
  K <- dim(alphas)[2] # alpha: m*K
  # Genarate A
  sigma_A <- 1
  A <- GenA(p, K, sigma_A) # A: p*K
  # Perform SVD decomposition
  svd_result <- svd(A)
  # Extract matrix U and ensure its columns are orthogonal
  A <- u_A * svd_result$u
  # Ensure t(A) * A = I
  
  mu <- A %*% t(alphas) # alphas : m*K

  ## For low rank setting, please manually change the setting generation of within-class covariance
  if(F){ 
    ## Low rank setting 1
    ## Under low-rank structure of conditional means
    Sigma <- GenCov(p, rho_z)
  }
  
  if(T){
    ## Low rank setting 2
    ## Under latent models
    rho_e = 0.2 
    Sigma_z <- GenCov(K, rho_z)
    diag_Sigma_E <- sqrt(runif(p, 0, 1))
    Sigma_E <- diag(diag_Sigma_E) %*% GenCov(p, rho_e) %*% diag(diag_Sigma_E) 
    #diag(Sigma_E) <- 1
    Sigma <- A %*% Sigma_z %*% t(A) + Sigma_E  # Sigma_z: K*K, Sigma: p*p
    
  }

  
  Sigma1 <- Sigma + mu %*% diag(probs) %*% t(mu)
  B <- solve(Sigma1) %*% mu %*% diag(probs)

  data_list <- Data_gen_multi(n, p, mu, probs, Sigma)
  test_data_list <- Data_gen_multi(n_test, p, mu, probs, Sigma)
  
  risk_vec <- rep(NA, length(methods))
  
  # Train : turn into K dim
  Y1 <- data_list$Y
  X1 <- data_list$X 
  #X11k <- Re_PCA_k(X1, K)
  
  # Test
  Y2 <- test_data_list$Y
  X2 <- test_data_list$X
  #X21k <- Re_PCA_k(X2, K)
  
  for(i in 1:length(methods)){
      method_m <- methods[i]
    
    if (method_m == 'MLDA') {
      print('MLDA')
      MLDA_fitted <- MLDA(Y1, X1)
      label_vec <- Predict(MLDA_fitted, X2)
      
    } else if (method_m == 'MLDA_glasso') {
      print('MLDA_glasso')
      MLDA_fitted <- MLDA(Y1, X1, pen_type = 'glasso')
      label_vec <- Predict(MLDA_fitted, X2)
      
    } else if (method_m == 'MLDA_FDA') {
      print('MLDA_FDA')
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X1)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X2)
      
    } else if (method_m == 'Benchmark'){
      print('Benchmark')
      
      #label_vec <- pred_ben(X2, mu, probs, Sigma)
      fit <- MLDA_FDA_ben(Y1, X1, B)
      label_vec <- Predict_FDA(fit, X2)
      
    } else if (method_m == 'RDA') { 
      # RDA use package rda
      print('RDA')
      RDA_fitted <- rda(t(X1), data_list$L)
      cv_RDA <- rda.cv(RDA_fitted, t(X1), data_list$L)
      index <- which(cv_RDA$cv.err == min(cv_RDA$cv.err), arr.ind = TRUE)
      alpha <- cv_RDA$alpha[index[1,1]]
      delta <- cv_RDA$delta[index[1,2]]
      label_vec <- predict.rda(RDA_fitted, t(X1), data_list$L,
                               xnew = t(X2), alpha = alpha, delta = delta)
      
    } else if (method_m == 'PAMR') { 
      # NSC use package pamr
      print('PAMR')
      tmp_data_list <- list(x = t(X1), y = data_list$L)
      res_PAMR <- pamr.train(tmp_data_list)
      cv_PAMR <- pamr.cv(res_PAMR, tmp_data_list)
      label_vec <- pamr.predict(res_PAMR, newx = t(X2),
                                threshold = cv_PAMR$threshold[which.min(cv_PAMR$error)], type = "class")     
      
    } else if (method_m == 'MSDA'){
      obj.cv <- cv.msda(x = data_list$X, y = data_list$L)
      lambda.min<-obj.cv$lambda.min
      obj <- msda(x = data_list$X, y = data_list$L, lambda = lambda.min)
      label_vec <- predict(obj,test_data_list$X)
      
    } else if (method_m == 'dmSLDA'){
      L <- ncol(mu)
      data.train.dmSLDA <- data_preprocess_dmSLDA(data_list)
      W.dmSLDA <- dmSLDA(data.train.dmSLDA, K = L - 1)
      label_vec <- classifier.lda(W.dmSLDA, data_list$X, Y.train = data_list$Y, data.test = X2)
      
    } else if (method_m == 'SLDTR') {
      label_vec <- sldtr_pred(data_list, test_data_list)$pred_te
      
    } else if(method_m == 'PAMR'){ 
      # NSC use package pamr
      tmp_data_list <- list(x = t(data_list$X), y = data_list$L)
      res_PAMR <- pamr.train(tmp_data_list)
      cv_PAMR <- pamr.cv(res_PAMR, tmp_data_list)
      label_vec <- pamr.predict(res_PAMR, newx = t(test_data_list$X),
                                threshold = cv_PAMR$threshold[which.min(cv_PAMR$error)], type = "class")     
      
    } else if (method_m == 'PenalizedLDA') {
      #PenLDA use package penalizedLDA
      print('PenalizedLDA')
      cv_PenalizedLDA <- PenalizedLDA.cv(X1, data_list$L)
      res_PenalizedLDA <- PenalizedLDA(X1, data_list$L, xte = X2,
                                       lambda = cv_PenalizedLDA$bestlambda, K = cv_PenalizedLDA$bestK)
      label_vec <- res_PenalizedLDA$ypred[, res_PenalizedLDA$K]
    
    } else if (method_m == "SLDA") {
      
      # res_sda <- sda(data_list$X, as.factor(data_list$L), verbose = F)
      # pred_sda <- predict(res_sda, test_data_list$X, verbose = F)
      # label_vec <- pred_sda$class 
      
      X_norm <- normalize(X1)
      colnames(data_list$Y) = 1:ncol(data_list$Y) 
      res_sda <- try(sda(X_norm$Xc, y = data_list$Y), silent = T)
      if (class(res_sda)[1] == "try-error")
        label_vec <- rep(0, n_test)
      else {
        label_vec <- predict(res_sda, normalizetest(X2, X_norm))$class
      }
      
    } else if(method_m == 'MLDA_RRR') {
      print('MLDA_RRR')
      MLDA_RRR_fitted <- MLDA(Y1, X1,K=K, pen_type = 'reduced_rank')
      label_vec <- Predict(MLDA_RRR_fitted, X2)
    
    } else if(method_m == 'MLDA_FDA_RRR') {
      print('MLDA_FDA_RRR')
      MLDA_FDA_RRR_fitted <- MLDA_FDA(Y1, X1,K=K, pen_type = 'reduced_rank')
      label_vec <- Predict_FDA(MLDA_FDA_RRR_fitted, X2)
   
    } else if(method_m == 'MLDA_FDA_PCA') {
      print('MLDA_FDA_PCA')
      X11k <- Re_PCA_k(X1, K)
      X21k <- Re_PCA_k(X2, K)
      Xb <- rbind(X1, X2)
      Xbk <- Re_PCA_k(Xb, K)
      x11index <- c(1:nrow(X1))
      X11k <- Xbk[x11index,]
      X21k <- Xbk[-x11index,]
      MLDA_FDA_fitted <- MLDA_FDA(Y1, X11k)
      label_vec <- Predict_FDA(MLDA_FDA_fitted, X21k)
      
    } else if (method_m == 'MLDA_RRRidge') {
      print('MLDA_RRRidge')
      MLDA_RRRidge_fitted <- MLDA(Y1, X1, K=K, pen_type = 'rrridge')
      label_vec <- Predict(MLDA_RRRidge_fitted, X2)
      
    } else if (method_m == 'MLDA_FDA_RRRidge') {
      print('MLDA_FDA_RRRidge')
      MLDA_FDA_RRRidge_fitted <- MLDA_FDA(Y1, X1, K=K, pen_type = 'rrridge')
      label_vec <- Predict_FDA(MLDA_FDA_RRRidge_fitted, X2)
      
    } else if (method_m == 'FastPOI-C'){
      rs <- LDA_sig(X1, Y1)
      Sig_B = rs$Sig_B
      Sig_w = rs$Sig_w
      result <- seig(X1, Y1, A = Sig_B, B = Sig_w, k = ncol(Y1)-1, option = "D")
      Ff <- result$q
      label_vec <- LDA_POI(X = X2, rs, Ff)
      
    } else if (method_m == 'FastPOI-L'){
      rs <- LDA_sig(X1, Y1)
      Sig_B = rs$Sig_B
      Sig_w = rs$Sig_w
      result <- seig(X1, Y1, A = Sig_B, B = Sig_w, k = ncol(Y1)-1, option = "Da")
      Ff <- result$q
      label_vec <- LDA_POI(X = X2, rs, Ff)
    }  else {
      stop('Invalid method name. \n')
    }
    
    risk_vec[i] <- mean(label_vec != test_data_list$L)
  }
  
  names(risk_vec) <- methods
  rbind('risk' = risk_vec)
  
  return(risk_vec)
}


Re_PCA_k <- function(X, K){
  # PCA
  s <- svd(X)
  D <- diag(s$d)
  Xk <- X %*% s$v[,1:K]
  return(Xk)
}

