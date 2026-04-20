library(parallel)
library(class)      # for knn
library(FNN)        # alternative for knn if needed
library(Matrix)
library(caret)




sldtr_pred <- function(data_list, test_data_list,irep = 1, imeth = 1,
                       ng_alpha = 10, ng_lambda = 30, ntune = 10, ncores = 5){
  
  # Xtr : Training data
  # Xtu : Tuning data
  # Xte : Test data
  # Ytr : Training label
  # Ytu : Tuning label
  # Yte : Test label
  ntune <- 10

    # Assume structure: x = data, y = labels, nC = number of classes
    x <- data_list$X
    y <- as.vector(data_list$L)
    nC <- length(unique(y))
    r <- nC - 1
    n <- nrow(x)
    p <- ncol(x)
    
    Kfolds <- 3
    
      Xtr <- x
      Ytr <- y
      
      # 3-fold CV index generation for ntune rounds
      ind2 <- matrix(NA, nrow = length(Ytr), ncol = ntune)
      for (itune in 1:ntune) {
        fold_cv <- unlist(createFolds(Ytr, k = 3, list = FALSE))
        ind2[, itune] <- ifelse(fold_cv == 1, 1, 2)
      }
      tuInd <- ind2
    
    logspace <- function(d1, d2, n = 50) 10 ^ seq(d1, d2, length.out = n)
    
    gr_alpha <- seq(1e-3, 1 - 1e-3, length.out = ng_alpha)
    gr_lambda <- logspace(1e-3, 2 - 1e-3, ng_lambda) / 100
    if (imeth == 2) gr_lambda <- 0
    
    
    Xte <- test_data_list$X
    Yte <- test_data_list$L
    
    cl <- makeCluster(ncores)
    clusterSetRNGStream(cl, 123)
    
      r <- max(Ytr) - 1
      pp <- ncol(Xtr)
      ValErr <- matrix(0, ng_alpha, length(gr_lambda))
      TrainErr <- matrix(0, ng_alpha, length(gr_lambda))
      
      for (itune in 1:ntune) {
        xtr <- Xtr[tuInd[, itune] == 2, , drop = FALSE]
        ytr <- Ytr[tuInd[, itune] == 2]
        xvl <- Xtr[tuInd[, itune] == 1, , drop = FALSE]
        yvl <- Ytr[tuInd[, itune] == 1]
        
        dropv <- union(which(apply(xtr, 2, var) == 0), which(apply(xvl, 2, var) == 0))
        if (length(dropv) > 0) {
          xtr <- xtr[, -dropv, drop = FALSE]
          xvl <- xvl[, -dropv, drop = FALSE]
        }
        xtr <- stdize(xtr)
        xvl <- stdize(xvl)
        p <- ncol(xtr)
        
        nC <- max(ytr)
        Q <- svd(t(scale(xtr, center = TRUE, scale = FALSE)))$u
        St <- cov(xtr) * (nrow(xtr) - 1)
        Sw <- matrix(0, p, p)
        for (k in 1:nC) {
          Xk <- xtr[ytr == k, ]
          Sw <- Sw + (nrow(Xk) - 1) * cov(Xk)
        }
        Sb <- St - Sw
        
        clusterExport(cl, varlist = c("Q", "Sw", "Sb", "gr_alpha", "gr_lambda", "r", "p",
                                      "SLDTR_Ini", "SLDTR_thresh", "xtr", "xvl", "ytr", "yvl"))
        
        res <- parLapply(cl, seq_along(gr_alpha), function(ialpha) {
          a <- gr_alpha[ialpha]
          V_ini <- SLDTR_Ini(Q, Sw, Sb, a, r)$V_ini
          lapply(seq_along(gr_lambda), function(ilambda) {
            lambda <- gr_lambda[ilambda]
            V1 <- SLDTR_thresh(V_ini, lambda, p, r)
            if (norm(V1, "F") == 0) return(c(1, 1))
            pred_tr <- knn(train = xtr %*% V1, test = xtr %*% V1, cl = ytr, k = 3)
            pred_val <- knn(train = xtr %*% V1, test = xvl %*% V1, cl = ytr, k = 3)
            c(mean(pred_tr != ytr), mean(pred_val != yvl))
          })
        })
        
        for (ialpha in seq_along(gr_alpha)) {
          for (ilambda in seq_along(gr_lambda)) {
            TrainErr[ialpha, ilambda] <- TrainErr[ialpha, ilambda] + res[[ialpha]][[ilambda]][1]
            ValErr[ialpha, ilambda] <- ValErr[ialpha, ilambda] + res[[ialpha]][[ilambda]][2]
          }
        }
      }
      
      ValErr <- ValErr / ntune
      best_idx <- which(ValErr == min(ValErr), arr.ind = TRUE)
      ialpha_best <- round(median(best_idx[, 1]))
      ilambda_best <- round(median(best_idx[, 2]))
      alpha_opt <- gr_alpha[ialpha_best]
      lambda_opt <- gr_lambda[ilambda_best]
      best_para[[dd]] <- c(alpha_opt, lambda_opt)
      
      # Final fit
      dropv <- union(which(apply(Xtr, 2, var) == 0), which(apply(Xte, 2, var) == 0))
      if (length(dropv) > 0) {
        Xtr <- Xtr[, -dropv, drop = FALSE]
        Xte <- Xte[, -dropv, drop = FALSE]
      }
      Xtr <- stdize(Xtr)
      Xte <- stdize(Xte)
      p <- ncol(Xtr)
      
      Q <- svd(t(scale(Xtr, center = TRUE, scale = FALSE)))$u
      St <- cov(Xtr) * (nrow(Xtr) - 1)
      Sw <- matrix(0, p, p)
      for (k in 1:max(Ytr)) {
        Xk <- Xtr[Ytr == k, ]
        Sw <- Sw + (nrow(Xk) - 1) * cov(Xk)
      }
      Sb <- St - Sw
      
      V_ini <- SLDTR_Ini(Q, Sw, Sb, alpha_opt, r)$V_ini
      V_opt <- SLDTR_thresh(V_ini, lambda_opt, p, r)
      pred_tr <- knn(train = Xtr %*% V_opt, test = Xtr %*% V_opt, cl = Ytr, k = 3)
      pred_te <- knn(train = Xtr %*% V_opt, test = Xte %*% V_opt, cl = Ytr, k = 3)
      
      trainErr <- mean(pred_tr != Ytr)
      testErr <- mean(pred_te != Yte)
      V_est <- V_opt
    
    
    stopCluster(cl)
    return(list(testErr = testErr, trainErr = trainErr, V_est = V_est, best_para = best_para))
    
}
