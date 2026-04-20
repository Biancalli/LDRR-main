
# This Rscript contains R codes for the paper "Trace Ratio Optimization for High-Dimensional Multi-Class Discrimination" by Jeongyoun Ahn, Hee Cheol Chung, and Yongho Jeon.

## 1. functions/SLDTR_Ini.m: The output of this function is the non-sparse version of the solution.

## 2. functions/SLDTR_thresh.m: Soft-thresholding function for sparsity.

## 3. functions/stdize.m: Standardize variables.

SLDTR_Ini <- function(Q, Sw, Sb, alpha, r) {
  # Q: p x (n-1) orthonormal basis of S_t
  # Sw: p x p, pooled within-class covariance
  # Sb: p x p, between-class covariance
  # alpha: Trace regularization parameter
  # r: dimension of the discriminant space
  
  n <- ncol(Q)
  
  # Compute projected matrix
  S <- t(Q) %*% ((1 - alpha) * Sb - alpha * Sw) %*% Q  # n x n
  
  # Eigendecomposition
  eig <- eigen(S, symmetric = TRUE)
  
  # Extract eigenvalues
  L_vals <- eig$values
  L1 <- min(L_vals)
  L2 <- max(L_vals)
  
  # Sort eigenvalues in descending order and select top r eigenvectors
  idx <- order(L_vals, decreasing = TRUE)[1:r]
  C <- eig$vectors[, idx, drop = FALSE]
  
  # Compute initial discriminant subspace
  V_ini <- Q %*% C
  
  return(list(V_ini = V_ini, L1 = L1, L2 = L2))
}

# Apply group-wise soft-thresholding followed by QR decomposition 
# to orthonormalize the resulting subspace
SLDTR_thresh <- function(V_ini, lambda, p, r) {
  # V_ini: initial subspace (p x r)
  # lambda: positive scalar between 0 and 1
  # p: number of features
  # r: desired discriminant dimension
  
  Vnew <- V_ini
  V <- Vnew
  
  # Compute row norms (group-wise L2 norms)
  del <- sqrt(rowSums(V^2))
  
  # Avoid division by zero
  del[del == 0] <- 1e-10
  
  # Compute thresholded values
  scale_factors <- pmax(0, 1 - max(del) * lambda / del)
  Vnew <- V * scale_factors
  
  # QR decomposition with economy size
  qr_result <- qr(Vnew)
  Vnew <- qr.Q(qr_result)
  
  # Adjust dimension if rank is deficient
  if (qr_result$rank < r) {
    Vnew <- matrix(0, nrow = p, ncol = r)
  } else {
    Vnew <- Vnew[, 1:r, drop = FALSE]
  }
  
  return(Vnew)
}

stdize <- function(xx) {
  # xx: n x p matrix
  # Standardize each column: subtract mean and divide by std deviation
  xx <- scale(xx, center = TRUE, scale = TRUE)
  return(xx)
}




sldtr_pred <- function(data_list, test_data_list,irep = 1, imeth = 1,
                       ng_alpha = 10, ng_lambda = 30, ntune = 10, ncores = 5){
  library(parallel)
  library(class)      # for knn
  library(FNN)        # alternative for knn if needed
  library(Matrix)
  library(caret)
  # Xtr : Training data
  # Xtu : Tuning data
  # Xte : Test data
  # Ytr : Training label
  # Ytu : Tuning label
  # Yte : Test label
  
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
    
    clusterExport(cl, varlist = c("SLDTR_Ini", "SLDTR_thresh"))
    
    res <- parLapply(cl, seq_along(gr_alpha), function(ialpha) {
      library(FNN)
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
  best_para <- c(alpha_opt, lambda_opt)
  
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
  return(list(
    pred_te = pred_te,
    testErr = testErr,
    trainErr = trainErr,
    V_est = V_est,
    best_para = best_para  # now a named vector of length 2
  ))
}



