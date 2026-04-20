
seig <- function(X, Y, A, B = NULL, k = 1, sp = 0.5, option = "POI-C", abssp = FALSE) {
  # A, B: symmetric non-negative definite matrices
  # k: number of eigenvectors
  # sp: scaled sparsity parameter
  # option: POI algorithm type
  # abssp: if TRUE, interpret sp as absolute lambda (for debugging)
  
  # Set default B if missing
  if (is.null(B)) {
    B <- diag(nrow(A))
  } else {
    rB <- Matrix::rankMatrix(B)[1]
    p <- nrow(B)
    if (rB < p) {
      eps <- log(p) / rB
      eps2 <- min(diag(B))
      if (eps2 > 0) {
        eps <- min(eps, eps2)
      }
      B <- B + eps * diag(p)
    }
  }
  
  # Compute lambda
  lambda_max <- POIlim(A, option, k)
  lambda <- lambda_max * sp
  if (abssp) {
    lambda <- sp
  }
  
  n <- nrow(X)
  ind <- sample(1:2, size = n, replace = TRUE, prob = c(0.7, 0.3))
  Xn1 = X[ind==1,]
  Yn1 = Y[ind==1,]
  Xn2 = X[ind==2,]
  Yn2 = Y[ind==2,]
  rs1 <- LDA_sig(Xn1, Yn1)
  An1 = rs1$Sig_B
  Bn1 = rs1$Sig_w
  rs2 <- LDA_sig(Xn2, Yn2)
  An2 = rs2$Sig_B
  Bn2 = rs2$Sig_w
  cvrs <- POIcv(Bn1, An1, Bn2 = Bn2, An2 = An2, k, option = option)
  ind.best.lam = which.max(cvrs$CV)
  lambda = cvrs$lvec[ind.best.lam]
  
  # Run POI to get initial subspace Q
  maxIterInner <- 500
  Q <- POI(B, A, lambda, k, option, maxIterInner)$Q
  
  # Refine solution with POIv
  gepsolutions <- POIv(B, A, Q)
  v <- gepsolutions$U
  d <- gepsolutions$Lambda
  q <- gepsolutions$Q
  
  return(list(v = v, d = d, lambda = lambda, q = q))
}

LDA_sig <- function(X, Y){
  # Setup
  L <- ncol(Y)
  p <- ncol(X)
  n <- nrow(X)
  
  # Total covariance 
  Sig_T <- cov(X) * (n - 1) / n
  
  # Class means
  M <- t(X) %*% Y / matrix(rep(colSums(Y), each = p), nrow = p)
  
  # Within-class covariance
  Sig_W <- matrix(0, nrow = p, ncol = p)
  for (ll in 1:L) {
    ind.ll <- which(Y[, ll] == 1)
    X_ll <- X[ind.ll, , drop = FALSE]
    n_ll <- length(ind.ll)
    
    diff <- t(t(X_ll) - M[, ll])
    
    Sig_W <- Sig_W + (t(diff) %*% diff) / n   # ML style
  }
  
  # Between-class covariance (direct formula)
  Sigma_B <- matrix(0, nrow = p, ncol = p)
  mu <- colMeans(X)
  M <- matrix(0, nrow = p, ncol = L)
  for (ll in 1:L) {
    ind.ll <- which(Y[, ll] == 1)
    X_k <- X[ind.ll, , drop = FALSE]
    n_k <- nrow(X_k)
    mu_k <- colMeans(X_k)
    M[,ll] <- mu_k
    diff <- matrix(mu_k - mu, ncol = 1)
    Sigma_B <- Sigma_B + (n_k / n) * (diff %*% t(diff))
  }
  
  # Between-class covariance via indirect method
  Sig_B <- Sig_T - Sig_W
  
  # Check
  cat("||Sigma_B||_F = ", norm(Sigma_B, "F"), "\n")
  cat("||Sig_B||_F   = ", norm(Sig_B, "F"), "\n")
  cat("||Difference||_F = ", norm(Sigma_B - Sig_B, "F"), "\n")
  
  pi_hat = colMeans(Y)
  
  list(Sig = Sig_T, Sig_w = Sig_W, Sig_B = Sigma_B, pi = pi_hat, mu = M)
}

LDA_POI <- function(X, rs, Ff, k = NULL){
  
  if (is.null(k)){
    k <- ncol(Ff)
    # the total # of discriminant directions
  }else if(k > ncol(Ff)){
    k <- ncol(Ff)
    cat('The total # of discriminant directions',k, '\n')
  }
  
  
  Ff_k <- Ff[,1:k, drop = F]
  prod_mu_Ff_k <- t(rs$mu) %*% Ff_k
  intercept_vec_k <- diag(tcrossprod(prod_mu_Ff_k))  - 2 * log(rs$pi)
  fitted_mat_k <- t( - 2*t(X %*% Ff_k %*% t(prod_mu_Ff_k)) + intercept_vec_k) 
  predict_label <- apply(fitted_mat_k, 1, which.min) 
  return(predict_label)
}

#A <- matrix(rnorm(100), 10, 10)
#A <- A %*% t(A)  # Make A symmetric PSD
#B <- diag(10)

#result <- seig(A, B, k = 2)
#v <- result$v
#d <- result$d
#lambda <- result$lambda
#q <- result$q