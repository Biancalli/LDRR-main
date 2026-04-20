POIv <- function(B, A, Q) {
  
  k <- ncol(Q)
  
  # Handle case where Q is not full rank
  zeroFlag <- (colSums(abs(Q)) == 0)
  r_zero <- sum(zeroFlag)
  
  if (r_zero == k) {
    # Q is zero matrix → trivial output
    GEPsolutions <- list(
      U = Q,
      Lambda = matrix(0, k, k),
      Q = Q,
      LambdaA = matrix(0, k, k),
      Lambdastar = matrix(0, k, k)
    )
    return(GEPsolutions)
    
  } else if (r_zero > 0) {
    Q <- Q[, !zeroFlag, drop = FALSE]
    k <- ncol(Q)
  }
  
  # Small GEP in subspace
  Aproj <- t(Q) %*% A %*% Q
  Bproj <- t(Q) %*% B %*% Q
  
  eigsol <- geigen::geigen(Aproj, Bproj, symmetric = TRUE)
  Tmat <- eigsol$vectors
  Lambda_mat <- diag(eigsol$values, nrow = length(eigsol$values))
  
  # Full-space eigenvectors
  U <- Q %*% Tmat
  
  # Order by descending eigenvalue
  ll <- diag(Lambda_mat)
  order_idx <- order(ll, decreasing = TRUE)
  U <- U[, order_idx, drop = FALSE]
  Lambda_diag <- diag(sort(ll, decreasing = TRUE), nrow = length(ll))
  
  # Regression-based LambdaA
  alpha <- A %*% U
  beta <- B %*% U
  LambdaA <- matrix(0, ncol = k, nrow = k)
  for (i in 1:k) {
    LambdaA[i, i] <- as.numeric(t(beta[, i]) %*% alpha[, i]) / as.numeric(t(beta[, i]) %*% beta[, i])
  }
  
  # QR of U → Lambdastar
  qrU <- qr(U)
  QQ <- qr.Q(qrU)
  RR <- qr.R(qrU)
  Lambdastar <- RR %*% Lambda_diag %*% solve(RR)
  
  # Output
  GEPsolutions <- list(
    U = U,
    Lambda = Lambda_diag,
    LambdaA = LambdaA,
    Q = QQ,
    Lambdastar = Lambdastar
  )
  
  return(GEPsolutions)
}
