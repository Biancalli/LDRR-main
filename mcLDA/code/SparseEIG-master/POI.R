POI <- function(B, A, lambda, r, option = "D", maxIterInner = 100, Q0 = NULL) {
  maxIter <- 100
  optTol <- 1e-9
  cntVEC <- list()
  errorVEC <- c()
  
  p <- nrow(A)
  Bii <- diag(B)
  
  if (length(lambda) == 1) {
    lambda <- rep(lambda, r)
  }
  
  # Handle option names
  option <- switch(option,
                   "POI-L" = "A",
                   "POI-C" = "C",
                   "FastPOI-L" = "Da",
                   "FastPOI-C" = "D",
                   option)
  
  # Shortcut for lambda = 0
  if (option %in% c("A", "C") && norm(lambda, "2") == 0) {
    eigsol <- geigen::geigen(A, B, symmetric = TRUE)
    Q <- eigsol$vectors[, 1:r, drop = FALSE]
    Q <- qr.Q(qr(Q))
    cnt <- 0
    return(list(Q = Q, cnt = cnt, cntVEC = cntVEC))
  }
  
  # Initialization of Q
  if (option %in% c("A", "C")) {
    if (!is.null(Q0)) {
      Qold <- Q0
    } else {
      eigsol <- geigen::geigen(A, B, symmetric = TRUE)
      Q <- eigsol$vectors[, 1:r, drop = FALSE]
      Qold <- qr.Q(qr(Q))
    }
  }
  
  Z <- matrix(0, nrow = p, ncol = r)
  
  ##############################
  # Main loop
  ##############################
  
  if (option == "A") {
    # POI-L
    for (cnt in 1:maxIter) {
      for (j in 1:r) {
        z <- Qold[, j]
        aTq <- A %*% z
        for (cnt2 in 1:maxIterInner) {
          zold <- z
          for (i in 1:p) {
            Si <- aTq[i] - B[i, ] %*% z + Bii[i] * z[i]
            z[i] <- sign(Si) * max(abs(Si) - lambda[j], 0) / Bii[i]
          }
          if (norm(zold - z, "2") < optTol) break
        }
        Z[, j] <- z
        cntVEC[[j]][cnt] <- cnt2
      }
      
      # QR step
      zeroFlag <- colSums(abs(Z)) == 0
      r_zero <- sum(zeroFlag)
      if (r_zero > 0) {
        Qnonzero <- qr.Q(qr(Z[, !zeroFlag, drop = FALSE]))
        Q <- matrix(0, p, r)
        Q[, !zeroFlag] <- Qnonzero
      } else {
        Q <- qr.Q(qr(Z))
      }
      
      errorVEC[cnt] <- norm(Q %*% t(Q) - Qold %*% t(Qold), "F")
      if (errorVEC[cnt] < optTol) break
      Qold <- Q
    }
    
  } else if (option == "C") {
    # POI-C
    for (cnt in 1:maxIter) {
      lambda1 <- lambda[1]
      Z <- Qold
      deltaMat_TR <- A %*% Qold
      
      for (cnt2 in 1:maxIterInner) {
        Zold <- Z
        for (g in 1:p) {
          ag_tr <- deltaMat_TR[g, ] - B[g, ] %*% Z + Bii[g] * Z[g, ]
          norm_ag <- sqrt(sum(ag_tr^2))
          Z[g, ] <- ag_tr * max(1 - lambda1 / norm_ag, 0) / Bii[g]
        }
        if (norm(Zold - Z, "F") < optTol) break
      }
      cntVEC[[cnt]] <- cnt2
      
      zeroFlag <- (colSums(abs(Z)) == 0)
      r_zero <- sum(zeroFlag)
      if (r_zero > 0) {
        Qnonzero <- qr.Q(qr(Z[, !zeroFlag, drop = FALSE]))
        Q <- matrix(0, p, r)
        Q[, !zeroFlag] <- Qnonzero
      } else {
        Q <- qr.Q(qr(Z))
      }
      
      errorVEC[cnt] <- norm(Q %*% t(Q) - Qold %*% t(Qold), "F")
      if (errorVEC[cnt] < optTol) break
      Qold <- Q
    }
    
  } else if (option == "D") {
    # FastPOI-C
    eigsol <- eigen(A, symmetric = TRUE)
    deltaMat_TR <- eigsol$vectors[, 1:r, drop = FALSE]
    lambda1 <- lambda[1]
    Z <- deltaMat_TR
    
    for (cnt2 in 1:maxIterInner) {
      Zold <- Z
      for (g in 1:p) {
        ag_tr <- deltaMat_TR[g, ] - B[g, ] %*% Z + Bii[g] * Z[g, ]
        norm_ag <- sqrt(sum(ag_tr^2))
        Z[g, ] <- ag_tr * max(1 - lambda1 / norm_ag, 0) / Bii[g]
      }
      if (norm(Zold - Z, "F") < optTol) break
    }
    cntVEC <- cnt2
    
    zeroFlag <- (colSums(abs(Z)) == 0)
    r_zero <- sum(zeroFlag)
    if (r_zero > 0) {
      Qnonzero <- qr.Q(qr(Z[, !zeroFlag, drop = FALSE]))
      Q <- matrix(0, p, r)
      Q[, !zeroFlag] <- Qnonzero
    } else {
      Q <- qr.Q(qr(Z))
    }
    cnt <- 1
    
  } else if (option == "Da") {
    # FastPOI-L
    eigsol <- eigen(A, symmetric = TRUE)
    deltaMat_TR <- eigsol$vectors[, 1:r, drop = FALSE]
    
    for (cnt in 1:1) {
      for (j in 1:r) {
        z <- deltaMat_TR[, j]
        aTq <- z
        for (cnt2 in 1:maxIterInner) {
          zold <- z
          for (i in 1:p) {
            Si <- aTq[i] - B[i, ] %*% z + Bii[i] * z[i]
            z[i] <- sign(Si) * max(abs(Si) - lambda[j], 0) / Bii[i]
          }
          if (norm(zold - z, "2") < optTol) break
        }
        Z[, j] <- z
        cntVEC[[j]] <- cnt2
      }
      
      zeroFlag <- colSums(abs(Z)) == 0
      r_zero <- sum(zeroFlag)
      if (r_zero > 0) {
        Qnonzero <- qr.Q(qr(Z[, !zeroFlag, drop = FALSE]))
        Q <- matrix(0, p, r)
        Q[, !zeroFlag] <- Qnonzero
      } else {
        Q <- qr.Q(qr(Z))
      }
    }
  }
  
  return(list(Q = Q, cnt = cnt, cntVEC = cntVEC))
}
