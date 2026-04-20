POIcv <- function(Bn1, An1, Bn2 = NULL, An2 = NULL, k, option = "D", inputstruct = list()) {
  
  # Defaults
  ll <- 11
  maxIterInner <- 1000
  
  # Override defaults if provided
  if (!is.null(inputstruct$nGrid)) {
    ll <- inputstruct$nGrid
  }
  if (!is.null(inputstruct$maxIterInner)) {
    maxIterInner <- inputstruct$maxIterInner
  }
  if (!is.null(inputstruct$lvec)) {
    lvec <- inputstruct$lvec
    ll <- length(lvec)
  }
  
  CVflag <- !is.null(Bn2) && !is.null(An2)
  
  # Translate option names
  option <- switch(option,
                   "POI-L" = "A",
                   "POI-C" = "C",
                   "FastPOI-L" = "Da",
                   "FastPOI-C" = "D",
                   option)
  
  # Construct lvec if not provided
  if (!exists("lvec")) {
    lmax <- switch(option,
                   "A" = POIlim(An1, "A", 1)[1],
                   "C" = POIlim(An1, "C", k)[1],
                   "Da" = POIlim(An1, "Da", k)[1],
                   "D" = POIlim(An1, "D", k)[1])
    
    lvec <- (0.75 ^ ( (ll - 1):0 )) * lmax
  }
  
  CV <- rep(0, ll)
  Vcell <- vector("list", ll)
  
  if (CVflag) {
    # With cross-validation
    
    if (option %in% c("A", "C")) {
      # Warm start
      Q0 <- POI(Bn1, An1, 0, k, option, maxIterInner)$Q
      for (il in 1:ll) {
        Q <- POI(Bn1, An1, lvec[il], k, option, maxIterInner, Q0)$Q
        v <- POIv(Bn1, An1, Q)
        Vcell[[il]] <- v
        if (norm(Q, "F") == 0) {
          CV[il] <- 0
        } else {
          CV[il] <- sum(diag(t(v$U) %*% An2 %*% v$U)) / sum(diag(t(v$U) %*% Bn2 %*% v$U))
        }
        Q0 <- Q
      }
      
    } else {
      # No warm start needed
      for (il in 1:ll) {
        Q <- POI(Bn1, An1, lvec[il], k, option, maxIterInner)$Q
        v <- POIv(Bn1, An1, Q)
        Vcell[[il]] <- v
        if (norm(Q, "F") == 0) {
          CV[il] <- 0
        } else {
          CV[il] <- sum(diag(t(v$U) %*% An2 %*% v$U)) / sum(diag(t(v$U) %*% Bn2 %*% v$U))
        }
      }
    }
    
  } else {
    # No CV, just return Vcell
    
    if (option %in% c("A", "C")) {
      Q0 <- POI(Bn1, An1, 0, k, option, maxIterInner)$Q
      for (il in 1:ll) {
        Q <- POI(Bn1, An1, lvec[il], k, option, maxIterInner, Q0)$Q
        v <- POIv(Bn1, An1, Q)
        Vcell[[il]] <- v
        Q0 <- Q
      }
      
    } else {
      for (il in 1:ll) {
        Q <- POI(Bn1, An1, lvec[il], k, option, maxIterInner)$Q
        v <- POIv(Bn1, An1, Q)
        Vcell[[il]] <- v
      }
    }
  }
  
  # Vonly is only needed if the user asks for it
  Vonly <- lapply(Vcell, function(v) v$Q)
  
  return(list(CV = CV, lvec = lvec, Vcell = Vcell, Vonly = Vonly))
}
