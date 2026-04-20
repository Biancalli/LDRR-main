POIlim <- function(A, option = "C", k = 1) {
  
  # Translate option names
  option <- switch(option,
                   "POI-L" = "A",
                   "POI-C" = "C",
                   "FastPOI-L" = "Da",
                   "FastPOI-C" = "D",
                   option)
  
  if (option %in% c("A", "C")) {
    # Options A/C → cumulative sum of sorted squared absolute entries
    AnsortedSq <- sort(abs(A), decreasing = TRUE)^2
    AnsortedSqcumsum <- cumsum(AnsortedSq)
    
    lmaxCvec <- numeric(k)
    for (kk in 1:k) {
      lmaxCvec[kk] <- max(sqrt(AnsortedSqcumsum[kk:length(AnsortedSqcumsum)]))
    }
    
  } else {
    # Options Da / D → eigenvectors
    eigsol <- eigen(A, symmetric = TRUE)
    deltaMat_TR <- eigsol$vectors[, 1:k, drop = FALSE]
    
    if (option == "Da") {
      lmaxCvec <- max(abs(deltaMat_TR))
    } else if (option == "D") {
      lmaxCvec <- max(sqrt(rowSums(deltaMat_TR^2)))
    }
  }
  
  # Final output depending on option
  if (option == "C") {
    lmax <- lmaxCvec[k]
  } else {
    lmax <- lmaxCvec[1]
  }
  
  return(lmax)
}
