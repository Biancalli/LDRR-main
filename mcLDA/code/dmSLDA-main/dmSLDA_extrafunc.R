data_preprocess_dmSLDA <- function(data_list){
  X <- data_list$X
  Y <- data_list$Y
  K <- ncol(data_list$Y)
  p <- ncol(X)
  n <- nrow(X)
  
  mu.list <- list()
  U.list <- list()
  Sigma.list <- list()
  data <- list()
  
  mu.m <- t(X) %*% Y / n
  mu.list[[1]] <- mu.m
  U.list[[1]] <- mu.to.U(mu.m)
  data[[1]] <- X
  Sigma.m <- matrix(data = 0, nrow = p, ncol = p)
  for(k in 1:K){
    ind.k <- which(Y[,k] == 1)
    Sigma.m <- Sigma.m + (t(X[ind.k,]) - mu.m[,k]) %*% t(t(X[ind.k,]) - mu.m[,k])
  }
  Sigma.m <- Sigma.m / (n - K)
  Sigma.list[[1]] <- Sigma.m
  
  return(list(Sigma.list, U.list, data))
}

classifier.lda <- function(W.hat, data.train, Y.train, data.test){
  p <- nrow(W.hat)
  K <- ncol(W.hat) + 1
  Y = Y.train
  # abandon some W
  if(sum(abs(W.hat)) > 10 * p){
    return(1)
  }
  
  # W.hat -> W.tilde: delete \zero
  W.tilde <- matrix(rep(0, p * (K - 1)), nrow = p)
  count <- 0
  for(i in 1:(K-1)){
    if(is.equal(W.hat[,i], rep(0, p)) == FALSE){
      count <- count + 1
      W.tilde[,count] <- W.hat[,i]
    }
  }
  W.tilde <- W.tilde[,1:count]
  
  if(count == 0){return(1)}
  
  # LDA rule
  n = nrow(data.train)
  # balanced setting
  data.trans.train = data.train %*% W.tilde
  
  #mu.trans = matrix(rep(0, count * K), nrow = count)
  mu.trans = t(data.trans.train) %*% Y / n
  
  Sigma.trans.train <- matrix(data = 0, nrow = count, ncol = count)
  for(k in 1:K){
    ind.k <- which(Y[,k] == 1)
    Sigma.trans.train <- Sigma.trans.train + (t(data.trans.train[ind.k,]) - mu.trans[,k]) %*% t(t(data.trans.train[ind.k,]) - mu.trans[,k])
  }
  Sigma.trans.train <- Sigma.trans.train / n
  if(det(Sigma.trans.train) == 0){
    return(1)
  }
  
  pi <- colSums(Y) / n
    
  data.trans.test = data.test %*% W.tilde
  
  J <- solve(Sigma.trans.train) %*% mu.trans
  G <-t(diag(t(mu.trans) %*% J) - 2*log(pi)  - 2 * t(data.trans.test %*% J)) 
  predict_label <- apply(G, 1, which.min)
  return(predict_label)
}
