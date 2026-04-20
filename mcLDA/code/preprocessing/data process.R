# Data process
Ymatrix <- function(L) { # Turn Y_vec into Y_matrix
  m <- length(unique(L))
  n <- length(L)
  Y <- matrix(0, nrow = n, ncol = m)
  for (i in 1:m) 
    Y[L == i, i] <- 1
  return(Y = Y)
}

#######################################
### We preserved the processed data in the 'data' subfolder.

### training data
load("./preprocessing/Ramaswamy.RData")
Y1 <- Ymatrix(Ramaswamy$Train$y)
Y2 <- Ymatrix(Ramaswamy$Test$y)
Y <- rbind(Y1,Y2)
X <- rbind(Ramaswamy$Train$x, Ramaswamy$Test$x)
L <- c(Ramaswamy$Train$y, Ramaswamy$Test$y)
dataset <- list(X=X, Y=Y, L=L)
#save(dataset, file = '../Data/Ramaswamy.RData')

#SRBCT

# load plsgenomics library
library(plsgenomics)
#load data set
data(SRBCT)
X <- SRBCT$X
L <- SRBCT$Y
Y <- Ymatrix(L)
dataset <- list(X =X, Y=Y, L=L)
#save(dataset, file = '../Data/SRBCT.RData')

# Lymphoma
library(spls)
data(lymphoma)
X <- lymphoma$x
L <- lymphoma$y + 1
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
#save(dataset, file = '../Data/Lymphoma.RData')

# Football 
library(readr)
Football_Stats <- read_delim("./preprocessing/2022-2023 Football Player Stats.csv", 
                                               delim = ";", escape_double = FALSE, trim_ws = TRUE)

X <- as.matrix(Football_Stats[,-c(1:6)])
L <- as.numeric(as.factor(Football_Stats$Pos))
Y <- Ymatrix(L)
dataset <- list(X = X,  Y = Y, L = L)
#save(dataset, file = '../Data/Football.RData')



library(readr)
gravier_data <- read_csv("preprocessing/gravier_data.csv")
gravier_data <- as.matrix(gravier_data)

gravier_label <- as.vector(read_csv("preprocessing/gravier_label.csv"))
L <- gravier_label$x + 1
X <- gravier_data
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
save(dataset, file = '../Data/Gravier.RData')


sorlie_data <- read_csv("preprocessing/sorlie_data.csv")
sorlie_data <- as.matrix(sorlie_data)

sorlie_label <- as.vector(read_csv("preprocessing/sorlie_label.csv"))
L <- sorlie_label$x + 1
X <- sorlie_data
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
save(dataset, file = '../Data/Sorlie.RData')



su_data <- read_csv("preprocessing/su_data.csv")
su_data <- as.matrix(su_data)

su_label <- as.vector(read_csv("preprocessing/su_label.csv"))
L <- su_label$x + 1
X <- su_data
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
save(dataset, file = '../Data/Su.RData')


brain_A_data <- read_csv("preprocessing/brain_A_data.csv")
brain_A_data <- as.matrix(brain_A_data)

brain_A_label <- as.vector(read_csv("preprocessing/brain_A_label.csv"))
L <- brain_A_label$x + 1
X <- brain_A_data
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
save(dataset, file = '../Data/Brain_A.RData')



brain_C_data <- read_csv("preprocessing/Brain_C_data.csv")
brain_C_data <- as.matrix(brain_C_data)

brain_C_label <- as.vector(read_csv("preprocessing/Brain_C_label.csv"))
L <- brain_C_label$x + 1
X <- brain_C_data
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
save(dataset, file = '../Data/Brain_C.RData')



Colon_data <- read_csv("preprocessing/Colon_data.csv")
Colon_data <- as.matrix(Colon_data)

Colon_label <- as.vector(read_csv("preprocessing/Colon_label.csv"))
L <- Colon_label$x 
X <- Colon_data
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
save(dataset, file = '../Data/Colon.RData')



christensen_data <- read_csv("preprocessing/christensen_data.csv")
christensen_data <- as.matrix(christensen_data)

christensen_label <- as.vector(read_csv("preprocessing/christensen_label.csv"))
L <- christensen_label$x + 1
X <- christensen_data
Y <- Ymatrix(L)
dataset <- list(X = X, Y = Y, L = L)
save(dataset, file = '../Data/Christensen.RData')
