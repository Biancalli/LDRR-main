#Example
rm(list = ls())
set.seed(123+1)
source('simulation.R')

# Sparse setting
m = 5
p = 500
rho = 0.6
n = 300
diag_Sigma <- sqrt(runif(p, 1, 3))
u <- 1
Sigma <- u^2 * diag(diag_Sigma) %*% GenCov(p, rho) %*% diag(diag_Sigma)
mu <- matrix(0, nrow = p, ncol = m)
sigma_mu = 2
s <- 5
for(l in 1:m){
  index_row <- 1:s + (l - 1) * s
  mu[index_row, l] <- rnorm(s, 0, sigma_mu)
}

probs <- rep(1/m, m) # Uniform

methods <- c("Benchmark","MLDA",'MLDA_elasticnet',"MLDA_FDA",
             "MLDA_FDA_elasticnet",'PenalizedLDA','PAMR', 'RDA','MSDA',
             'dmSLDA','SLDTR')
methods <- c("Benchmark","MLDA",'MLDA_elasticnet',"MLDA_FDA",
             "MLDA_FDA_elasticnet",'PenalizedLDA','PAMR', 'RDA','MSDA',
             'SLDTR')
methods <- 'LPD-B'
risk_vec <- Sim_once(methods, n, p, mu, probs, Sigma, n_test = 500)
print(risk_vec)