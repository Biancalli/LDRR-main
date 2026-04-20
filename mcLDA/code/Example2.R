#Example
rm(list = ls())
set.seed(2024)
source('simulation.R')

# Low rank setting
K = 5
m = 10
p = 100
n = 300
u_A = 1
sigma_alpha = 2
probs <- rep(1 / m, m)

# dense alphas
alphas = matrix(rnorm(m * K, 0, sigma_alpha), m, K) / sqrt(K / 8)
methods <- c('Benchmark','MLDA_RRR','MLDA_RRRidge','MLDA_FDA_PCA','MLDA_FDA_RRR',
             'MLDA_FDA_RRRidge', 'PAMR','PenalizedLDA', 'RDA', 'MSDA')
risk_vec <- Sim_once_K(methods, n, p, alphas, probs, u_A = u_A,rho_z = 0.6)
names(risk_vec) <- c('Benchmark', 'LDRR(RR)','LDRR(RR+L2)','PCLDA', 'LDRR-F(RR)',
                     'LDRR-F(RR+L2)', 'PAMR', 'PenalizedLDA', 'RDA', 'MSDA')
print(risk_vec)
