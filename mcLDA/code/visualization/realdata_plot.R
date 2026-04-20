#Real Data Visualization
library(ggplot2)
source('Algorithm_LDA.R')
set.seed(123)
load('../Data/Ramaswamy.RData')
X <- dataset$X
Y <- dataset$Y
L <- dataset$L
MLDA_FDA_fitted <- MLDA_FDA(Y, X, pen_type = 'elasticnet', scale = F)
label_vec <- Predict_FDA(MLDA_FDA_fitted, X)
mean(label_vec != L)

Z <-  X %*% MLDA_FDA_fitted$B_star[,1:2] 



Dd <- data.frame(z1  = Z[,1], z2 = Z[,2], group = as.character(L))

fig1 <- ggplot(Dd, aes(x= z1, y = z2, color=group)) +
  geom_point(size=1.5) +  # Increase point size
  labs(x = '1st discriminant vector', y = '2nd discriminant vector', title = 'Ramaswamy') +
  theme(
    panel.background = element_rect(fill="white", color="black"),
    plot.background = element_rect(fill="white"),
    plot.title = element_text(hjust = 0.5, size=16),  # Increase title font size
    axis.title.x = element_text(size=14),  # Increase x-axis label font size
    axis.title.y = element_text(size=14),  # Increase y-axis label font size
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = 'none'
  )

fig1
ggsave("Ramaswamy.png", fig1, device="png", path="../outputs/plot_realdata/", units="in", dpi=300, width = 6, height = 6,  bg = "white")


# SRBCT
load('SRBCT.RData')
X <- dataset$X
Y <- dataset$Y
L <- dataset$L
MLDA_FDA_fitted <- MLDA_FDA(Y, X, pen_type = 'elasticnet', scale = F)
label_vec <- Predict_FDA(MLDA_FDA_fitted, X)
mean(label_vec != L)

Z <-  X %*% MLDA_FDA_fitted$B_star[,1:2] 


B <- MLDA_FDA_fitted$B_star
Dd <- data.frame(z1  = Z[,1], z2 = Z[,2], group = as.character(L))
fig2 <- ggplot(Dd, aes(x= z1, y = z2, color=group)) +
  geom_point(size = 1.5) + 
  labs(x = '1st dscriminant vector', y = '2nd dscriminant vector', title = 'SRBCT') +
  theme(
    panel.background = element_rect(fill="white", color="black"),
    plot.background = element_rect(fill="white"),
    plot.title = element_text(hjust = 0.5, size=16),  # Increase title font size
    axis.title.x = element_text(size=14),  # Increase x-axis label font size
    axis.title.y = element_text(size=14),  # Increase y-axis label font size
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = 'none'
  )

fig2
#ggsave("SRBCT.png", fig2, device="png", path="../outputs/plot_realdata/", units="in", dpi=600, bg = "white",  width = 6, height = 6)

# Lymphoma

load('Lymphoma.RData')
X <- dataset$X
Y <- dataset$Y
L <- dataset$L
MLDA_FDA_fitted <- MLDA_FDA(Y, X, pen_type = 'elasticnet', scale = F)
label_vec <- Predict_FDA(MLDA_FDA_fitted, X)
mean(label_vec != L)

Z <-  X %*% MLDA_FDA_fitted$B_star[,1:2] 



Dd <- data.frame(z1  = Z[,1], z2 = Z[,2], group = as.character(L))

fig3 <- ggplot(Dd, aes(x= z1, y = z2, color=group)) +
  geom_point(size = 1.5) + 
  labs(x = '1st dscriminant vector', y = '2nd dscriminant vector', title = 'Lymphoma') +
  theme(
    panel.background = element_rect(fill="white", color="black"),
    plot.background = element_rect(fill="white"),
    plot.title = element_text(hjust = 0.5, size=16),  # Increase title font size
    axis.title.x = element_text(size=14),  # Increase x-axis label font size
    axis.title.y = element_text(size=14),  # Increase y-axis label font size
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = 'none'
  )

fig3

#ggsave("Lymphoma.png", fig3, device="png", path="plot_realdata/", units="in", dpi=300, width = 6,height = 6,  bg = "white")


# Football
load('Football.RData')
X <- dataset$X
Y <- dataset$Y
L <- dataset$L
MLDA_FDA_fitted <- MLDA_FDA(Y, X, pen_type = 'elasticnet', scale = F)
label_vec <- Predict_FDA(MLDA_FDA_fitted, X)
mean(label_vec != L)

Z <-  X %*% MLDA_FDA_fitted$B_star[,1:2] 



Dd <- data.frame(z1  = Z[,1], z2 = Z[,2], group = as.character(L))
fig4 <- ggplot(Dd, aes(x= z1, y = z2, color=group)) +
  geom_point(size = 1.5) + 
  labs(x = '1st dscriminant vector', y = '2nd dscriminant vector', title = 'Football') +
  theme(
    panel.background = element_rect(fill="white", color="black"),
    plot.background = element_rect(fill="white"),
    plot.title = element_text(hjust = 0.5, size=16),  # Increase title font size
    axis.title.x = element_text(size=14),  # Increase x-axis label font size
    axis.title.y = element_text(size=14),  # Increase y-axis label font size
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = 'none'
  )

fig4
#ggsave("Football.png", fig4, device="png", path="plot_realdata/", units="in", dpi=300, width = 6, height = 6,  bg = "white")
