library(plsgenomics)
data(Colon)

library("sda")
data(singh2002)
write.csv(singh2002, file = "~/Desktop/Xin/singh2002.csv", row.names = FALSE)

a = read.csv("~/Desktop/Xin/singh2002.csv")
data <- a[1:102,1:6033]
write.csv(data, file = "~/Desktop/Xin/singh2002_data.csv", row.names = FALSE)
label = a[1:102,6034]
# Create a zero vector with the same length as label
label_0_1 <- integer(length(label))

# Loop through each element of label
for (i in seq_along(label)) {
  if (label[i] == "healthy") {
    label_0_1[i] = 0
  } else {
    label_0_1[i] = 1
  }
}
write.csv(label_0_1, "~/Desktop/Xin/singh2002_label.csv", row.names = FALSE)

data(SRBCT)
write.csv(SRBCT$X, "~/Desktop/Xin/SRBCT_data.csv", row.names= FALSE)
write.csv(SRBCT$Y, "~/Desktop/Xin/SRBCT_label.csv", row.names= FALSE)

b = read.csv("~/Desktop/Xin/SRBCT_data.csv")


# Gordon
load("/Users/zhushangkai/Desktop/Xin/gordon.RData")
write.csv(gordon$x, "~/Desktop/Xin/lung_data.csv", row.names= FALSE)

lung_label <- integer(length(gordon$y))
for (i in seq_along(gordon$y)) {
  if (gordon$y[i] == "mesothelioma") {
    lung_label[i] = 0
  } else {
    lung_label[i] = 1
  }
}
write.csv(lung_label, "~/Desktop/Xin/lung_label.csv", row.names= FALSE)

# West
View(west)
write.csv(west$x, "~/Desktop/Xin/west_data.csv", row.names = FALSE)

# Brain C pomeroy
View(pomeroy$x)
write.csv(pomeroy$x, "~/Desktop/Xin/Brain_C_data.csv", row.names = FALSE)
brain_c_label <- integer(length(pomeroy$y))
for (i in seq_along(pomeroy$y)) {
  if (pomeroy$y[i] == "died") {
    brain_c_label[i] = 0
  } else {
    brain_c_label[i] = 1
  }
}
write.csv(brain_c_label, "~/Desktop/Xin/Brain_C_label.csv", row.names = FALSE)

# Colon
write.csv(Colon$X, "~/Desktop/Xin/Colon_data.csv", row.names = FALSE)

write.csv(Colon$Y, "~/Desktop/Xin/Colon_label.csv", row.names = FALSE)



write.csv(brain.x, "~/Desktop/Xin/real_data/brain_A_data.csv", row.names = FALSE)
write.csv(brain.y, "~/Desktop/Xin/real_data/brain_A_label.csv", row.names = FALSE)


write.csv(lymphoma.x, "~/Desktop/Xin/real_data/lymphoma_data.csv", row.names = FALSE)
write.csv(lymphoma.y, "~/Desktop/Xin/real_data/lymphoma_label.csv", row.names = FALSE)

library("HCmodelSets")
data(LymphomaData)
x <- t(patient.data$x)
y <- patient.data$time


# yeoh
install.packages("remotes")
remotes::install_github("ramhiser/datamicroarray")
data('yeoh', package = 'datamicroarray')
write.csv(yeoh$x, "~/Desktop/Xin/real_data/yeoh_data.csv", row.names = FALSE)
yeoh_y_int <- as.integer(yeoh$y) - 1


write.csv(yeoh_y_int, "~/Desktop/Xin/real_data/yeoh_label.csv", row.names = FALSE)

data('sorlie', package = 'datamicroarray')
write.csv(sorlie$x, "~/Desktop/Xin/real_data/sorlie_data.csv", row.names = FALSE)
sorlie_y <- as.integer(sorlie$y) - 1
write.csv(sorlie_y , "~/Desktop/Xin/real_data/sorlie_label.csv",row.names = FALSE)

data('khan', package = 'datamicroarray')
write.csv(khan$x, "~/Desktop/Xin/real_data/khan_data.csv", row.names = FALSE)
khan_label <- as.integer(khan$y) - 1
write.csv(khan_label , "~/Desktop/Xin/real_data/khan_label.csv",row.names = FALSE)


library(datamicroarray)
data('gravier', package = 'datamicroarray')

write.csv(gravier$x, '~/Desktop/Xin/real_data/gravier_data.csv', row.names = FALSE)
gravier_label <- as.integer(gravier$y) - 1
write.csv(gravier_label, "~/Desktop/Xin/real_data/gravier_label.csv", row.names = FALSE)


data('christensen', package = 'datamicroarray')
write.csv(christensen$x, "~/Desktop/Xin/real_data/christensen_data.csv", row.names = FALSE)
christensen_label <- as.integer(christensen$y) - 1
write.csv(christensen_label, "~/Desktop/Xin/real_data/christensen_label.csv", row.names = FALSE)

data('shipp',  package = 'datamicroarray')
write.csv(shipp$x, "~/Desktop/Xin/real_data/shipp_data.csv", row.names = FALSE)
shipp_label <- as.integer(shipp$y) - 1
write.csv(shipp_label, "~/Desktop/Xin/real_data/shipp_label.csv", row.names = FALSE)

data('su',  package = 'datamicroarray')
write.csv(su$x, "~/Desktop/Xin/real_data/su_data.csv", row.names = FALSE)
su_label <- as.integer(su$y) - 1
write.csv(su_label, "~/Desktop/Xin/real_data/su_label.csv", row.names = FALSE)

data('west', package = 'datamicroarray')
write.csv(west$x, "~/Desktop/Xin/real_data/west_data.csv", row.names = FALSE)
west_label <- as.integer(west$y) - 1
write.csv(west_label, "~/Desktop/Xin/real_data/west_label.csv", row.names = FALSE)