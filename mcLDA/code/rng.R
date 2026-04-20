library(foreach)
library(doParallel)
set.seed(123)
# Number of cores
num_cores <- 2

# Register parallel backend
cl <- makeCluster(num_cores)
registerDoParallel(cl)

# Parallel computation with different seeds
results <- foreach(i = 1:5, .packages = "foreach") %dopar% {
  set.seed(i)
  sample(1:5)    # Random number generation
}

# Stop cluster
stopCluster(cl)

print(results)


set.seed(123)
results <- replicate(5, sample(1:10, 3))
print(results)
