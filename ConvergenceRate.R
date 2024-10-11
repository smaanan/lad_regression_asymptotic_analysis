library(quantreg)
library(L1pack)
library(doParallel)
library(foreach)

set.seed(123)

generate_data <- function(T, beta_true, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = sigma0)
  X <- cbind(1, 1:T)
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

sample_sizes <- c(1000, 5000, 10000, 20000, 50000)
beta_true <- c(1, 2)
N <- 1000

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

results <- list()

for (T in sample_sizes) {
  start_time <- Sys.time()
  deltas_list <- foreach(sim = 1:N, .combine = 'rbind', .packages = c('quantreg', 'L1pack')) %dopar% {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    
    rq_fit <- rq(y ~ X[, 2])
    beta_rq <- coef(rq_fit)
    
    delta_rq_1 <- sqrt(T) * (beta_rq[1] - beta_true[1])
    delta_rq_2 <- T^(3/2) * (beta_rq[2] - beta_true[2])
    
    return(c(delta_rq_1, delta_rq_2))
  }
  
  results[[as.character(T)]] <- deltas_list
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  cat("Time taken for T =", T, "with N =", N, "iterations: ", time_taken, "\n")
}

stopCluster(cl)

var_1 <- sapply(results, function(x) var(x[, 1]))
var_2 <- sapply(results, function(x) var(x[, 2]))

theoretical_var_1 <- 4
theoretical_var_2 <- 12

diff_var_1 <- abs(var_1 - theoretical_var_1)
diff_var_2 <- abs(var_2 - theoretical_var_2)

rate_of_decrease <- function(differences, sample_sizes) {
  rates <- numeric(length(differences) - 1)
  for (i in 1:(length(differences) - 1)) {
    rates[i] <- (differences[i + 1] - differences[i]) / (sample_sizes[i + 1] - sample_sizes[i])
  }
  return(rates)
}

rate_diff_11 <- rate_of_decrease(diff_var_1, sample_sizes)
rate_diff_22 <- rate_of_decrease(diff_var_2, sample_sizes)

sample_sizes_rates <- sample_sizes[-1]
