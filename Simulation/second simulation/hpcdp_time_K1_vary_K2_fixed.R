library(Rcpp)
library(RcppArmadillo)
library(mclust)
library(mcclust)
library(mcclust.ext)
#In the following path settings, please change them to your local paths.
setwd("./Simulation/second simulation")
sourceCpp("./sampling_pcdp.cpp")
sourceCpp("./hpcdp_function.cpp")

set.seed(1996)
nj <- c(100, 200)
n1 <- nj[1]
n2 <- nj[2]
n <- sum(nj)
d1 <- d2 <- 2
omega1 <- 0.2
omega2 <- 1/2

c1.true1 <- sample(2, size = nj[1], replace = TRUE, prob = c(omega1, 1 - omega1))
same <- rbinom(nj[1], size = 1, prob = 1/2)
c2.ind1 <- sample(2, size = nj[1], replace = TRUE, prob = c(omega1, 1 - omega1))
c2.true1 <- ifelse(same == 1, c1.true1, c2.ind1)

c1.true2 <- sample(2, size = nj[2], replace = TRUE, prob = c(omega2, 1 - omega2))
same <- rbinom(nj[2], size = 1, prob = 1/2)
c2.ind2 <- sample(2, size = nj[2], replace = TRUE, prob = c(omega2, 1 - omega2))
c2.true2 <- ifelse(same == 1, c1.true2, c2.ind2)

c1.true <- c(c1.true1, c1.true2)
c2.true <- c(c2.true1, c2.true2)
cmat <- rbind(c1.true, c2.true)

mu_pattern <- function(d) rep(c(1, -1), length.out = d)
theta1 <- rbind(-mu_pattern(d1), mu_pattern(d1))
theta2 <- rbind(mu_pattern(d2)/sqrt(d2), -mu_pattern(d2)/sqrt(d2))

X1 <- matrix(NA, n, d1)
X2 <- matrix(NA, n, d2)

for (i in 1:n) {
  X1[i, ] <- mvtnorm::rmvnorm(1, theta1[c1.true[i], ], 0.64 * diag(d1))
  X2[i, ] <- mvtnorm::rmvnorm(1, theta2[c2.true[i], ], 0.25 * diag(d2))
}

K2_fixed <- 5
K1_values <- c(5, 8, 11, 14, 17, 20)
n_rep <- 10
sampling_seeds <- 1000 + seq_len(n_rep)

R <- 80000
B <- 40000
Th <- 2
rho_grid <- seq(1e-2, 100, by = 0.2)

output_dir <- paste0("hpcdp_K1_vary_K2_fixed_", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(
  list(
    X1 = X1, X2 = X2, nj = nj,
    K2_fixed = K2_fixed,
    K1_values = K1_values,
    c1.true = c1.true,
    c2.true = c2.true,
    data_seed = 1996
  ),
  file.path(output_dir, "simulation_data.rds")
)

run_one_fit_K <- function(K1) {
  gibbs_markov_multivariate(n = nj,
                            X1 = X1, X2 = X2,
                            mu01 = rep(0, d1), sigma01 = diag(d1),
                            mu02 = rep(0, d2), sigma02 = diag(d2),
                            alpha1 = 1, beta1 = 1,
                            alpha2 = 1, beta2 = 1,
                            K1 = K1, K2 = K2_fixed,
                            a1 = 1, b1 = 1,
                            a2 = 1, b2 = 1,
                            rho_grid = rho_grid,
                            R = R)
}

timed_fit <- function(run_fit, name, seed = 1001, ...) {
  set.seed(seed)
  message("Running ", name, " ...")
  
  timing <- system.time({
    fit <- run_fit(...)
  })
  
  runtime <- data.frame(
    fit = name,
    sampling_seed = seed,
    elapsed_seconds = unname(timing[["elapsed"]]),
    elapsed_minutes = unname(timing[["elapsed"]]) / 60,
    iterations = R,
    seconds_per_1000_iterations = unname(timing[["elapsed"]]) / R * 1000,
    user_seconds = unname(timing[["user.self"]]),
    system_seconds = unname(timing[["sys.self"]])
  )
  
  saveRDS(fit, file.path(output_dir, paste0(name, ".rds")))
  
  write.csv(
    runtime,
    file.path(output_dir, paste0(name, "_runtime.csv")),
    row.names = FALSE
  )
  print(runtime)
  list(runtime = runtime)
}

runtime_table <- NULL

for (K1 in K1_values) {
  
  for (rep_id in seq_len(n_rep)) {
    
    result <- timed_fit(
      run_one_fit_K,
      paste0("K1_", K1, "_rep", rep_id),
      seed = sampling_seeds[rep_id],
      K1 = K1
    )
    
    setting <- data.frame(
      K1 = K1,
      K2 = K2_fixed,
      K1K2 = K1 * K2_fixed,
      replicate = rep_id
    )
    
    runtime_table <- rbind(
      runtime_table,
      data.frame(setting, result$runtime)
    )
    write.csv(
      runtime_table,
      file.path(output_dir, "runtime_table.csv"),
      row.names = FALSE
    )
    gc()
  }
}

print(table(runtime_table$K1))

runtime_summary <- aggregate(
  runtime_table[c("elapsed_seconds", "elapsed_minutes")],
  by = runtime_table[c("K1", "K2", "K1K2")],
  FUN = function(x) c(mean = mean(x), sd = sd(x))
)

write.csv(
  do.call(data.frame, runtime_summary),
  file.path(output_dir, "runtime_summary.csv"),
  row.names = FALSE
)

runtime_table$K1_factor <- factor(runtime_table$K1, levels = K1_values)

pdf(file.path(output_dir, "runtime_vs_K1.pdf"), width = 7, height = 4)

boxplot(
  elapsed_seconds ~ K1_factor,
  data = runtime_table,
  xlab = expression(K[1]),
  ylab = "Total sampling time (seconds)",
  col = "lightblue"
)

dev.off()

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "sessionInfo.txt")
)
