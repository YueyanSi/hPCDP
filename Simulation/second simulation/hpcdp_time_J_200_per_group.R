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
J_values <- c(2, 4, 6, 8)
n_per_group <- 200
nj_all <- rep(n_per_group, max(J_values))
n <- sum(nj_all)
d1 <- d2 <- 2
omega1 <- 0.2
omega2 <- 1/2
c1.true <- c2.true <- integer(n)
for (j in seq_along(nj_all)) {
  ind <- ((j - 1) * n_per_group + 1):(j * n_per_group)
  omega <- if (j %% 2 == 1) omega1 else omega2
  c1.true[ind] <- sample(2, n_per_group, replace = TRUE,
                         prob = c(omega, 1 - omega))
  same <- rbinom(n_per_group, 1, prob = 1/2)
  c2.ind <- sample(2, n_per_group, replace = TRUE,
                   prob = c(omega, 1 - omega))
  c2.true[ind] <- ifelse(same == 1, c1.true[ind], c2.ind)
}

mu_pattern <- function(d) rep(c(1, -1), length.out = d)
theta1 <- rbind(-mu_pattern(d1), mu_pattern(d1))
theta2 <- rbind(mu_pattern(d2)/sqrt(d2), -mu_pattern(d2)/sqrt(d2))
X1 <- matrix(NA, n, d1)
X2 <- matrix(NA, n, d2)
for (i in 1:n) {
  X1[i, ] <- mvtnorm::rmvnorm(1, theta1[c1.true[i], ], 0.64 * diag(d1))
  X2[i, ] <- mvtnorm::rmvnorm(1, theta2[c2.true[i], ], 0.25 * diag(d2))
}

n_rep <- 10
sampling_seeds <- 1000 + seq_len(n_rep)

R <- 80000
B <- 40000
Th <- 2
rho_grid <- seq(1e-2, 100, by = 0.2)
output_dir <- paste0("hpcdp_J_", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(X1 = X1, X2 = X2, N = n, J_values = J_values, nj_all = nj_all, c1.true = c1.true,
             c2.true = c2.true, data_seed = 1996),
        file.path(output_dir, "simulation_data.rds"))

run_one_fit_n <- function(n) {
  current_N <- sum(n)
  gibbs_markov_multivariate(n=n,
                            X1=X1[seq_len(current_N), , drop = FALSE],
                            X2=X2[seq_len(current_N), , drop = FALSE],
                            mu01=rep(0,d1), sigma01=diag(d1),
                            mu02=rep(0,d2), sigma02=diag(d2),
                            alpha1=1, beta1=1,
                            alpha2=1, beta2=1,
                            K1=5, K2=5,
                            a1=1, b1=1,
                            a2=1, b2=1,
                            rho_grid,
                            R=R)
}

timed_fit <- function(run_fit, name, seed = 1001, ...) {
  set.seed(seed)
  message("Running ", name, " ...")
  timing <- system.time({
    fit <- run_fit(...)
  })
  runtime <- data.frame(
    fit = name, N = sum(nj), J = length(nj), n_per_group = nj[1],
    sampling_seed = seed,
    elapsed_seconds = unname(timing[["elapsed"]]),
    elapsed_minutes = unname(timing[["elapsed"]]) / 60,
    iterations = R,
    seconds_per_1000_iterations = unname(timing[["elapsed"]]) / R * 1000,
    user_seconds = unname(timing[["user.self"]]),
    system_seconds = unname(timing[["sys.self"]])
  )
  saveRDS(fit, file.path(output_dir, paste0(name, ".rds")))
  write.csv(runtime, file.path(output_dir, paste0(name, "_runtime.csv")),
            row.names = FALSE)
  print(runtime)
  list(runtime = runtime)
}
runtime_table <- NULL
for (J in J_values) {
  nj <- rep(n_per_group, J)
  for (rep_id in seq_len(n_rep)) {
    result <- timed_fit(run_one_fit_n,
                        name = paste0("J", J, "_rep", rep_id),
                        seed = sampling_seeds[rep_id], n = nj)
    runtime_table <- rbind(runtime_table,
                           data.frame(replicate = rep_id, result$runtime))
    write.csv(runtime_table, file.path(output_dir, "runtime.csv"), row.names = FALSE)
    gc()
  }
}

runtime_summary <- aggregate(
  runtime_table[c("elapsed_seconds", "elapsed_minutes")],
  by = runtime_table[c("N", "J", "n_per_group")],
  FUN = function(x) c(mean = mean(x), sd = sd(x)))

write.csv(do.call(data.frame, runtime_summary),
          file.path(output_dir, "runtime_summary.csv"), row.names = FALSE)

runtime_table$J_factor <- factor(runtime_table$J, levels = J_values)
pdf(file.path(output_dir, "runtime_vs_J.pdf"), width = 6, height = 4)
boxplot(elapsed_seconds ~ J_factor, data = runtime_table,
        xlab = "J",
        ylab = "Total sampling time (seconds)", col = "lightblue")
dev.off()

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))

