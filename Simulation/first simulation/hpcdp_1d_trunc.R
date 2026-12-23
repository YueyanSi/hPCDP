#hPCDP truncation sensitivity for the one-dimensional simulation.
require(Rcpp)
require(RcppArmadillo)
require(mclust)
require(mcclust)
require(mcclust.ext)
#In the following path settings, please change them to your local paths.
setwd("./Simulation/first simulation")
sourceCpp("./hpcdp_function.cpp")
sourceCpp("./sampling_pcdp.cpp")

nj <- c(150, 100)
n <- sum(nj)
rho_grid <- seq(1e-2, 100, by = 0.2)
omega1 <- 1/2
omega2 <- 0.2
eta <- sqrt(0.45)
R <- 60000
B <- 20000
Th <- 2
n_rep <- 10
K_values <- c(5, 8, 10, 15)

output_dir <- paste0("hpcdp_1d_trunc_", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

generate_data <- function() {
  c1.true1 <- sample(2, nj[1], replace = TRUE, prob = c(omega1, 1-omega1))
  same <- rbinom(nj[1], 1, 1/2)
  c2.ind1 <- sample(2, nj[1], replace = TRUE, prob = c(omega1, 1-omega1))
  c2.true1 <- ifelse(same == 1, c1.true1, c2.ind1)
  c1.true2 <- sample(2, nj[2], replace = TRUE, prob = c(omega2, 1-omega2))
  same <- rbinom(nj[2], 1, 1/2)
  c2.ind2 <- sample(2, nj[2], replace = TRUE, prob = c(omega2, 1-omega2))
  c2.true2 <- ifelse(same == 1, c1.true2, c2.ind2)
  c1.true <- c(c1.true1, c1.true2)
  c2.true <- c(c2.true1, c2.true2)
  theta1 <- c(-1, 1)
  theta2 <- c(1, -1)
  X1 <- rnorm(n, mean = theta1[c1.true], sd = sqrt(0.25))
  X2 <- rnorm(n, mean = theta2[c2.true], sd = eta)
  list(X = cbind(X1, X2), c1.true = c1.true, c2.true = c2.true)
}

ARI_table <- data.frame()
occupied_table <- data.frame()
runtime_table <- data.frame()

for (rep_id in seq_len(n_rep)) {
  data_seed <- 1996 + rep_id - 1L
  set.seed(data_seed)
  dat <- generate_data()
  saveRDS(dat, file.path(output_dir, paste0("data_rep", rep_id, ".rds")))
  
  for (K in K_values) {
    sampling_seed <- 100000 + rep_id * 100 + K
    set.seed(sampling_seed)
    message("Replication ", rep_id, "/", n_rep, "; K1=K2=", K)
    timing <- system.time({
      fit <- grid_gibbs(n = nj, X = dat$X,
                        mu01 = 0, sigma01 = 1,
                        mu02 = 0, sigma02 = 1,
                        alpha1 = 1, beta1 = 1,
                        alpha2 = 1, beta2 = 1,
                        a1 = 1, b1 = 1,
                        a2 = 1, b2 = 1,
                        K1 = K, K2 = K,
                        rho_grid, R = R)
    })
    keep <- seq.int(B + 1L, R, by = Th)
    c1 <- fit$c1[keep, , drop = FALSE]
    c2 <- fit$c2[keep, , drop = FALSE]
    if (ncol(c1) != n || ncol(c2) != n) {
      stop("Unexpected label matrix dimensions: expected R rows and n columns.")
    }
    c1.estimate <- mcclust.ext::minVI(mcclust::comp.psm(c1), c1)$cl
    c2.estimate <- mcclust.ext::minVI(mcclust::comp.psm(c2), c2)$cl
    
    ends <- cumsum(nj)
    starts <- c(1L, head(ends, -1L) + 1L)
    for (j in seq_along(nj)) {
      idx <- starts[j]:ends[j]
      for (v in 1:2) {
        true_labels <- if (v == 1L) dat$c1.true else dat$c2.true
        estimated <- if (v == 1L) c1.estimate else c2.estimate
        draws <- if (v == 1L) c1 else c2
        occupied <- apply(draws[, idx, drop = FALSE], 1L,
                          function(z) length(unique(z)))
        ARI_table <- rbind(ARI_table, data.frame(
          replicate = rep_id, data_seed = data_seed, K1 = K, K2 = K,
          group = j, view = v,
          ARI = mclust::adjustedRandIndex(true_labels[idx], estimated[idx])
        ))
        occupied_table <- rbind(occupied_table, data.frame(
          replicate = rep_id, data_seed = data_seed, K1 = K, K2 = K,
          group = j, view = v,
          occupied_mean = mean(occupied), occupied_sd = sd(occupied),
          occupied_max = max(occupied),
          boundary_fraction = mean(occupied == K),
          minVI_clusters = length(unique(estimated[idx]))
        ))
      }
    }
    runtime_table <- rbind(runtime_table, data.frame(
      replicate = rep_id, K1 = K, K2 = K, sampling_seed = sampling_seed,
      elapsed_seconds = unname(timing[["elapsed"]])
    ))
    write.csv(ARI_table, file.path(output_dir, "ARI.csv"), row.names = FALSE)
    write.csv(occupied_table, file.path(output_dir, "occupied_clusters.csv"), row.names = FALSE)
    write.csv(runtime_table, file.path(output_dir, "runtime.csv"), row.names = FALSE)
    rm(fit, c1, c2)
    gc()
  }
}

ARI_summary <- aggregate(ARI ~ K1 + K2 + group + view, ARI_table,
                         function(x) c(mean = mean(x), sd = sd(x), n = length(x)))
ARI_summary <- do.call(data.frame, ARI_summary)
occupied_summary <- aggregate(
  cbind(occupied_mean, boundary_fraction) ~ K1 + K2 + group + view,
  occupied_table,
  function(x) c(mean = mean(x), sd = sd(x)))
occupied_summary <- do.call(data.frame, occupied_summary)
write.csv(ARI_summary, file.path(output_dir, "ARI_summary.csv"), row.names = FALSE)
write.csv(occupied_summary, file.path(output_dir, "occupied_summary.csv"), row.names = FALSE)

minVI_frequency <- as.data.frame(with(occupied_table,
                                      table(K1 = K1, K2 = K2, group = group, view = view,
                                            minVI_clusters = minVI_clusters)))
minVI_frequency <- subset(minVI_frequency, Freq > 0)
write.csv(minVI_frequency, file.path(output_dir, "minVI_cluster_frequency.csv"),
          row.names = FALSE)

ARI_table$K_factor <- factor(ARI_table$K1, levels = K_values)
occupied_table$K_factor <- factor(occupied_table$K1, levels = K_values)
pdf(file.path(output_dir, "ARI_vs_K.pdf"), width = 9, height = 7)
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
for (j in 1:2) for (v in 1:2) {
  z <- subset(ARI_table, group == j & view == v)
  boxplot(ARI ~ K_factor, data = z, xlab = "K1 = K2", ylab = "ARI",
          main = paste("Group", j, "View", v), col = "lightblue", ylim = c(-1, 1))
}
dev.off()

pdf(file.path(output_dir, "occupied_vs_K.pdf"), width = 9, height = 7)
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
for (j in 1:2) for (v in 1:2) {
  z <- subset(occupied_table, group == j & view == v)
  boxplot(occupied_mean ~ K_factor, data = z, xlab = "K1 = K2",
          ylab = "Mean occupied clusters", main = paste("Group", j, "View", v),
          col = "lightblue", ylim = c(0, max(K_values)))
}
dev.off()

pdf(file.path(output_dir, "minVI_clusters_vs_K.pdf"), width = 9, height = 7)
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
for (j in 1:2) for (v in 1:2) {
  z <- subset(occupied_table, group == j & view == v)
  boxplot(minVI_clusters ~ K_factor, data = z, xlab = "K1 = K2",
          ylab = "Number of minVI clusters",
          main = paste("Group", j, "View", v), col = "lightblue",
          ylim = c(0, max(K_values)))
  abline(h = 2, lty = 2, col = "gray50")
}
dev.off()

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
message("Experiment D finished. Results: ", normalizePath(output_dir))
