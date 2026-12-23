require(Rcpp)
require(RcppArmadillo)
require(mclust)
require(mcclust)
require(mcclust.ext)
require(mvtnorm)

#In the following path settings, please change them to your local paths.
setwd("./Simulation/second simulation")
sourceCpp("./hpcdp_function.cpp")

nj <- c(100, 200)
n <- sum(nj)
d1 <- 2
d2_values <- c(2, 4, 8)
K_values <- c(5, 8, 12, 15)
n_rep <- 10
R <- 80000
B <- 40000
Th <- 2
rho_grid <- seq(1e-2, 100, by = 0.2)
omega1 <- 0.2
omega2 <- 0.5
stopifnot(R > B, Th >= 1)

output_dir <- paste0("hpcdp_xd_trunc_", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

generate_data <- function(d2) {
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

  mu_pattern <- function(d) rep(c(1, -1), length.out = d)
  theta1 <- rbind(-mu_pattern(d1), mu_pattern(d1))
  theta2 <- rbind(mu_pattern(d2)/sqrt(d2), -mu_pattern(d2)/sqrt(d2))
  X1 <- matrix(NA_real_, n, d1)
  X2 <- matrix(NA_real_, n, d2)
  for (i in seq_len(n)) {
    X1[i, ] <- mvtnorm::rmvnorm(1, mean = theta1[c1.true[i], ],
                                sigma = 0.64 * diag(d1))
    X2[i, ] <- mvtnorm::rmvnorm(1, mean = theta2[c2.true[i], ],
                                sigma = 0.25 * diag(d2))
  }
  list(X1 = X1, X2 = X2, c1.true = c1.true, c2.true = c2.true)
}

ARI_table <- data.frame()
occupied_table <- data.frame()
runtime_table <- data.frame()
keep <- seq.int(B + 1L, R, by = Th)
ends <- cumsum(nj)
starts <- c(1L, head(ends, -1L) + 1L)

for (d2 in d2_values) {
  for (rep_id in seq_len(n_rep)) {
    data_seed <- 1996 + (match(d2, d2_values) - 1L) * 1000L + rep_id - 1L
    set.seed(data_seed)
    dat <- generate_data(d2)
    saveRDS(dat, file.path(output_dir, sprintf("data_d2_%d_rep_%02d.rds", d2, rep_id)))

    for (K in K_values) {
      sampling_seed <- 100000 + match(d2, d2_values) * 10000L + rep_id * 100L + K
      set.seed(sampling_seed)
      message(sprintf("d2=%d, replication=%d/%d, K1=K2=%d", d2, rep_id, n_rep, K))
      timing <- system.time({
        fit <- gibbs_markov_multivariate(
          n = nj, X1 = dat$X1, X2 = dat$X2,
          mu01 = rep(0, d1), sigma01 = diag(d1),
          mu02 = rep(0, d2), sigma02 = diag(d2),
          alpha1 = 1, beta1 = 1, alpha2 = 1, beta2 = 1,
          K1 = K, K2 = K,
          a1 = 1, b1 = 1, a2 = 1, b2 = 1,
          rho_grid = rho_grid, R = R
        )
      })
      c1 <- fit$c1[keep, , drop = FALSE]
      c2 <- fit$c2[keep, , drop = FALSE]
      if (ncol(c1) != n || ncol(c2) != n ||
          nrow(c1) != length(keep) || nrow(c2) != length(keep)) {
        stop("Unexpected c1/c2 allocation shape; expected (post-burn draws) x N.")
      }
      c1.estimate <- mcclust.ext::minVI(mcclust::comp.psm(c1), c1)$cl
      c2.estimate <- mcclust.ext::minVI(mcclust::comp.psm(c2), c2)$cl

      for (j in seq_along(nj)) {
        idx <- starts[j]:ends[j]
        for (v in 1:2) {
          true_labels <- if (v == 1L) dat$c1.true else dat$c2.true
          estimate <- if (v == 1L) c1.estimate else c2.estimate
          draws <- if (v == 1L) c1 else c2
          occupied <- apply(draws[, idx, drop = FALSE], 1L, function(z) length(unique(z)))
          ARI_table <- rbind(ARI_table, data.frame(
            d2 = d2, replicate = rep_id, data_seed = data_seed,
            K1 = K, K2 = K, group = j, view = v,
            ARI = mclust::adjustedRandIndex(true_labels[idx], estimate[idx])
          ))
          occupied_table <- rbind(occupied_table, data.frame(
            d2 = d2, replicate = rep_id, data_seed = data_seed,
            K1 = K, K2 = K, group = j, view = v,
            occupied_mean = mean(occupied), occupied_sd = sd(occupied),
            occupied_max = max(occupied), boundary_fraction = mean(occupied == K),
            minVI_clusters = length(unique(estimate[idx]))
          ))
        }
      }
      runtime_table <- rbind(runtime_table, data.frame(
        d2 = d2, replicate = rep_id, data_seed = data_seed,
        K1 = K, K2 = K, sampling_seed = sampling_seed,
        elapsed_seconds = unname(timing[["elapsed"]])
      ))
      write.csv(ARI_table, file.path(output_dir, "ARI.csv"), row.names = FALSE)
      write.csv(occupied_table, file.path(output_dir, "occupied_clusters.csv"), row.names = FALSE)
      write.csv(runtime_table, file.path(output_dir, "runtime.csv"), row.names = FALSE)
      rm(fit, c1, c2)
      gc()
    }
  }
}

ARI_summary <- aggregate(ARI ~ d2 + K1 + K2 + group + view, ARI_table,
                         function(x) c(mean = mean(x), sd = sd(x), n = length(x)))
ARI_summary <- do.call(data.frame, ARI_summary)
occupied_summary <- aggregate(
  cbind(occupied_mean, boundary_fraction) ~ d2 + K1 + K2 + group + view,
  occupied_table, function(x) c(mean = mean(x), sd = sd(x)))
occupied_summary <- do.call(data.frame, occupied_summary)
runtime_summary <- aggregate(elapsed_seconds ~ d2 + K1 + K2, runtime_table,
                             function(x) c(mean = mean(x), sd = sd(x)))
runtime_summary <- do.call(data.frame, runtime_summary)
minVI_frequency <- as.data.frame(with(occupied_table,
  table(d2 = d2, K1 = K1, K2 = K2, group = group, view = view,
        minVI_clusters = minVI_clusters)))
minVI_frequency <- subset(minVI_frequency, Freq > 0)

write.csv(ARI_summary, file.path(output_dir, "ARI_summary.csv"), row.names = FALSE)
write.csv(occupied_summary, file.path(output_dir, "occupied_summary.csv"), row.names = FALSE)
write.csv(runtime_summary, file.path(output_dir, "runtime_summary.csv"), row.names = FALSE)
write.csv(minVI_frequency, file.path(output_dir, "minVI_cluster_frequency.csv"), row.names = FALSE)

ARI_table$K_factor <- factor(ARI_table$K1, levels = K_values)
occupied_table$K_factor <- factor(occupied_table$K1, levels = K_values)

pdf(file.path(output_dir, "ARI_vs_K.pdf"), width = 9, height = 7)
for (d2 in d2_values) {
  par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
  for (j in 1:2) for (v in 1:2) {
    z <- ARI_table[ARI_table$d2 == d2 & ARI_table$group == j & ARI_table$view == v, ]
    boxplot(ARI ~ K_factor, data = z, xlab = "K1 = K2", ylab = "ARI",
            main = paste("Group", j, "View", v), col = "lightblue", ylim = c(-1, 1))
  }
  mtext(paste("d2 =", d2), outer = TRUE, line = 0.5, cex = 1.2)
}
dev.off()

pdf(file.path(output_dir, "occupied_vs_K.pdf"), width = 9, height = 7)
for (d2 in d2_values) {
  par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
  for (j in 1:2) for (v in 1:2) {
    z <- occupied_table[occupied_table$d2 == d2 & occupied_table$group == j & occupied_table$view == v, ]
    boxplot(occupied_mean ~ K_factor, data = z, xlab = "K1 = K2",
            ylab = "Mean occupied clusters", main = paste("Group", j, "View", v),
            col = "lightblue", ylim = c(0, max(K_values)))
  }
  mtext(paste("d2 =", d2), outer = TRUE, line = 0.5, cex = 1.2)
}
dev.off()

pdf(file.path(output_dir, "minVI_clusters_vs_K.pdf"), width = 9, height = 7)
for (d2 in d2_values) {
  par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
  for (j in 1:2) for (v in 1:2) {
    z <- occupied_table[occupied_table$d2 == d2 & occupied_table$group == j & occupied_table$view == v, ]
    boxplot(minVI_clusters ~ K_factor, data = z, xlab = "K1 = K2",
            ylab = "Number of minVI clusters", main = paste("Group", j, "View", v),
            col = "lightblue", ylim = c(0, max(K_values)))
    abline(h = 2, lty = 2, col = "gray50")
  }
  mtext(paste("d2 =", d2), outer = TRUE, line = 0.5, cex = 1.2)
}
dev.off()

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
message("Experiment completed: ", normalizePath(output_dir))
