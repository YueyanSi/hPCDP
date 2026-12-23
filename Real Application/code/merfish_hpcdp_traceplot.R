require(Rcpp)
require(RcppArmadillo)
require(mclust)
require(mcclust)
require(mcclust.ext)
require(cowplot)
require(ggplot2)
require(latex2exp)
#In the following path settings, please change them to your local paths.
setwd("./Real Application")
sourceCpp("./code/hpcdp_function.cpp")

#Define data
path1 <- "./data/input_data/PC50_0.14.csv"
path2 <- "./data/input_data/PC50_0.24.csv"
path3 <- "./data/input_data/obsm_spatial_0.14.csv"
path4 <- "./data/input_data/obsm_spatial_0.24.csv"
X2_group1 <- read.csv(path1, row.names = 1, check.names = FALSE)
X2_group2 <- read.csv(path2, row.names = 1, check.names = FALSE)
X1_group1 <- read.csv(path3, row.names = 1, check.names = FALSE)
X1_group2 <- read.csv(path4, row.names = 1, check.names = FALSE)
set.seed(1996)
X2_group1 <- as.matrix(X2_group1[, 1:10])
X2_group2 <- as.matrix(X2_group2[, 1:10])
X1_group1 <- as.matrix(X1_group1)
X1_group2 <- as.matrix(X1_group2)
df1 <- read.csv("./data/input_data/obs_cells_0.14.csv", stringsAsFactors = FALSE)
df2 <- read.csv("./data/input_data/obs_cells_0.24.csv", stringsAsFactors = FALSE)
df <- rbind(df1, df2)
y1<-as.integer(factor(df1$cell_class))
y2<-as.integer(factor(df2$cell_class))
domain1<-as.integer(factor(df1$domain))
domain2<-as.integer(factor(df2$domain))
total1<-nrow(X1_group1)
y <- as.integer(factor(df$cell_class))
domain <- as.integer(factor(df$domain))
top_vals <- names(sort(table(y), decreasing = TRUE))[c(4,5,6)]   
idx <- which(y %in% top_vals)

idx1 <- idx[idx <= total1]
idx2 <- idx[idx > total1]
y1<-y[idx1]
y2<-y[idx2]
domain1<-domain[idx1]
domain2<-domain[idx2]
y<-y[idx]
domain<-domain[idx]
idx2<-idx2-total1

X1_group1 <- X1_group1[idx1,]
X1_group2 <- X1_group2[idx2,]
X2_group1 <- X2_group1[idx1,]
X2_group2 <- X2_group2[idx2,]
X1_group1<-scale(X1_group1)
X1_group2<-scale(X1_group2)
X1 <- rbind(X1_group1, X1_group2)
X2 <- rbind(X2_group1, X2_group2)
n1<-nrow(X1_group1)
n2<-nrow(X1_group2)
n<-c(n1,n2)
print(n)
if (!requireNamespace("posterior", quietly = TRUE)) {
  stop('Please run install.packages("posterior") first.')
}
R <- 80000
B <- 30000
Th <- 2
K1 <- 5
K2 <- 5
# Use a new folder for each execution, to keep previous results.
output_dir <- paste0(
  "hpcdp_diagnostics_",
  format(Sys.time(), "%Y%m%d_%H%M%S")
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
# initializing clusters
set.seed(101)
c1.init1 <- Mclust(X1, G=1:5)$classification
c2.init1 <- Mclust(X2, G=1:5)$classification
set.seed(102)
c1.init2 <- as.integer(Mclust(X1, G = 5)$classification)
c2.init2 <- as.integer(Mclust(X2, G = 5)$classification)

perturb_labels <- function(c, K, proportion = 0.3) {
  
  c <- as.integer(c)
  stopifnot(K >= 2, all(c %in% seq_len(K)),
            proportion >= 0, proportion <= 1)
  
  m <- round(length(c) * proportion)
  
  if (m > 0) {
    idx <- sample.int(length(c), m)
    
    for (i in idx) {
      candidates <- setdiff(seq_len(K), c[i])
      c[i] <- candidates[sample.int(length(candidates), 1)]
    }
  }
  
  c
}
set.seed(103)
c1.init3 = perturb_labels(c1.init1, K = 5, proportion = 0.2)
c2.init3 = perturb_labels(c2.init1, K = 5, proportion = 0.2)
set.seed(104)
c1.init4 <- perturb_labels(c1.init1, K = 5, proportion = 0.4)
c2.init4 <- perturb_labels(c2.init1, K = 5, proportion = 0.4)


run_one_fit <- function(c1.init, c2.init) {
  gibbs_markov_multivariate_realdata_sigma(
    n, X1, X2, c1.init, c2.init,
    mu01 = c(0, 0),
    sigma01 = 16 * diag(ncol(X1)),
    mu02 = c(5, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    sigma02 = 25 * diag(ncol(X2)),
    alpha1 = 2, beta1 = 10,
    alpha2 = 2, beta2 = 1,
    K1 = K1, K2 = K2,
    a1 = 1, b1 = 1,
    a2 = 1, b2 = 1,
    rho_grid = seq(10^(-2), 100, by = 0.5),
    R, B
  )
}

timed_fit <- function(c1.init, c2.init, seed, name) {
  set.seed(seed)
  message("Running ", name, " ...")
  timing <- system.time({
    result <- run_one_fit(c1.init, c2.init)
  })
  saveRDS(result, file.path(output_dir, paste0(name, ".rds")))
  row <- data.frame(
    fit = name, sampling_seed = seed,
    elapsed_seconds = unname(timing[["elapsed"]]),
    elapsed_minutes = unname(timing[["elapsed"]]) / 60,
    user_seconds = unname(timing[["user.self"]]),
    system_seconds = unname(timing[["sys.self"]])
  )
  write.csv(row, file.path(output_dir, paste0(name, "_runtime.csv")),
            row.names = FALSE)
  print(row)
  list(fit = result, runtime = row)
}
run1 <- timed_fit(c1.init1, c2.init1, 1001, "fit1")
fit1 <- run1$fit
runtime1 <- run1$runtime
rm(run1)

run2 <- timed_fit(c1.init2, c2.init2, 1002, "fit2")
fit2 <- run2$fit
runtime2 <- run2$runtime
rm(run2)

run3 <- timed_fit(c1.init3, c2.init3, 1003, "fit3")
fit3 <- run3$fit
runtime3 <- run3$runtime
rm(run3)

run4 <- timed_fit(c1.init4, c2.init4, 1004, "fit4")
fit4 <- run4$fit
runtime4 <- run4$runtime
rm(run4)

runtime_table <- rbind(runtime1, runtime2, runtime3, runtime4)
runtime_table$initialization <- c(
  "Mclust (G = 1:5)",
  "Mclust (G = 5)",
  "Mclust with 20% label perturbation",
  "Mclust with 40% label perturbation"
)
print(runtime_table)
write.csv(runtime_table, file.path(output_dir, "runtime.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))

fits <- list(fit1 = fit1, fit2 = fit2, fit3 = fit3, fit4 = fit4)
print(names(fit1))
parameter_fields <- c("rho", "gam1", "gam2")

parameter_traces <- function(f) {
  
  ans <- list()
  
  for (field in parameter_fields) {
    
    z <- f[[field]]
    
    valid_shape <- is.null(dim(z)) ||
      (is.matrix(z) && (nrow(z) == 1L || ncol(z) == 1L))
    
    if (!is.numeric(z) ||
        length(z) != R ||
        !valid_shape) {
      stop(
        "Field '", field,
        "' must be a numeric vector or one-row/one-column matrix",
        " of length ", R, "."
      )
    }
    
    ans[[field]] <- as.numeric(z)
  }
  
  as.data.frame(ans, check.names = FALSE)
}
trace1 <- parameter_traces(fit1)
trace2 <- parameter_traces(fit2)
trace3 <- parameter_traces(fit3)
trace4 <- parameter_traces(fit4)

chain_traces <- list(
  fit1 = trace1,
  fit2 = trace2,
  fit3 = trace3,
  fit4 = trace4
)

trace_names <- names(chain_traces$fit1)
for (chain in names(chain_traces)) {
  z <- chain_traces[[chain]]
  if (nrow(z) != R || !identical(names(z), trace_names) ||
      !all(vapply(z, is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(z)))) {
    stop("Invalid or inconsistent traces in ", chain, ".")
  }
}
saveRDS(chain_traces, file.path(output_dir, "chain_traces.rds"))

chain_colors <- c(
  fit1 = "#0072B2", fit2 = "#D55E00",
  fit3 = "#009E73", fit4 = "#CC79A7"
)

make_traceplot <- function(variable, postburn = TRUE) {
  if (!variable %in% trace_names) {
    stop("Unknown variable. Choose from: ", paste(trace_names, collapse = ", "))
  }
  iterations <- if (postburn) seq.int(B + 1L, R) else seq_len(R)
  plot_data <- do.call(rbind, lapply(names(chain_traces), function(chain) {
    data.frame(
      iteration = iterations,
      value = chain_traces[[chain]][[variable]][iterations],
      chain = chain
    )
  }))
  
  p <- ggplot(plot_data, aes(x = iteration, y = value, color = chain)) +
    geom_line(linewidth = 0.25, alpha = 0.65) +
    scale_color_manual(values = chain_colors) +
    theme_bw(base_size = 12) +
    labs(title = variable, x = "Iteration", y = variable, color = "Chain")
  if (!postburn && B > 0) {
    p <- p + geom_vline(xintercept = B + 0.5,
                        linetype = "dashed", color = "black")
  }
  p
}

p_rho <- make_traceplot("rho")
p_gam1 <- make_traceplot("gam1")
p_gam2 <- make_traceplot("gam2")
print(p_rho)
print(p_gam1)
print(p_gam2)

save_trace_pdf <- function(filename, postburn) {
  grDevices::pdf(file.path(output_dir, filename), width = 10, height = 4)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (variable in trace_names) {
    print(make_traceplot(variable, postburn = postburn))
  }
}
save_trace_pdf("traceplots_full.pdf", postburn = FALSE)
save_trace_pdf("traceplots_postburn.pdf", postburn = TRUE)

p_parameters <- cowplot::plot_grid(
  p_rho, p_gam1, p_gam2, ncol = 1, align = "v"
)
ggsave(file.path(output_dir, "traceplots_parameters.pdf"),
       p_parameters, width = 10, height = 9)

keep <- seq.int(B + 1L, R)

rho_draws <- cbind(
  fit1 = trace1$rho[keep], fit2 = trace2$rho[keep],
  fit3 = trace3$rho[keep], fit4 = trace4$rho[keep]
)
gam1_draws <- cbind(
  fit1 = trace1$gam1[keep], fit2 = trace2$gam1[keep],
  fit3 = trace3$gam1[keep], fit4 = trace4$gam1[keep]
)
gam2_draws <- cbind(
  fit1 = trace1$gam2[keep], fit2 = trace2$gam2[keep],
  fit3 = trace3$gam2[keep], fit4 = trace4$gam2[keep]
)

diagnostics <- do.call(rbind, lapply(trace_names, function(variable) {
  draws <- vapply(chain_traces,
                  function(z) z[[variable]][keep],
                  numeric(length(keep)))
  constant_chains <- apply(draws, 2L, function(x) length(unique(x)) == 1L)
  
  data.frame(
    variable = variable,
    posterior_mean = mean(draws),
    posterior_sd = sd(as.vector(draws)),
    Rhat = posterior::rhat(draws),
    ESS_bulk = posterior::ess_bulk(draws),
    ESS_tail = posterior::ess_tail(draws),
    MCSE_mean = posterior::mcse_mean(draws),
    constant_chains = paste(names(chain_traces)[constant_chains], collapse = ";")
  )
}))
diagnostics$ESS_bulk_per_second <-
  diagnostics$ESS_bulk / sum(runtime_table$elapsed_seconds)
diagnostics$needs_review <- with(
  diagnostics,
  !is.finite(Rhat) | !is.finite(ESS_bulk) | !is.finite(ESS_tail) |
    Rhat >= 1.01 | ESS_bulk < 400 | ESS_tail < 400
)

parameter_diagnostics <- diagnostics[
  match(parameter_fields, diagnostics$variable), , drop = FALSE
]
print(parameter_diagnostics)
print(diagnostics)
write.csv(parameter_diagnostics,
          file.path(output_dir, "parameter_diagnostics.csv"), row.names = FALSE)
write.csv(diagnostics,
          file.path(output_dir, "diagnostics.csv"), row.names = FALSE)

ess_by_chain <- do.call(rbind, lapply(names(chain_traces), function(chain) {
  do.call(rbind, lapply(trace_names, function(variable) {
    draws <- matrix(chain_traces[[chain]][[variable]][keep], ncol = 1)
    data.frame(
      chain = chain, variable = variable,
      ESS_bulk = posterior::ess_bulk(draws),
      ESS_tail = posterior::ess_tail(draws)
    )
  }))
}))
print(ess_by_chain)
write.csv(ess_by_chain,
          file.path(output_dir, "ESS_by_chain.csv"), row.names = FALSE)

message("Diagnostics saved in: ", normalizePath(output_dir))
