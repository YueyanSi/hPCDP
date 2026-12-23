require(Rcpp)
require(RcppArmadillo)
require(mclust)
require(mcclust)
require(mcclust.ext)
library(ggplot2)
library(cowplot) 
#In the following path settings, please change them to your local paths.
setwd("./Simulation/second simulation")
sourceCpp("./hpcdp_function.cpp", rebuild = TRUE)
n=350
nj=c(150,200)
rho_grid=seq(10^(-2),100,by=0.2)
omega1=0.2
omega2=1/2
seed=1
R=80000
B=40000
Th= 2
set.seed(seed)
c1.true1 <- sample(2, size = nj[1], replace = TRUE, prob = c(omega1, 1 - omega1))
same <- rbinom(nj[1], size = 1, prob = 1/2)
c2.ind1 <- sample(2, size = nj[1], replace = TRUE, prob = c(omega1, 1 - omega1))
c2.true1 <- ifelse(same == 1, c1.true1, c2.ind1)
c1.true2 <- sample(2, size = nj[2], replace = TRUE, prob = c(omega2, 1 - omega2))
same <- rbinom(nj[2], size = 1, prob = 1/2)
c2.ind2 <- sample(2, size = nj[2], replace = TRUE, prob = c(omega2, 1 - omega2))
c2.true2 <- ifelse(same == 1, c1.true2, c2.ind2)
c1.true<-c(c1.true1,c1.true2)
c2.true<-c(c2.true1,c2.true2)

d1<-2
d2<-4
mu_pattern <- function(d) rep(c(1, -1), length.out = d)
theta1 <- rbind(-mu_pattern(d1), mu_pattern(d1))
theta2 <- rbind(mu_pattern(d2)/sqrt(d2), -mu_pattern(d2)/sqrt(d2))
X1 <- X2 <- c()
X1 <- matrix(NA, n, d1)
X2 <- matrix(NA, n, d2)
for (i in 1:n) {
  X1[i, ] <- mvtnorm::rmvnorm(
    1, mean = theta1[c1.true[i], ],
    sigma =  0.64*diag(d1)
  )
  X2[i, ] <- mvtnorm::rmvnorm(
    1, mean = theta2[c2.true[i], ],
    sigma =  0.25*diag(d2)
  )
}
run_chain <- function(seed) {
  
  set.seed(seed)
  gibbs_markov_multivariate(n=nj,
                            X1=X1, X2=X2,
                            mu01=rep(0,d1), sigma01=diag(d1),
                            mu02=rep(0,d2), sigma02=diag(d2),
                            alpha1=1, beta1=1,
                            alpha2=1, beta2=1,
                            K1=5, K2=5,
                            a1=1, b1=1,
                            a2=1, b2=1,
                            rho_grid,
                            R=R)}
output_dir <- paste0("hpcdp_xd_", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(output_dir)
fits <- list()
runtime <- numeric(4)
for (i in 1:4) {
  runtime[i] <- system.time({ fits[[i]] <- run_chain(10000 + 1000*i) })["elapsed"]
}
names(fits) <- paste0("fit", 1:4)
fit1 <- fits$fit1
fit2 <- fits$fit2
fit3 <- fits$fit3
fit4 <- fits$fit4
runtime_table <- data.frame(chain = names(fits), seconds = runtime)
print(runtime_table)
write.csv(runtime_table, file.path(output_dir, "runtime.csv"), row.names = FALSE)
saveRDS(fits, file.path(output_dir, "fits.rds"))

parameters <- c("rho", "gamma1", "gamma2")
keep <- (B + 1):R
colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")

make_traceplot <- function(variable, postburn = TRUE) {
  parameter_label <- switch(variable,
                            rho = expression(rho),
                            gamma1 = expression(gamma[1]),
                            gamma2 = expression(gamma[2]),
                            variable)
  iterations <- if (postburn) keep else 1:R
  df <- do.call(rbind, lapply(names(fits), function(chain) {
    data.frame(iteration = iterations,
               value = as.numeric(fits[[chain]][[variable]])[iterations],
               chain = chain)
  }))
  p <- ggplot(df, aes(iteration, value, color = chain)) +
    geom_line(linewidth = 0.25, alpha = 0.65) +
    scale_color_manual(values = colors) +
    theme_bw() +
    labs(title = parameter_label, x = "Iteration", y = parameter_label, color = "Chain")
  if (!postburn) p <- p + geom_vline(xintercept = B, linetype = "dashed")
  p
}
p_rho <- make_traceplot("rho")
p_gamma1 <- make_traceplot("gamma1")
p_gamma2 <- make_traceplot("gamma2")
p_parameters <- plot_grid(p_rho, p_gamma1, p_gamma2, ncol = 1)
print(p_parameters)
ggsave(file.path(output_dir, "traceplots_postburn.pdf"),
       p_parameters, width = 10, height = 9)
p_full <- plot_grid(plotlist = lapply(parameters, make_traceplot, postburn = FALSE),
                    ncol = 1)
ggsave(file.path(output_dir, "traceplots_full.pdf"),
       p_full, width = 10, height = 9)

diagnostics <- do.call(rbind, lapply(parameters, function(variable) {
  draws <- sapply(fits, function(f) as.numeric(f[[variable]])[keep])
  data.frame(parameter = variable,
             mean = mean(draws), sd = sd(as.vector(draws)),
             Rhat = posterior::rhat(draws),
             ESS_bulk = posterior::ess_bulk(draws),
             ESS_tail = posterior::ess_tail(draws),
             MCSE = posterior::mcse_mean(draws))
}))
print(diagnostics)
write.csv(diagnostics, file.path(output_dir, "diagnostics.csv"), row.names = FALSE)

fit <- fit1
ind <- seq(B + 1, R, by = Th)
c1 <- fit$c1[ind, , drop = FALSE]
c2 <- fit$c2[ind, , drop = FALSE]
psm1 <- mcclust::comp.psm(c1)
psm2 <- mcclust::comp.psm(c2)
c1.minVI <- mcclust.ext::minVI(psm1, c1)$cl
c2.minVI <- mcclust.ext::minVI(psm2, c2)$cl
groups <- split(1:n, rep(seq_along(nj), nj))
ari_table <- do.call(rbind, lapply(seq_along(nj), function(j) {
  idx <- groups[[j]]
  data.frame(group = j,
             ARI_view1 = adjustedRandIndex(c1.true[idx], c1.minVI[idx]),
             ARI_view2 = adjustedRandIndex(c2.true[idx], c2.minVI[idx]))
}))
print(ari_table)
write.csv(ari_table, file.path(output_dir, "ARI_fit1.csv"), row.names = FALSE)
