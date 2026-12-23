library(Rcpp)
library(RcppArmadillo)
library(mclust)
library(mcclust)
library(mcclust.ext)
library(mvtnorm)
#In the following path settings, please change them to your local paths.
setwd("./Simulation/second simulation")
sourceCpp("./hpcdp_function.cpp")
sourceCpp("./sampling_pcdp.cpp")

n1_values <- c(50,100,150)
n2 <- 200
d1 <- 2
d2_values <- c(2, 4, 8)
omega1 <- 0.2
omega2 <- 0.5
n_rep <- 20
R <- 80000
B <- 40000
Th <- 2
K1 <- K2 <- 5
rho_grid <- seq(1e-2, 100, by = 0.2)
methods_order <- c("hPCDP", "Pooled_PCDP", "Separate_PCDP", "HDP", "GMM")
output_dir <- paste0("hpcdp_xd_rep_", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

generate_data <- function(nj, d1, d2) {
  n <- sum(nj)
  generate_labels <- function(nj, omega) {
    c1 <- sample(2, nj, replace = TRUE, prob = c(omega, 1-omega))
    same <- rbinom(nj, 1, 1/2)
    c2_ind <- sample(2, nj, replace = TRUE, prob = c(omega, 1-omega))
    c2 <- ifelse(same == 1, c1, c2_ind)
    list(c1=c1, c2=c2)
  }
  lab1 <- generate_labels(nj[1], omega1)
  lab2 <- generate_labels(nj[2], omega2)
  c1.true <- c(lab1$c1, lab2$c1)
  c2.true <- c(lab1$c2, lab2$c2)
  mu_pattern <- function(d) rep(c(1, -1), length.out = d)
  theta1 <- rbind(-mu_pattern(d1), mu_pattern(d1))
  theta2 <- rbind(mu_pattern(d2)/sqrt(d2), -mu_pattern(d2)/sqrt(d2))
  X1 <- matrix(NA_real_, n, d1)
  X2 <- matrix(NA_real_, n, d2)
  for (i in seq_len(n)) {
    X1[i, ] <- mvtnorm::rmvnorm(1, theta1[c1.true[i], ], 0.64*diag(d1))
    X2[i, ] <- mvtnorm::rmvnorm(1, theta2[c2.true[i], ], 0.25*diag(d2))
  }
  list(X1=X1, X2=X2, c1.true=c1.true, c2.true=c2.true)
}

minvi_labels <- function(draws, n_expected) {
  draws <- draws[seq.int(B+1L, R, by=Th), , drop=FALSE]
  mcclust.ext::minVI(mcclust::comp.psm(draws), draws)$cl
}

ari_results <- NULL
runtime_results <- NULL

for (d2 in d2_values) {
  for (n1 in n1_values) {
    nj <- c(n1, n2)
    n <- sum(nj)
    ix1 <- seq_len(nj[1])
    ix2 <- nj[1] + seq_len(nj[2])
    idx_groups <- list(ix1, ix2)
    for (rep_id in seq_len(n_rep)) {
      data_seed <- 10000 + 1000*d2 + 10*n1 + rep_id
      set.seed(data_seed)
      dat <- generate_data(nj, d1, d2)
      X1 <- dat$X1
      X2 <- dat$X2
      c1.true <- dat$c1.true
      c2.true <- dat$c2.true
      t0 <- proc.time()[["elapsed"]]
      message(sprintf("d2=%d, n2=%d, replication=%d/%d", d2,n2,rep_id,n_rep))
      #hPCDP
      fit <- gibbs_markov_multivariate(
        n=nj, X1=X1, X2=X2,
        mu01=rep(0,d1), sigma01=diag(d1),
        mu02=rep(0,d2), sigma02=diag(d2),
        alpha1=1, beta1=1, alpha2=1, beta2=1,
        K1=K1, K2=K2, a1=1, b1=1, a2=1, b2=1,
        rho_grid, R=R)
      hpcdp_c1 <- minvi_labels(fit$c1, n)
      hpcdp_c2 <- minvi_labels(fit$c2, n)
      rm(fit)
      #Separate PCDPs
      pcdp_fits <- lapply(idx_groups, function(ix) {
        gibbs_markov_multivariate_pcdp(
          length(ix), X1[ix,,drop=FALSE], X2[ix,,drop=FALSE],
          gamma1=1, gamma2=1,
          mu01=rep(0,d1), sigma01=diag(d1),
          mu02=rep(0,d2), sigma02=diag(d2),
          alpha1=1, beta1=1, alpha2=1, beta2=1,
          L1=K1, L2=K2, rho_grid, R=R)
      })
      separate_c1 <- unlist(Map(function(f,ix) minvi_labels(f$c1, length(ix)), pcdp_fits, idx_groups))
      separate_c2 <- unlist(Map(function(f,ix) minvi_labels(f$c2, length(ix)), pcdp_fits, idx_groups))
      rm(pcdp_fits)

      # Pooled PCDP
      pooled_fit <- gibbs_markov_multivariate_pcdp(
        n, X1, X2, gamma1=1, gamma2=1,
        mu01=rep(0,d1), sigma01=diag(d1),
        mu02=rep(0,d2), sigma02=diag(d2),
        alpha1=1, beta1=1, alpha2=1, beta2=1,
        L1=K1, L2=K2, rho_grid, R=R)
      pooled_c1 <- minvi_labels(pooled_fit$c1, n)
      pooled_c2 <- minvi_labels(pooled_fit$c2, n)
      rm(pooled_fit)

      #View-specific HDPs
      fit_hdp1 <- gibbs_hdp_multivariate_sim(
        X=X1, group_n=as.numeric(nj), gam=1, rho_grid=rho_grid,
        mu0=rep(0,d1), sigma0=diag(d1), alpha=1, beta=1, L=5, R=R)
      fit_hdp2 <- gibbs_hdp_multivariate_sim(
        X=X2, group_n=as.numeric(nj), gam=1, rho_grid=rho_grid,
        mu0=rep(0,d2), sigma0=diag(d2), alpha=1, beta=1, L=5, R=R)
      hdp_c1 <- minvi_labels(fit_hdp1$c, n)
      hdp_c2 <- minvi_labels(fit_hdp2$c, n)
      rm(fit_hdp1, fit_hdp2)

      # Separate Gaussian mixture model
      gmm_c1 <- unlist(lapply(idx_groups, function(ix)
        mclust::Mclust(X1[ix,,drop=FALSE], G=1:5)$classification))
      gmm_c2 <- unlist(lapply(idx_groups, function(ix)
        mclust::Mclust(X2[ix,,drop=FALSE], G=1:5)$classification))

      methods <- list(
        hPCDP=list(hpcdp_c1,hpcdp_c2),
        Pooled_PCDP=list(pooled_c1,pooled_c2),
        Separate_PCDP=list(separate_c1,separate_c2),
        HDP=list(hdp_c1,hdp_c2),
        GMM=list(gmm_c1,gmm_c2))
      rep_ari <- do.call(rbind, lapply(methods_order, function(method) {
        do.call(rbind, lapply(seq_along(idx_groups), function(j) {
          ix <- idx_groups[[j]]
          data.frame(n1=n1,n2=n2,d1=d1,d2=d2,
                     replication=rep_id,data_seed=data_seed,method=method,
                     group=paste0("group",j),view=c("view1","view2"),
                     ARI=c(mclust::adjustedRandIndex(c1.true[ix],methods[[method]][[1]][ix]),
                           mclust::adjustedRandIndex(c2.true[ix],methods[[method]][[2]][ix])))
        }))
      }))
      ari_results <- rbind(ari_results, rep_ari)
      runtime_results <- rbind(runtime_results,
        data.frame(n1=n1,n2=n2,d1=d1,d2=d2,replication=rep_id,
                   elapsed_seconds=proc.time()[["elapsed"]]-t0))
      write.csv(ari_results, file.path(output_dir,"ARI_all_replications.csv"), row.names=FALSE)
      write.csv(runtime_results, file.path(output_dir,"runtime_all_replications.csv"), row.names=FALSE)
      rm(methods)
      gc()
    }
  }
}

ari_summary <- aggregate(ARI ~ n1+n2+d1+d2+method+group+view,
                         data=ari_results,
                         FUN=function(x) c(mean=mean(x),sd=sd(x),n=length(x)))
ari_summary <- do.call(data.frame, ari_summary)
write.csv(ari_summary, file.path(output_dir,"ARI_summary.csv"),row.names=FALSE)
print(ari_summary)

capture.output(sessionInfo(), file=file.path(output_dir,"sessionInfo.txt"))
message("Saved in: ",normalizePath(output_dir))
