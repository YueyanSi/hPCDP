require(Rcpp)
require(RcppArmadillo)
require(mclust)
require(mcclust)
require(mcclust.ext)
library(clue)
#In the following path settings, please change them to your local paths.
setwd("./Simulation/first simulation")
sourceCpp("./hpcdp_function.cpp")
Rcpp::sourceCpp("./sampling_pcdp.cpp", rebuild = TRUE)
require(dirichletprocess)
nj <- c(150, 100)
n <- sum(nj)
rho_grid <- seq(1e-2, 100, by = 0.5)
omega1 <- 1/2
omega2 <- 0.2
eta <- sqrt(0.45)
n_rep <- 20
R=60000
B=20000
Th= 2

output_dir <- paste0('hpcdp_1d_rep_', format(Sys.time(), '%Y%m%d_%H%M%S'))
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
ari_results <- NULL
for (rep_id in seq_len(n_rep)) {
  data_seed <- 1000 + rep_id - 1L
  set.seed(data_seed)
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
  cmat <- rbind(c1.true, c2.true)
  theta2 <- c(1,-1)
  theta1 <- c(-1,1)
  X1 <- X2 <- c()
  for (i in 1:n) {
    X1[i] <- rnorm(n=1, mean = theta1[c1.true[i]], sqrt(0.25))
    X2[i] <- rnorm(n=1, mean = theta2[c2.true[i]], eta)
  }
  X <- cbind(X1,X2)
  #view-specific hdp
  fit_hdp1<-gibbs_hdp_univariate(X1,
                                 nj,
                                 gam=1,
                                 rho_grid,
                                 mu0=0,
                                 sigma0=1,
                                 alpha=1,
                                 beta=1,
                                 L=5,
                                 R=R) 
  fit_hdp2<-gibbs_hdp_univariate(X2,
                                 nj,
                                 gam=1,
                                 rho_grid,
                                 mu0=0,
                                 sigma0=1,
                                 alpha=1,
                                 beta=1,
                                 L=5,
                                 R=R)  
  #hpcdp
  fit <- grid_gibbs(n=nj, X=X,
                    mu01=0,sigma01=1,
                    mu02=0,sigma02=1,
                    alpha1=1,
                    beta1=1,
                    alpha2=1,
                    beta2=1,
                    a1=1, b1=1,
                    a2=1, b2=1,
                    K1=5, K2=5,
                    rho_grid,
                    R=R)
  #separate pcdps
  fit1_pcdp<-grid_gibbs_markov(nj[1],
                                       X[1:nj[1],],
                                       gamma1=1, gamma2=1,
                                       mu01=0, sigma01=1,
                                       mu02=0, sigma02=1,                        
                                       alpha1=1, beta1=1,
                                       alpha2=1, beta2=1,
                                       L1=5, L2=5,
                                       rho_grid,
                                       R=R)
  fit2_pcdp<-grid_gibbs_markov(nj[2],
                                       X[(nj[1]+1):n,],
                                       gamma1=1, gamma2=1,
                                       mu01=0, sigma01=1,
                                       mu02=0, sigma02=1,                  
                                       alpha1=1, beta1=1,
                                       alpha2=1, beta2=1,
                                       L1=5, L2=5,
                                       rho_grid,
                                       R=R)
  #pooled pcdp
  fit_pool_pcdp <- grid_gibbs_markov(n, X,
                                      gamma1=1, gamma2=1,
                                      mu01=0, sigma01=1,
                                      mu02=0, sigma02=1,
                                      alpha1=1, beta1=1,
                                      alpha2=1, beta2=1,
                                      L1=5, L2=5, rho_grid, R=R)


  # burn-in and thinning
  rho <- fit$rho[-(1:B)]
  c1 <- fit$c1[-(1:B),]
  c2 <- fit$c2[-(1:B),]
  ind <- seq(1, nrow(c1), by = Th)
  rho <- rho[ind]
  c1 = c1[ind,]
  c2 = c2[ind,]
  nu <- 1/(rho+1)

  rho_pcdp1 <- fit1_pcdp$rho[-(1:B)]
  c1_pcdp1 <- fit1_pcdp$c1[-(1:B),]
  c2_pcdp1 <- fit1_pcdp$c2[-(1:B),]
  ind_pcdp1 <- seq(1, nrow(c1_pcdp1), by = Th)
  rho_pcdp1 <- rho_pcdp1[ind_pcdp1]
  c1_pcdp1 = c1_pcdp1[ind_pcdp1,]
  c2_pcdp1 = c2_pcdp1[ind_pcdp1,]
  psm1_pcdp1 <- mcclust::comp.psm(c1_pcdp1)
  mv1_pcdp1 <- mcclust.ext::minVI(psm1_pcdp1,c1_pcdp1)
  c1.pcdp1 <- mv1_pcdp1$cl
  psm2_pcdp1 <- mcclust::comp.psm(c2_pcdp1)
  mv2_pcdp1 <- mcclust.ext::minVI(psm2_pcdp1,c2_pcdp1)
  c2.pcdp1 <- mv2_pcdp1$cl

  rho_pcdp2 <- fit2_pcdp$rho[-(1:B)]
  c1_pcdp2 <- fit2_pcdp$c1[-(1:B),]
  c2_pcdp2 <- fit2_pcdp$c2[-(1:B),]
  ind_pcdp2 <- seq(1, nrow(c1_pcdp2), by = Th)
  rho_pcdp2 <- rho_pcdp2[ind_pcdp2]
  c1_pcdp2 = c1_pcdp2[ind_pcdp2,]
  c2_pcdp2 = c2_pcdp2[ind_pcdp2,]
  psm1_pcdp2 <- mcclust::comp.psm(c1_pcdp2)
  mv1_pcdp2 <- mcclust.ext::minVI(psm1_pcdp2,c1_pcdp2)
  c1.pcdp2<- mv1_pcdp2$cl
  psm2_pcdp2 <- mcclust::comp.psm(c2_pcdp2)
  mv2_pcdp2 <- mcclust.ext::minVI(psm2_pcdp2,c2_pcdp2)
  c2.pcdp2 <- mv2_pcdp2$cl
  c1.pcdp=c(c1.pcdp1,c1.pcdp2)
  c2.pcdp=c(c2.pcdp1,c2.pcdp2)

  c1_pool <- fit_pool_pcdp$c1[-(1:B), , drop=FALSE]
  c2_pool <- fit_pool_pcdp$c2[-(1:B), , drop=FALSE]
  c1_pool <- c1_pool[seq(1, nrow(c1_pool), by=Th), , drop=FALSE]
  c2_pool <- c2_pool[seq(1, nrow(c2_pool), by=Th), , drop=FALSE]
  c1.pool <- mcclust.ext::minVI(mcclust::comp.psm(c1_pool), c1_pool)$cl
  c2.pool <- mcclust.ext::minVI(mcclust::comp.psm(c2_pool), c2_pool)$cl

  c1_hdp <- fit_hdp1$c[-(1:B), , drop=FALSE]
  ind_hdp1 <- seq(1, nrow(c1_hdp), by=Th)
  c1_hdp <- c1_hdp[ind_hdp1, , drop=FALSE]
  psm1_hdp <- mcclust::comp.psm(c1_hdp)
  mv1_hdp <- mcclust.ext::minVI(psm1_hdp, c1_hdp)
  c1.hdp <- mv1_hdp$cl
  
  c2_hdp <- fit_hdp2$c[-(1:B), , drop=FALSE]
  ind_hdp2 <- seq(1, nrow(c2_hdp), by=Th)
  c2_hdp <- c2_hdp[ind_hdp2, , drop=FALSE]
  psm2_hdp <- mcclust::comp.psm(c2_hdp)
  mv2_hdp <- mcclust.ext::minVI(psm2_hdp, c2_hdp)
  c2.hdp <- mv2_hdp$cl
  # point estimate
  psm1 <- mcclust::comp.psm(c1)
  mv1 <- mcclust.ext::minVI(psm1,c1)
  c1.minVI <- mv1$cl
  c1.gmm1 <- Mclust(X1[1:nj[1]], G=1:5)$classification
  c2.gmm1 <- Mclust(X2[1:nj[1]], G=1:5)$classification
  c1.gmm2 <- Mclust(X1[(nj[1]+1):n], G=1:5)$classification
  c2.gmm2 <- Mclust(X2[(nj[1]+1):n], G=1:5)$classification
  psm2 <- mcclust::comp.psm(c2)
  mv2 <- mcclust.ext::minVI(psm2,c2)
  c2.minVI <- mv2$cl
  # Calculate ARI for all methods, groups, and views
  methods <- list(
    hPCDP = list(c1.minVI, c2.minVI),
    Pooled_PCDP = list(c1.pool, c2.pool),
    Separate_PCDP = list(c1.pcdp, c2.pcdp),
    HDP = list(c1.hdp, c2.hdp),
    GMM = list(c(c1.gmm1, c1.gmm2),
               c(c2.gmm1, c2.gmm2))
  )
  
  idx_groups <- list(
    seq_len(nj[1]),
    nj[1] + seq_len(nj[2])
  )
  
  rep_ari <- do.call(rbind, lapply(names(methods), function(method) {
    do.call(rbind, lapply(seq_along(idx_groups), function(j) {
      ix <- idx_groups[[j]]
      data.frame(
        replication = rep_id,
        data_seed = data_seed,
        method = method,
        group = paste0('group', j),
        view = c('view1', 'view2'),
        ARI = c(
          adjustedRandIndex(c1.true[ix], methods[[method]][[1]][ix]),
          adjustedRandIndex(c2.true[ix], methods[[method]][[2]][ix])
        )
      )
    }))
  }))
  
  ari_results <- rbind(ari_results, rep_ari)
  
  write.csv(
    ari_results,
    file.path(output_dir, 'ARI_all_replications.csv'),
    row.names = FALSE
  )
  
  message('Finished independent dataset ', rep_id, '/', n_rep)
}

ari_summary <- aggregate(ARI ~ method + group + view, data=ari_results,
                         FUN=function(x) c(mean=mean(x), sd=sd(x), n=length(x)))
ari_summary <- do.call(data.frame, ari_summary)
write.csv(ari_summary, file.path(output_dir, 'ARI_summary.csv'), row.names=FALSE)
print(ari_summary)
