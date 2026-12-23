require(Rcpp)
require(RcppArmadillo)
require(mclust)
require(mcclust)
require(mcclust.ext)
library(clue)
#In the following path settings, please change them to your local paths.
setwd("./Simulation/first simulation")
sourceCpp("./hpcdp_function.cpp")
sourceCpp("./sampling_pcdp.cpp")
require(dirichletprocess)
n=250
nj=c(150,100)
rho_grid=seq(10^(-2),100,by=0.2)
omega1=1/2
omega2=0.2
seed=1
R=60000
B=20000
Th= 2
eta = sqrt(0.45)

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
  u <- runif(1)
  X1[i] <- rnorm(n=1, mean = theta1[c1.true[i]], sqrt(0.25))
  X2[i] <- rnorm(n=1, mean = theta2[c2.true[i]], eta)
}
X <- cbind(X1,X2)
a.clic <- Sys.time()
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
#pcdp
fit1_pcdp<-grid_gibbs_markov(nj[1],
                                     X[1:nj[1],],
                                     gamma1=1, gamma2=1,
                                     mu01=0, sigma01=1,
                                     mu02=0, sigma02=1,                        alpha1=1, beta1=1,
                                     alpha2=1, beta2=1,
                                     L1=5, L2=5,
                                     rho_grid,
                                     R=R)
fit2_pcdp<-grid_gibbs_markov(nj[2],
                                     X[(nj[1]+1):n,],
                                     gamma1=1, gamma2=1,
                                     mu01=0, sigma01=1,
                                     mu02=0, sigma02=1,                  alpha1=1, beta1=1,
                                     alpha2=1, beta2=1,
                                     L1=5, L2=5,
                                     rho_grid,
                                     R=R)
#dp
fit_dp1<-gibbs_vanilla_multivariate(nj[1], 
                                    X[1:nj[1],],
                                    gam=1,
                                    mu0=c(0,0), sigma0=diag(2),
                                    alpha=1, beta=1,
                                    L=5, R=R)
fit_dp2<-gibbs_vanilla_multivariate(nj[2], 
                                    X[(nj[1]+1):n,],
                                    gam=1,
                                    mu0=c(0,0), sigma0=diag(2),
                                    alpha=1, beta=1,
                                    L=5, R=R)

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

c1_dp1 <- fit_dp1[-(1:B),]
ind_dp1 <- seq(1, nrow(c1_dp1), by = Th)
c1_dp1 = c1_dp1[ind_dp1,]
psm1_dp1 <- mcclust::comp.psm(c1_dp1)
mv1_dp1 <- mcclust.ext::minVI(psm1_dp1,c1_dp1)
c1.dp1<- mv1_dp1$cl
c2.dp1 <- c1.dp1

c1_dp2 <- fit_dp2[-(1:B),]
ind_dp2 <- seq(1, nrow(c1_dp2), by = Th)
c1_dp2 = c1_dp2[ind_dp2,]
psm1_dp2 <- mcclust::comp.psm(c1_dp2)
mv1_dp2 <- mcclust.ext::minVI(psm1_dp2,c1_dp2)
c1.dp2<- mv1_dp2$cl
c2.dp2 <- c1.dp2

#point estimate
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
b.clic <- Sys.time()
t.clic <- round(as.numeric(difftime(b.clic,a.clic,units="secs")),3)
ARI_C1_VI_group1 <- adjustedRandIndex(c1.true[1:nj[1]], c1.minVI[1:nj[1]])
ARI_C2_VI_group1 <- adjustedRandIndex(c2.true[1:nj[1]], c2.minVI[1:nj[1]])
ARI_C1_gmm_group1 <- adjustedRandIndex(c1.true[1:nj[1]], c1.gmm1)
ARI_C2_gmm_group1 <- adjustedRandIndex(c2.true[1:nj[1]], c2.gmm1)
ARI_C1_pcdp_group1 <- adjustedRandIndex(c1.true[1:nj[1]], c1.pcdp1)
ARI_C2_pcdp_group1 <- adjustedRandIndex(c2.true[1:nj[1]], c2.pcdp1)
ARI_C1_dp_group1 <- adjustedRandIndex(c1.true[1:nj[1]], c1.dp1)
ARI_C2_dp_group1 <- adjustedRandIndex(c2.true[1:nj[1]], c2.dp1)
print("Result of VI loss of hpcdp of group1")
print(ARI_C1_VI_group1)
print(ARI_C2_VI_group1)
print("Result of pcdp of group1")
print(ARI_C1_pcdp_group1)
print(ARI_C2_pcdp_group1)
print("Result of gmm of group1")
print(ARI_C1_gmm_group1)
print(ARI_C2_gmm_group1)
print("Result of dp of group1")
print(ARI_C1_dp_group1)
print(ARI_C2_dp_group1)

ARI_C1_VI_group2 <- adjustedRandIndex(c1.true[(nj[1]+1):n], c1.minVI[(nj[1]+1):n])
ARI_C2_VI_group2 <- adjustedRandIndex(c2.true[(nj[1]+1):n], c2.minVI[(nj[1]+1):n])
ARI_C1_gmm_group2 <- adjustedRandIndex(c1.true[(nj[1]+1):n], c1.gmm2)
ARI_C2_gmm_group2 <- adjustedRandIndex(c2.true[(nj[1]+1):n], c2.gmm2)
ARI_C1_pcdp_group2 <- adjustedRandIndex(c1.true[(nj[1]+1):n], c1.pcdp2)
ARI_C2_pcdp_group2 <- adjustedRandIndex(c2.true[(nj[1]+1):n], c2.pcdp2)
ARI_C1_dp_group2 <- adjustedRandIndex(c1.true[(nj[1]+1):n], c1.dp2)
ARI_C2_dp_group2 <- adjustedRandIndex(c2.true[(nj[1]+1):n], c2.dp2)
print("Result of VI loss of hpcdp of group2")
print(ARI_C1_VI_group2)
print(ARI_C2_VI_group2)
print("Result of pcdp of group2")
print(ARI_C1_pcdp_group2)
print(ARI_C2_pcdp_group2)
print("Result of gmm of group2")
print(ARI_C1_gmm_group2)
print(ARI_C2_gmm_group2)
print("Result of dp of group2")
print(ARI_C1_dp_group2)
print(ARI_C2_dp_group2)