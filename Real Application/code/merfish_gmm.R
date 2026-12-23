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
sourceCpp("./code/sampling_pcdp.cpp")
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
X12<-cbind(X1, X2)
n1<-nrow(X1_group1)
n2<-nrow(X1_group2)
n<-c(n1,n2)
print(n)
# initializing clusters
c1.init <- Mclust(X1, G=1:5)$classification
c2.init <- Mclust(X2, G=1:5)$classification
# fitting
R <- 60000
B <- 20000
Th <- 2

fit_dpg1v1<-gibbs_vanilla_multivariate_realdata(n=n1,
                                X=X12[1:n1,1:ncol(X1)],
                                c1.init[1:n1],
                                mu0 = rep(0,ncol(X1)),
                                sigma0 = 16*diag(1,ncol(X1)),
                                alpha=2,
                                beta=10,
                                L=5,
                                R=R)
fit_dpg2v1<-gibbs_vanilla_multivariate_realdata(n=n2,
                                       X=X12[(n1+1):(n1+n2),1:ncol(X1)],
                                       c1.init[(1+n1):(n1+n2)],
                                       mu0 = rep(0,ncol(X1)),
                                       sigma0 = 16*diag(1,ncol(X1)),
                                       alpha=2,
                                       beta=10,
                                       L=5,
                                       R=R)
fit_dpg1v2<-gibbs_vanilla_multivariate_realdata(n=n1,
                                       X=X12[1:n1,(ncol(X1)+1):(ncol(X1)+ncol(X2))],
                                       c2.init[1:n1],
                                       mu0 = c(5,0,0,0,0,0,0,0,0,0),
                                       sigma0 = 25*diag(ncol(X2)),
                                       alpha=2,
                                       beta=1,
                                       L=5,
                                       R=R)
fit_dpg2v2<-gibbs_vanilla_multivariate_realdata(n=n2,
                                       X=X12[(n1+1):(n1+n2),(ncol(X1)+1):(ncol(X1)+ncol(X2))],
                                       c2.init[(n1+1):(n1+n2)],
                                       mu0 = c(5,0,0,0,0,0,0,0,0,0),
                                       sigma0 = 25*diag(ncol(X2)),
                                       alpha=2,
                                       beta=1,
                                       L=5,
                                       R=R)
# burn-in and thinning
c_dpg1v1 <- fit_dpg1v1[-(1:B),]
ind_dpg1v1 <- seq(1, nrow(c_dpg1v1), by = Th)
c_dpg1v1 = c_dpg1v1[ind_dpg1v1,]
# point estimate of c_dpg1v1
psm_dpg1v1 <- mcclust::comp.psm(c_dpg1v1)
mv_dpg1v1 <- mcclust.ext::minVI(psm_dpg1v1,c_dpg1v1)
c_dpg1v1.minVI <- mv_dpg1v1$cl
# burn-in and thinning
c_dpg2v1 <- fit_dpg2v1[-(1:B),]
ind_dpg2v1 <- seq(1, nrow(c_dpg2v1), by = Th)
c_dpg2v1 = c_dpg2v1[ind_dpg2v1,]
# point estimate of c_dpg2v1
psm_dpg2v1 <- mcclust::comp.psm(c_dpg2v1)
mv_dpg2v1 <- mcclust.ext::minVI(psm_dpg2v1,c_dpg2v1)
c_dpg2v1.minVI <- mv_dpg2v1$cl
# burn-in and thinning
c_dpg1v2 <- fit_dpg1v2[-(1:B),]
ind_dpg1v2 <- seq(1, nrow(c_dpg1v2), by = Th)
c_dpg1v2 = c_dpg1v2[ind_dpg1v2,]
# point estimate of c_dpg1v2
psm_dpg1v2 <- mcclust::comp.psm(c_dpg1v2)
mv_dpg1v2 <- mcclust.ext::minVI(psm_dpg1v2,c_dpg1v2)
c_dpg1v2.minVI <- mv_dpg1v2$cl
# burn-in and thinning
c_dpg2v2 <- fit_dpg2v2[-(1:B),]
ind_dpg2v2 <- seq(1, nrow(c_dpg2v2), by = Th)
c_dpg2v2 = c_dpg2v2[ind_dpg2v2,]
# point estimate of c_dpg2v2
psm_dpg2v2 <- mcclust::comp.psm(c_dpg2v2)
mv_dpg2v2 <- mcclust.ext::minVI(psm_dpg2v2,c_dpg2v2)
c_dpg2v2.minVI <- mv_dpg2v2$cl

ARI_C1_C2_g1_dp <- adjustedRandIndex(c_dpg1v1.minVI, c_dpg1v2.minVI)
print(ARI_C1_C2_g1_dp)
ARI_C1_g1_dp <- adjustedRandIndex(domain1, c_dpg1v1.minVI)
ARI_C2_g1_dp <- adjustedRandIndex(y1, c_dpg1v2.minVI)

ARI_C1_C2_g2_dp <- adjustedRandIndex(c_dpg2v1.minVI, c_dpg2v2.minVI)
print(ARI_C1_C2_g2_dp)
ARI_C1_g2_dp <- adjustedRandIndex(domain2, c_dpg2v1.minVI)
ARI_C2_g2_dp <- adjustedRandIndex(y2, c_dpg2v2.minVI)
print("Result of group1")
print(ARI_C1_g1_dp)
print(ARI_C2_g1_dp)
print("Result of group2")
print(ARI_C1_g2_dp)
print(ARI_C2_g2_dp)
print(length(unique(c_dpg1v1.minVI)))
print(length(unique(c_dpg2v1.minVI)))
print(length(unique(c_dpg1v2.minVI)))
print(length(unique(c_dpg2v2.minVI)))