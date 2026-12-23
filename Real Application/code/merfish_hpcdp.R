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

fit<-gibbs_markov_multivariate_realdata_sigma(n,
                                        X1, X2,
                                        c1.init, c2.init,
                                        mu01=c(0,0),
                                        sigma01=16*diag(ncol(X1)),
                                        mu02=c(5,0,0,0,0,0,0,0,0,0),
                                        sigma02=25*diag(ncol(X2)),
                                        alpha1=2,
                                        beta1=10,
                                        alpha2=2,
                                        beta2=1,
                                        K1=5, K2=5,
                                        a1=1,b1=1,
                                        a2=1, b2=1,
                                        rho_grid= seq(10^(-2),100,by=0.5),
                                        R,B)

# burn-in and thinning
rho_hpcdp <- fit$rho[-(1:B)]
c1_hpcdp <- fit$c1[-(1:B),]
c2_hpcdp <- fit$c2[-(1:B),]
ind <- seq(1, length(rho_hpcdp), by = Th)
rho_hpcdp <- rho_hpcdp[ind]
c1_hpcdp = c1_hpcdp[ind,]
c2_hpcdp = c2_hpcdp[ind,]
# point estimate of c1
psm1_hpcdp <- mcclust::comp.psm(c1_hpcdp)
mv1_hpcdp <- mcclust.ext::minVI(psm1_hpcdp,c1_hpcdp)
c1.minVI <- mv1_hpcdp$cl
# point estimate of c2
psm2_hpcdp <- mcclust::comp.psm(c2_hpcdp)
mv2_hpcdp <- mcclust.ext::minVI(psm2_hpcdp,c2_hpcdp)
c2.minVI <- mv2_hpcdp$cl
ARI_C1_C2_g1_hpcdp <- adjustedRandIndex(c2.minVI[1:n1], c1.minVI[1:n1])
print(ARI_C1_C2_g1_hpcdp)
ARI_C1_g1_hpcdp <- adjustedRandIndex(domain1, c1.minVI[1:n1])
ARI_C2_g1_hpcdp <- adjustedRandIndex(y1, c2.minVI[1:n1])

ARI_C1_C2_g2_hpcdp <- adjustedRandIndex(c2.minVI[(n1+1):(n1+n2)], c1.minVI[(n1+1):(n1+n2)])
print(ARI_C1_C2_g2_hpcdp)
ARI_C1_g2_hpcdp <- adjustedRandIndex(domain2, c1.minVI[(n1+1):(n1+n2)])
ARI_C2_g2_hpcdp <- adjustedRandIndex(y2, c2.minVI[(n1+1):(n1+n2)])

print("Result of group1")
print(ARI_C1_g1_hpcdp)
print(ARI_C2_g1_hpcdp)
print("Result of group2")
print(ARI_C1_g2_hpcdp)
print(ARI_C2_g2_hpcdp)
print(length(unique(c2.minVI[1:n1])))
print(length(unique(c2.minVI[(n1+1):(n1+n2)])))
print(length(unique(c1.minVI[1:n1])))
print(length(unique(c1.minVI[(n1+1):(n1+n2)])))