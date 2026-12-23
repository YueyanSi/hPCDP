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

a.clic <- Sys.time()
fit_1<-grid_gibbs_realdata_pcdp(n=n1, X1[1:n1,], X2[1:n1,],
                                c1 = c1.init[1:n1],
                                c2 = c2.init[1:n1],
                                gamma1=1, gamma2=1,
                                mu01=c(0,0),
                                sigma01=16*diag(ncol(X1)),
                                mu02=c(5,0,0,0,0,0,0,0,0,0),
                                sigma02=25*diag(ncol(X2)),
                                alpha1=2,
                                beta1=10,
                                alpha2=2,
                                beta2=1,
                                L1=5, L2=5,
                                rho_grid= seq(10^(-2),100,by=0.5),
                                R=R)

fit_2<-grid_gibbs_realdata_pcdp(n=n2, X1[(n1+1):(n1+n2),], X2[(n1+1):(n1+n2),],
                                c1 = c1.init[(n1+1):(n1+n2)],
                                c2 = c2.init[(n1+1):(n1+n2)],
                             gamma1=1, gamma2=1,
                             mu01=c(0,0),
                             sigma01=16*diag(ncol(X1)),
                             mu02=c(5,0,0,0,0,0,0,0,0,0),
                             sigma02=25*diag(ncol(X2)),
                             alpha1=2,
                             beta1=10,
                             alpha2=2,
                             beta2=1,
                             L1=5, L2=5,
                             rho_grid= seq(10^(-2),100,by=0.5),
                             R=R)

# burn-in and thinning
rho1 <- fit_1$rho[-(1:B)]
c1_group1 <- fit_1$c1[-(1:B),]
c2_group1 <- fit_1$c2[-(1:B),]
ind1 <- seq(1, length(rho1), by = Th)
rho1 <- rho1[ind1]
c1_group1 = c1_group1[ind1,]
c2_group1 = c2_group1[ind1,]
psm1_group1 <- mcclust::comp.psm(c1_group1)
mv1_group1 <- mcclust.ext::minVI(psm1_group1,c1_group1)
c1.minVI.group1 <- mv1_group1$cl
psm2_group1 <- mcclust::comp.psm(c2_group1)
mv2_group1 <- mcclust.ext::minVI(psm2_group1,c2_group1)
c2.minVI.group1 <- mv2_group1$cl
ARI_C1_C2_group1 <- adjustedRandIndex(c2.minVI.group1, c1.minVI.group1)
print(ARI_C1_C2_group1)
ARI_C1_group1 <- adjustedRandIndex(domain1, c1.minVI.group1)
ARI_C2_group1 <- adjustedRandIndex(y1, c2.minVI.group1)

# burn-in and thinning
rho2 <- fit_2$rho[-(1:B)]
c1_group2 <- fit_2$c1[-(1:B),]
c2_group2 <- fit_2$c2[-(1:B),]
ind2 <- seq(1, length(rho2), by = Th)
rho2 <- rho2[ind2]
c1_group2 = c1_group2[ind2,]
c2_group2 = c2_group2[ind2,]
psm1_group2 <- mcclust::comp.psm(c1_group2)
mv1_group2 <- mcclust.ext::minVI(psm1_group2,c1_group2)
c1.minVI.group2 <- mv1_group2$cl
psm2_group2 <- mcclust::comp.psm(c2_group2)
mv2_group2 <- mcclust.ext::minVI(psm2_group2,c2_group2)
c2.minVI.group2 <- mv2_group2$cl
ARI_C1_C2_group2 <- adjustedRandIndex(c2.minVI.group2, c1.minVI.group2)
print(ARI_C1_C2_group2)
ARI_C1_group2 <- adjustedRandIndex(domain2, c1.minVI.group2)
ARI_C2_group2 <- adjustedRandIndex(y2, c2.minVI.group2)

print("Result of group1")
print(ARI_C1_group1)
print(ARI_C2_group1)
print("Result of group2")
print(ARI_C1_group2)
print(ARI_C2_group2)
print(length(unique(c1.minVI.group1)))
print(length(unique(c2.minVI.group1)))
print(length(unique(c1.minVI.group2)))
print(length(unique(c2.minVI.group2)))