# Compute posterior means and display posterior distributions using boxplots.
gam1_hpcdp <- fit$gam1[-(1:B)]
gam1_hpcdp <- gam1_hpcdp[ind]
gam2_hpcdp <- fit$gam2[-(1:B)]
gam2_hpcdp <- gam2_hpcdp[ind]
print(rho_hpcdp)
post_samples <- list(
  rho = rho_hpcdp,
  gam1  = gam1_hpcdp,
  gam2  = gam2_hpcdp
)

post_means <- vapply(post_samples, mean, numeric(1))
print(post_means)

boxplot(post_samples,
        xlab = "Parameter",
        ylab = "Value",
        main = expression("Posterior samples of parameters in hPCDP"))