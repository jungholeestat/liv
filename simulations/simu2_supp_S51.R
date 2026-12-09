
rm(list=ls())

source(file.path("utils", "project_paths.R"))

source(liv_path("utils", "utils.R"))
use_liv_utils("simu2_supp_S51")

out_dir <- liv_results("simulation", "routputs", "simu2_supp_S51")
fig_dir <- liv_results("simulation", "figures")
liv_ensure_dir(out_dir)
liv_ensure_dir(fig_dir)
library(foreach)
library(doParallel)
library(ggplot2)

nsim = 100; n = 20000
alphas = seq(from = 0.02, to = 0.3, by=0.01)  # Probably don't need this. We just use the nonparametric estimates.

beta1 = c(0.2, 0.2, 0.3, -0.1); beta2 = c(0.1, -0.1, 0.1, 0.13); beta_pi = c(0.1, 0.1, -0.1, 0.2)


thre <- 0.1
a.out <- simulate_data_normal(521, 500, beta1, beta2, beta_pi)$a
lb = quantile(a.out, thre)
ub = quantile(a.out, 1-thre)
idx = which(a.out >= lb & a.out <= ub)
a.out <- a.out[idx]
a.out <- a.out[order(a.out)] # There are 400 points right now, maybe too many, can first go with it
# true = 1 +  a*(beta2[1]  - beta2[4]^2*a^2)
true.out = beta2[1] - 3*beta2[4]^2*a.out^2


# plugin_estimates = dr_estimates = smooth_estimates = matrix(0, nrow = nsim, ncol = length(a.out))
bws <- seq(from=0.02, to=3, length.out=100) # potential sets of bandwidth, should fix one before running repeated experiments

set.seed(521)
myCluster <- makeCluster(detectCores()-1, type="FORK")
registerDoParallel(myCluster)
rmses <- foreach(alpha = alphas, .combine = 'cbind') %dopar%{
  plugin_estimates = dr_estimates = smooth_estimates = matrix(0, nrow = nsim, ncol = length(a.out))
  for (sim in 1:nsim){
    dat = simulate_data_normal(sim*2024, n, beta1, beta2, beta_pi)
    y = dat$y; a = dat$a; x = cbind(dat$x.1, dat$x.2, dat$x.3, dat$x.4)
    order_a = order(a)
    
    a = a[order_a]
    y = y[order_a]
    x = x[order_a, ]

    muhat = meanY_hat(beta1, beta2, 5*rnorm(1, n^(-alpha), n^(-alpha)))  # Replace with nonparametric estimates
    # mu2hat = f2_hat(beta1, beta2, rnorm(1, 0, n^(-alphas[alpha])))
    lambdahat = meanA_hat(beta_pi, -0.8, 5*rnorm(1, n^(-alpha), n^(-alpha))) # Replace with nonparametric estimates
    # pi2hat = prob2_hat(beta_pi, -0.8, rnorm(1, 0, n^(-alphas[alpha])))

    plugin_estimates[sim,] = dctseff_plugin_simu(a.out, x, muhat) # Don't need to compute it
    dr_estimates[sim,] = dctseff_simu(y, a, x, muhat, lambdahat, a.out=a.out) # Replace with functions in realdata_utils.R
    smooth_estimates[sim,] <- smooth_est_simu(dat, bws, a.out, muhat, lambdahat, gaussianKernel_deriv)

  }
  c(rmse(true.out, plugin_estimates), rmse(true.out, dr_estimates), rmse(true.out, smooth_estimates)) # Should return derivative estimates, variance estimates, coverage
  # rmses[1,alpha] = rmse(true.out, plugin_estimates)
  # rmses[2,alpha] = rmse(true.out, dr_estimates)
  # rmses[3,alpha] = rmse(true.out, smooth_estimates)
}
stopCluster(myCluster)
write.csv(as.data.frame(rmses), file = file.path(out_dir, paste0("rmse_n", n, ".csv")), row.names = FALSE)


data <- data.frame(
  x = rep(alphas, 3),  
  y = c(t(as.matrix(rmses))),  
  line = rep(c("Plug-in", "LP", "Smooth"), each = length(alphas))  
)

# Plot
p <- ggplot(data, aes(x = x, y = y, color = line, group = line)) +
  geom_line(linewidth = 1) + 
  geom_point(size = 1.5) +   
  labs(x = expression(alpha),
       y = "RMSE",
       color = "Lines") +
  theme_minimal() +  
  theme(
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 16),  
    legend.key.size = unit(1.5, "cm"),        
    plot.title = element_text(hjust = 0.5, size = 16), 
    axis.text = element_text(size = 16),  
    axis.title = element_text(size = 16)  
  )

ggsave(file.path(fig_dir, "FigS1.pdf"), p, width = 7, height = 7)
if (interactive()) print(p)


