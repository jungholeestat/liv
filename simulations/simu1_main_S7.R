rm(list=ls())

source(file.path("utils", "project_paths.R"))

library(foreach)
library(doParallel)
library(ggplot2)

utils_file <- liv_path("utils", "utils.R")
source(utils_file)
use_liv_utils("simu1_main_S7")

out_dir <- liv_results("simulations", "simu1_main_S7")
liv_ensure_dir(out_dir)

alphas = seq(from = 0.01, to = 0.3, by=0.01)
nsim = 100
n_values = c(5000, 20000)
beta = c(0.2, 0.2, 0.3, -0.1)

# As in the original simu6.R, evaluate RMSE over the central 80% of the
# marginal instrument distribution.
thre <- 0.1
z.out <- simulate_data(521, beta, 500)$z
lb = quantile(z.out, thre)
ub = quantile(z.out, 1-thre)
idx = which(z.out >= lb & z.out <= ub)
z.out <- sort(z.out[idx])

# Optional extra speed-up with only a very small change to the numerical RMSE
# integration grid:
# z.out <- seq(lb, ub, length.out=100)

true_num.out <- z.out^2 - 0.5*z.out
true_den.out <- rep(1, length(z.out))
true.out <- true_num.out/true_den.out
psi_true <- 1/6

# Keep the original parallel setup. If RAM pressure is high, cap this at 4--6
# workers; the optimized inner loops make that much less costly.
n_workers <- max(1, detectCores()-1)
myCluster = makeCluster(n_workers, type="PSOCK")
registerDoParallel(myCluster)
clusterExport(myCluster, "utils_file")

clusterEvalQ(myCluster, {
  library(foreach)
  library(doParallel)
  library(MASS)
  library(KernSmooth)
  source(utils_file)
  use_liv_utils("simu1_main_S7", envir = .GlobalEnv)
})

rmse_results = list()
t0 = proc.time()[3]

for (n in n_values) {
  message('Running n = ', n)

  rmses = foreach(alpha = alphas, .combine = 'cbind') %dopar%{
    spliv_estimates = npliv_lp_estimates = npliv_smooth_estimates =
      matrix(0, nrow=nsim, ncol=length(z.out))

    for (i in 1:nsim){
      dat = simulate_data(i*666, beta, n)
      y = dat$y
      a = dat$a
      x = as.matrix(dat[, c('x.1','x.2','x.3','x.4')])
      z = dat$z

      order_z = order(z)
      a = a[order_z]
      y = y[order_z]
      x = x[order_z, , drop=FALSE]
      z = z[order_z]

      # Delta_pi, Delta_lambda, Delta_mu ~ N(n^{-alpha}, n^{-2 alpha}),
      # independently across nuisance functions.
      delta_pi = rnorm(1, n^(-alpha), n^(-alpha))
      delta_pi = max(-1, min(1, delta_pi))
      delta_lambda = rnorm(1, n^(-alpha), n^(-alpha))
      delta_mu = rnorm(1, n^(-alpha), n^(-alpha))

      pihat = pi_hat(delta_pi)
      lambdahat = lambda_hat(delta_lambda)
      muhat = meanY_hat(beta, delta_mu)

      psi_hat = spliv_dr_simu(y=y, a=a, z=z, x=x,
                              pihat=pihat, muhat=muhat,
                              lambdahat=lambdahat)

      npliv_lp_estimates[i,] = npliv_dr_simu(
        y=y, a=a, z=z, x=x, z.out=z.out,
        muhat=muhat, pihat=pihat, lambdahat=lambdahat,
        true.out=true.out
      )

      npliv_smooth_estimates[i,] = npliv_smooth_simu(
        y=y, a=a, z=z, x=x, z.out=z.out,
        muhat=muhat, pihat=pihat, lambdahat=lambdahat,
        kernelfun=gaussianKernel_deriv, true.out=true.out
      )

      spliv_estimates[i,] = psi_hat*z.out
    }

    c(rmse(true.out, spliv_estimates),
      rmse(true.out, npliv_lp_estimates),
      rmse(true.out, npliv_smooth_estimates))
  }

  rownames(rmses) = c('Projection', 'LP', 'Smooth')
  colnames(rmses) = paste0('alpha_', alphas)
  rmse_results[[as.character(n)]] = rmses

  write.csv(as.data.frame(rmses),
            file = file.path(out_dir, paste0("rmse_n", n, ".csv")),
            row.names = TRUE)
}

stopCluster(myCluster)
t1 = proc.time()[3]
print(paste('time elapsed:', round(t1-t0,2), 'seconds'))
print(paste('projection target psi:', psi_true))

# Plot RMSE versus alpha for both sample sizes (main-text Figure 1).
data_plot = do.call(rbind, lapply(names(rmse_results), function(nn) {
  mat = rmse_results[[nn]]
  data.frame(
    alpha = rep(alphas, each=nrow(mat)),
    RMSE = c(mat),
    Method = rep(rownames(mat), times=length(alphas)),
    n = factor(as.integer(nn), levels=n_values)
  )
}))

p = ggplot(data_plot, aes(x=alpha, y=RMSE, color=Method, group=Method)) +
  geom_line(linewidth=1) +
  geom_point(size=1.5) +
  facet_wrap(~n, nrow=1, scales='free_y', labeller=label_both) +
  labs(x=expression(alpha), y='RMSE', color='Method') +
  theme_minimal() +
  theme(
    legend.text = element_text(size=12),
    legend.title = element_text(size=12),
    axis.text = element_text(size=12),
    axis.title = element_text(size=12),
    strip.text = element_text(size=12)
  )

if (interactive()) print(p)
ggsave(file.path(out_dir, "Fig1.pdf"), p, width=10, height=4.5)

