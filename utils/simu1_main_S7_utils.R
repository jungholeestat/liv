library(MASS)
library(KernSmooth)
library(splines)
library(utils)

rmse = function(true, estimates){
  sq_errors = sweep(estimates, 2, true, "-")^2
  sq_errors[sq_errors>10] <- NA
  return(mean(sqrt(colMeans(sq_errors, na.rm=T)), na.rm=T))
}

gaussianKernel_deriv = function(A, a, h){
  u = A - a
  kernel = -(u/h^2)*(1/sqrt(2*pi*h^2))*exp(-0.5*(u/h)^2)
  return(kernel)
}

epan_deriv <- function(A, a, h){
  u = A - a
  kernel <- -3*u/(2*h^3)*I(abs(u)<h)
  return(kernel)
}


### Section 7 DGP ----------------------------------------------------------
simulate_data = function(seed, beta, n) {
  set.seed(seed)

  x = mvrnorm(n, rep(0,4), diag(4))
  # z = runif(n, 0, 1)
  # u = runif(n, 0, 1)

  # Z | X has density 1 + 0.5*tanh(X1)*(z - 0.5) on [0,1]
  uz = runif(n, 0, 1)
  c_pi = 0.5*tanh(x[,1])
  a_pi = c_pi/2
  b_pi = 1 - a_pi
  z = 2*uz / (b_pi + sqrt(b_pi^2 + 4*a_pi*uz))
  
  u = runif(n, 0, 1)
  
  a = as.numeric(u <= z)
  y = c(x %*% beta) + a*(u^2 + x[,1] - 0.5*x[,2]^2*u) + rnorm(n, 0, 1)

  return(data.frame(y=y, a=a, x=x, z=z))
}

### Oracle-style perturbed nuisance estimators ----------------------------
meanY_hat <- function(beta, delta_mu) {
  function(x, z) {
    x <- as.matrix(x)
    
    mu0 <- drop(x %*% beta) +
      z^3 / 3 +
      x[, 1] * z -
      x[, 2]^2 * z^2 / 4
    
    # Nonconstant derivative-relevant error, correlated with pi error.
    drop(mu0 + delta_mu * tanh(x[, 1]) * z^2)
  }
}

pi_hat <- function(delta_pi) {
  delta_pi <- max(-1, min(1, delta_pi))
  
  function(x, z) {
    x <- as.matrix(x)
    
    # At delta_pi = 0 this equals the true density.
    # It remains positive for delta_pi in [-1, 1].
    ans <- 1 +
      0.5 * (1 + delta_pi) *
      tanh(x[, 1]) * (z - 0.5)
    
    ans[z < 0 | z > 1] <- 0
    drop(ans)
  }
}

lambda_hat <- function(delta_lambda) {
  delta_lambda <- max(-1, min(1, delta_lambda))
  
  function(x, z) {
    x <- as.matrix(x)
    
    # Smoothly remains in [0,1] for delta_lambda in [-1,1].
    drop(
      z +
        delta_lambda * tanh(x[, 1]) * z * (1 - z)
    )
  }
}


### Fast helpers -----------------------------------------------------------
# Evaluate a derivative-kernel matrix K[i,j] = kernelfun(x[i], eval[j], h).
# For the two kernels used in these simulations, using a precomputed difference
# matrix is much faster than repeated sapply() calls. A generic fallback is
# retained for any other kernel function.
kernel_deriv_matrix <- function(diff_mat, x, eval, h, kernelfun){
  if (identical(kernelfun, gaussianKernel_deriv)) {
    return(-(diff_mat/h^2) * (1/sqrt(2*pi*h^2)) * exp(-0.5*(diff_mat/h)^2))
  }
  if (identical(kernelfun, epan_deriv)) {
    return(-3*diff_mat/(2*h^3) * (abs(diff_mat) < h))
  }
  vapply(eval, function(aa) kernelfun(A=x, a=aa, h=h), numeric(length(x)))
}

# Precompute every quantity in the smooth estimator that is invariant to h.
prepare_smooth_simu <- function(y, a, z, x, muhat, pihat, lambdahat,
                                z.eval, npts_int=100){
  n = length(y)
  x = as.matrix(x)
  z.seq = seq(0, 1, length.out=npts_int)

  piHat.XZ = pmax(pihat(x,z), 1e-8)
  muHat.XZ = muhat(x,z)
  lambdaHat.XZ = lambdahat(x,z)

  ipw_num = (y - muHat.XZ)/piHat.XZ
  ipw_den = (a - lambdaHat.XZ)/piHat.XZ

  # These are the same grid averages formed by the original n x npts_int
  # matrices, but we only retain their column means because the estimator
  # ultimately applies colMeans() after matrix multiplication.
  mu_bar_grid = vapply(z.seq, function(zz) mean(muhat(x, rep(zz, n))), numeric(1))
  lambda_bar_grid = vapply(z.seq, function(zz) mean(lambdahat(x, rep(zz, n))), numeric(1))

  list(
    n = n,
    z = z,
    z.eval = z.eval,
    z.seq = z.seq,
    z.seq.len = z.seq[2] - z.seq[1],
    ipw_num = ipw_num,
    ipw_den = ipw_den,
    mu_bar_grid = mu_bar_grid,
    lambda_bar_grid = lambda_bar_grid,
    diff_obs = outer(z, z.eval, "-"),
    diff_grid = outer(z.seq, z.eval, "-")
  )
}

# Given the h-invariant smooth-estimator quantities, evaluate numerator and
# denominator at one bandwidth. The same kernel matrices are used for both.
eval_smooth_precomp <- function(prep, h, kernelfun){
  kernel.Z = kernel_deriv_matrix(prep$diff_obs, prep$z, prep$z.eval,
                                 h, kernelfun)
  kernel.z0 = kernel_deriv_matrix(prep$diff_grid, prep$z.seq, prep$z.eval,
                                  h, kernelfun)

  # colMeans(kernel.Z * ipw) = crossprod(ipw, kernel.Z)/n
  numer = -as.vector(crossprod(prep$ipw_num, kernel.Z))/prep$n -
    prep$z.seq.len * as.vector(prep$mu_bar_grid %*% kernel.z0)

  denom = -as.vector(crossprod(prep$ipw_den, kernel.Z))/prep$n -
    prep$z.seq.len * as.vector(prep$lambda_bar_grid %*% kernel.z0)

  list(numer=numer, denom=denom)
}

# Precompute cross-fitted pseudo-outcomes once. The original code rebuilt these
# for every candidate bandwidth even though only locpoly() depends on h.
prepare_lp_simu <- function(y, a, z, x, muhat, pihat, lambdahat,
                            n_pts=100, split_index=NULL){
  n = length(y)
  x = as.matrix(x)

  if (is.null(split_index)) {
    split_index = sample(rep(1:2, ceiling(n/2))[1:n])
  }
  stopifnot(length(split_index) == n)

  z_grid = seq(0, 1, length.out=n_pts)
  folds = vector("list", 2)

  for (split in 1:2) {
    train_idx = which(split_index != split)
    test_idx = which(split_index == split)
    n1 = length(train_idx)
    n2 = length(test_idx)
    stopifnot(n1 == n2)

    x_train = x[train_idx, , drop=FALSE]
    x_test = x[test_idx, , drop=FALSE]
    z_test = z[test_idx]

    # Evaluate the nuisance regressions over the training-X distribution at
    # the common z grid. This replaces the replicated n1*n_pts data.frame.
    f_grid = vapply(z_grid,
                    function(zz) mean(pihat(x_train, rep(zz, n1))), numeric(1))
    mu_grid = vapply(z_grid,
                     function(zz) mean(muhat(x_train, rep(zz, n1))), numeric(1))
    lambda_grid = vapply(z_grid,
                         function(zz) mean(lambdahat(x_train, rep(zz, n1))), numeric(1))

    f_pred = predict(smooth.spline(z_grid, f_grid), x=z_test)$y
    tau_mu_pred = predict(smooth.spline(z_grid, mu_grid), x=z_test)$y
    tau_lambda_pred = predict(smooth.spline(z_grid, lambda_grid), x=z_test)$y

    pi_test = pmax(pihat(x_test, z_test), 1e-8)
    mu_test = muhat(x_test, z_test)
    lambda_test = lambdahat(x_test, z_test)

    folds[[split]] = list(
      z = z_test,
      pseudo_num = (y[test_idx] - mu_test)/pi_test*f_pred + tau_mu_pred,
      pseudo_den = (a[test_idx] - lambda_test)/pi_test*f_pred + tau_lambda_pred
    )
  }

  list(folds=folds, split_index=split_index)
}

# Evaluate both LP derivatives at one bandwidth using fixed pseudo-outcomes.
eval_lp_precomp <- function(prep, z.out, h){
  num_fold = matrix(NA_real_, nrow=2, ncol=length(z.out))
  den_fold = matrix(NA_real_, nrow=2, ncol=length(z.out))

  for (split in 1:2) {
    ff = prep$folds[[split]]

    fit_num = locpoly(x=ff$z, y=ff$pseudo_num, drv=1, bandwidth=h)
    num_fold[split,] = approx(fit_num, xout=z.out, rule=2)$y

    fit_den = locpoly(x=ff$z, y=ff$pseudo_den, drv=1, bandwidth=h)
    den_fold[split,] = approx(fit_den, xout=z.out, rule=2)$y
  }

  list(numer=colMeans(num_fold), denom=colMeans(den_fold))
}


### Smooth-approximation derivative estimator ----------------------------
# Retained as public wrappers for compatibility. Each wrapper is efficient for
# a single h; npliv_smooth_simu() below is faster for bandwidth searches because
# numerator and denominator share one precomputation and one kernel evaluation.
estthetah_numer_simu = function(y, z, x, h, z.eval, muhat, pihat,
                                kernelfun, npts_int=100){
  # A dummy denominator nuisance is enough because only numer is returned.
  dummy_lambda = function(xx, zz) rep(0, length(zz))
  prep = prepare_smooth_simu(y=y, a=rep(0,length(y)), z=z, x=x,
                             muhat=muhat, pihat=pihat,
                             lambdahat=dummy_lambda, z.eval=z.eval,
                             npts_int=npts_int)
  eval_smooth_precomp(prep, h=h, kernelfun=kernelfun)$numer
}

estthetah_denom_simu = function(a, z, x, h, z.eval, lambdahat, pihat,
                                kernelfun, npts_int=100){
  # A dummy numerator nuisance is enough because only denom is returned.
  dummy_mu = function(xx, zz) rep(0, length(zz))
  prep = prepare_smooth_simu(y=rep(0,length(a)), a=a, z=z, x=x,
                             muhat=dummy_mu, pihat=pihat,
                             lambdahat=lambdahat, z.eval=z.eval,
                             npts_int=npts_int)
  eval_smooth_precomp(prep, h=h, kernelfun=kernelfun)$denom
}


### Local-polynomial derivative estimator --------------------------------
# Retained as public wrappers. Supplying split_index makes repeated calls use
# the same cross-fit; npliv_dr_simu() below computes pseudo-outcomes only once.
dctseff_numer_simu = function(y, z, x, muhat, pihat, n_pts=100, z.out, h,
                              split_index=NULL){
  dummy_lambda = function(xx, zz) rep(0, length(zz))
  prep = prepare_lp_simu(y=y, a=rep(0,length(y)), z=z, x=x,
                         muhat=muhat, pihat=pihat, lambdahat=dummy_lambda,
                         n_pts=n_pts, split_index=split_index)
  eval_lp_precomp(prep, z.out=z.out, h=h)$numer
}

dctseff_denom_simu = function(a, z, x, lambdahat, pihat, n_pts=100, z.out, h,
                              split_index=NULL){
  dummy_mu = function(xx, zz) rep(0, length(zz))
  prep = prepare_lp_simu(y=rep(0,length(a)), a=a, z=z, x=x,
                         muhat=dummy_mu, pihat=pihat, lambdahat=lambdahat,
                         n_pts=n_pts, split_index=split_index)
  eval_lp_precomp(prep, z.out=z.out, h=h)$denom
}

npliv_dr_simu = function(y, z, a, x, n_pts=100, z.out, muhat, pihat,
                         lambdahat, true.out,
                         bws=seq(from=0.02, to=1.5, by=0.01)){

  true_num.out = true.out
  true_den.out = rep(1, length(z.out))

  # One cross-fit and one pseudo-outcome construction for the entire bandwidth
  # search. This also fixes the prior issue that each candidate h used a new
  # random split.
  prep = prepare_lp_simu(y=y, a=a, z=z, x=x, muhat=muhat, pihat=pihat,
                         lambdahat=lambdahat, n_pts=n_pts)

  num_by_bw = matrix(NA_real_, nrow=length(bws), ncol=length(z.out))
  den_by_bw = matrix(NA_real_, nrow=length(bws), ncol=length(z.out))
  mses_num = numeric(length(bws))
  mses_den = numeric(length(bws))

  for (i in seq_along(bws)) {
    est = eval_lp_precomp(prep, z.out=z.out, h=bws[i])
    num_by_bw[i,] = est$numer
    den_by_bw[i,] = est$denom
    mses_num[i] = mean((est$numer - true_num.out)^2, na.rm=TRUE)
    mses_den[i] = mean((est$denom - true_den.out)^2, na.rm=TRUE)
  }

  i_num = which.min(mses_num)
  i_den = which.min(mses_den)
  numer_opt = num_by_bw[i_num,]
  denom_opt = den_by_bw[i_den,]

  return(numer_opt/denom_opt)
}

npliv_smooth_simu = function(y, z, a, x, n_pts=100, z.out, muhat, pihat,
                             lambdahat, kernelfun, true.out,
                             bws=seq(from=0.02, to=3, by=0.02)){

  true_num.out = true.out
  true_den.out = rep(1, length(z.out))

  # All nuisance predictions and h-invariant quantities are computed once.
  prep = prepare_smooth_simu(y=y, a=a, z=z, x=x, muhat=muhat, pihat=pihat,
                             lambdahat=lambdahat, z.eval=z.out,
                             npts_int=n_pts)

  num_by_bw = matrix(NA_real_, nrow=length(bws), ncol=length(z.out))
  den_by_bw = matrix(NA_real_, nrow=length(bws), ncol=length(z.out))
  mses_num = numeric(length(bws))
  mses_den = numeric(length(bws))

  # Numerator and denominator share the same kernel matrices for each h.
  for (i in seq_along(bws)) {
    est = eval_smooth_precomp(prep, h=bws[i], kernelfun=kernelfun)
    num_by_bw[i,] = est$numer
    den_by_bw[i,] = est$denom
    mses_num[i] = mean((est$numer - true_num.out)^2, na.rm=TRUE)
    mses_den[i] = mean((est$denom - true_den.out)^2, na.rm=TRUE)
  }

  i_num = which.min(mses_num)
  i_den = which.min(mses_den)
  numer_opt = num_by_bw[i_num,]
  denom_opt = den_by_bw[i_den,]

  return(numer_opt/denom_opt)
}


### Kennedy et al. (2019) projection estimator ----------------------------
trapz = function(x, y){
  return(sum(diff(x) * (head(y, -1) + tail(y, -1))/2))
}

spliv_dr_simu = function(y, a, z, x, pihat, muhat, lambdahat, n_pts=200) {

  n <- length(y)

  # Working model gamma(t;psi)=psi*t and weight w(t)=6t(1-t).
  # b(t)=d{t w(t)}/dt and a(t)=d{t^2 w(t)}/dt.
  b.fn = function(tval) 12*tval - 18*tval^2
  a.fn = function(tval) 18*tval^2 - 24*tval^3

  mu_pred = muhat(x,z)
  lambda_pred = lambdahat(x,z)
  pi_pred = pmax(pihat(x,z), 1e-8)

  # Evaluate the integrals in the general Kennedy et al. formula directly.
  z.grid = seq(0, 1, length.out=n_pts)

  m_vals = vapply(z.grid, function(tt) mean(muhat(x, rep(tt, n))), numeric(1))
  l_vals = vapply(z.grid, function(tt) mean(lambdahat(x, rep(tt, n))), numeric(1))

  I1 = trapz(z.grid, b.fn(z.grid)*m_vals)
  I2 = trapz(z.grid, a.fn(z.grid)*l_vals)

  y_resid = y - mu_pred
  a_resid = a - lambda_pred

  ipw_num = mean(b.fn(z) * y_resid / pi_pred)
  ipw_den = mean(a.fn(z) * a_resid / pi_pred)

  dr_est = (ipw_num + I1) / (ipw_den + I2)

  return(dr_est)
}
