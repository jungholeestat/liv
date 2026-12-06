# Common utilities for the R2 simulations and NICU application.
# Results-preserving revision: original calculations and defaults are retained.
# Standalone file: no other utility scripts are sourced at runtime.
#
# Load one study's original function names:
#   source("utils/utils.R")
#   use_liv_utils("simu1_main_S7")
# Or keep the functions separate:
#   u <- liv_utils("simu1_main_S7")
#   u$simulate_data(...)
#
# Studies: simu1_main_S7, simu2_supp_S51, simu3_supp_S521,
#          simu4_supp_S522, application.
# Select the same study on each PSOCK worker. Keep S5.1's original FORK setup.
# Simulation settings, true.out, pilot policies, trimming and reporting remain
# in the study drivers. Application NICU_* settings are read when selected.
#
# Source reference: jungholeestat/liv, ba3ec43804fb9df82d1979ef7ff9565a3acf2888.
# See utils/README.md for loading instructions and validation scope.

liv_utils <- local({

  ######## 1. shared helpers ########

  shared <- quote({
    gaussianKernel_deriv = function(A, a, h){
      u = A - a
      kernel = -(u/h^2)*(1/sqrt(2*pi*h^2))*exp(-0.5*(u/h)^2)
      return(kernel)
    }

    gaussianKernel = function(A, a, h){
      u = A - a
      kernel = (1/sqrt(2*pi*h^2))*exp(-0.5*(u/h)^2)
      return(kernel)
    }

    epan_deriv <- function(A, a, h){
      u = A - a
      kernel <- -3*u/(2*h^3)*I(abs(u)<h)
      return(kernel)
    }

    SL.gam.new <- function(..., cts.num = 5) {
      SL.gam(..., cts.num = 5)
    }

    .ranger_p1 <- function(pred) {
      if (!is.matrix(pred)) return(pred)
      if ("1" %in% colnames(pred)) return(pred[, "1"])
      rep(if (identical(colnames(pred), "0")) 0 else 1, nrow(pred))
    }

    # Both original fit-object formats use class SL.ranger.mc. This dispatcher
    # retains their original prediction calculations when studies coexist.
    predict.SL.ranger.mc <- function(object, newdata, family = NULL, ...) {
      if (!is.null(object$object)) {
        pred <- predict(object$object, data = newdata,
                        num.threads = object$num.threads)$predictions
        if (object$object$treetype == "Probability estimation") pred <- .ranger_p1(pred)
        return(pred)
      }
      if (!is.null(object$value)) return(rep(object$value, nrow(newdata)))
      pred <- predict(object$model, data = as.data.frame(newdata),
                      num.threads = 1)$predictions
      if (object$binary) {
        if ("1" %in% colnames(pred)) {
          pred <- pred[, "1"]
        } else {
          stopifnot(identical(colnames(pred), "0"))
          pred <- rep(0, nrow(newdata))
        }
      }
      return(as.numeric(pred))
    }
  })

  ######## 2. main paper, Section 7 ########

  main <- quote({
    # Main Section 7: original function bodies and defaults.
    # Common derivative kernels are defined once by the factory.

    rmse = function(true, estimates){
      sq_errors = sweep(estimates, 2, true, "-")^2
      sq_errors[sq_errors>10] <- NA
      return(mean(sqrt(colMeans(sq_errors, na.rm=T)), na.rm=T))
    }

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

    kernel_deriv_matrix <- function(diff_mat, x, eval, h, kernelfun){
      if (identical(kernelfun, gaussianKernel_deriv)) {
        return(-(diff_mat/h^2) * (1/sqrt(2*pi*h^2)) * exp(-0.5*(diff_mat/h)^2))
      }
      if (identical(kernelfun, epan_deriv)) {
        return(-3*diff_mat/(2*h^3) * (abs(diff_mat) < h))
      }
      vapply(eval, function(aa) kernelfun(A=x, a=aa, h=h), numeric(length(x)))
    }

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

  })

  ######## 3. supplement, Section S5.1 ########

  s51 <- quote({
    # Original active S5.1 functions, preserved from the reorganized source.
    # Shared kernel and SL.gam.new helpers are supplied by the factory.
    # smooth_est_simu and dctseff_simu intentionally resolve true.out from the caller.
    # Unused fitted-nuisance dctseff_plugin is omitted; the active driver never calls it.

    rmse = function(true, estimates){
      # lb = quantile(a, 0.10)
      # ub = quantile(a, 0.90)
      #
      # idx = which(a >= lb & a <= ub)
      #
      # true_sub = true[idx]; estimates_sub = estimates[, idx]
      # a_sub = a[idx]

      # pa = density(a_sub, from = min(a_sub), to = max(a_sub), n = length(a_sub))$y
      sq_errors = sweep(estimates, 2, true, "-")^2

      return(mean(sqrt(colMeans(sq_errors))))
    }

    expit = function(x){
      return(1/(1 + exp(-x)))
    }

    meanY_hat = function(beta1, beta2, epsilon){
      return(function(x,a) {
        return(c(1 + x %*% beta1 + a*(beta2[1] + beta2[2]*x[,1] + beta2[3]*x[,3] - beta2[4]^2*(1+epsilon)*a^2)))
      })
    }

    meanA_hat = function(beta_pi, b, epsilon){
      return(function(x) {
        return(c(b + x %*% beta_pi + epsilon))
      })
    }

    simulate_data_normal = function(seed, n, beta1, beta2, beta_pi){
      require(MASS)

      set.seed(seed)

      x = mvrnorm(n, rep(0,4), diag(4))
      lambda_x = -0.8 + x %*% beta_pi
      # lambda_x = expit(lambda_x)

      a = rnorm(n, lambda_x, 1)

      mu = 1 + x %*% beta1 + a*(beta2[1] + beta2[2]*x[,1] + beta2[3]*x[,3] - beta2[4]^2*a^2) # or some nonlinear g(a)
      y = mu + rnorm(n,0,2)

      return(data.frame(y=y, a=a, x=x))
    }

    estthetah.simu = function(data, h, a.eval, muhat, lambdahat, kernelfun, npts_int=100){
      #number rows
      n = nrow(data)


      #we will ultimately compute the estimated \psi_h
      #for each a in a.eval.
      #This will be a matrix that collects
      #the estimated EIF values for each
      #observation and treatment combination.
      #rows are observations; columns are treatment values.
      thetah.ifvalues = matrix(0, nrow = n, ncol = length(a.eval))


      a.min = min(data$a); a.max = max(data$a)
      a.seq = seq(a.min, a.max, length=npts_int)
      x <- as.matrix(subset(data, select = -c(a,y)))

      meanA.est = lambdahat(x)
      piHat.XA = dnorm(data$a, mean = meanA.est, sd = 1)
      piHat.XA <- ifelse(piHat.XA>0.01, piHat.XA, 0.01)
      muHat.XA = muhat(x, data$a)
      ipwRes = (data$y - muHat.XA)/piHat.XA
      kernel.A = sapply(a.eval, kernelfun, A = data$a, h = h)


      xa_new = cbind(x[rep(1:n,length(a.seq)),], a=rep(a.seq, rep(n,length(a.seq))))
      mu_pred_vals = muhat(xa_new[,1:(dim(xa_new)[2]-1)], xa_new[,dim(xa_new)[2]])
      muHat.a0 <- matrix(mu_pred_vals, nrow = n, ncol = length(a.seq))
      a.seq.len = a.seq[2] - a.seq[1]
      kernel.a0 = sapply(a.eval, kernelfun, A = a.seq, h = h)

      # normalization
      # kernel.A = t(apply(kernel.A, MARGIN = 1, FUN = function(x) x/colSums(kernel.a0*a.seq.len)))
      # kernel.a0 = t(apply(kernel.a0, MARGIN = 1, FUN = function(x) x/colSums(kernel.a0*a.seq.len)))
      psih.1 = kernel.A*ipwRes
      psih.2 = a.seq.len*muHat.a0%*%kernel.a0

      # thetah.ifvalues = - psih.1 - psih.2
      thetah.ifvalues = -psih.1 - psih.2
      return(colMeans(thetah.ifvalues))
    }

    smooth_est_simu <- function(data, hs, a.eval, muhat, lambdahat, kernel_fun){
      mses <- numeric(length(hs))
      for (i in seq_along(hs)){
        res <- estthetah.simu(data, hs[i], a.eval, muhat, lambdahat, kernel_fun)
        mses[i] <- mean((res-true.out)^2)
      }
      print(which.min(mses))
      h_opt <- hs[which.min(mses)]
      return(estthetah.simu(data, h_opt, a.eval, muhat, lambdahat, kernel_fun))
    }

    dctseff_plugin_simu = function(a.out, x, muhat){
      require(numDeriv)
      n <- dim(x)[1]
      mu_function = function(a_val) {
        # x_new <- cbind(x, rep(a_val, n))
        temp <- muhat(x, rep(a_val, n))
        return(mean(temp))
      }
      # mu_function <- Vectorize(mu_function)
      # sapply(a.out, function(o) grad(mu_function, o))
      return(sapply(a.out, function(o) grad(mu_function, o)))
    }

    dctseff_simu = function(y, a, x, muhat, lambdahat, n_pts = 100, a.out){
      # require(lokern)
      require(KernSmooth)

      dat = data.frame(y,a,x); n = nrow(dat)
      split_index = sample(rep(1:2, ceiling(n/2))[1:n])

      thetahats = matrix(0, nrow=2, ncol=length(a.out))
      for(split in 1:2){
        train = dat[split_index != split, ]; test = dat[split_index == split, ]
        n1 = nrow(train); n2 = nrow(test)

        stopifnot(n1 == n2)

        # a_vals_train = seq(min(train$a), max(train$a), length.out = n_pts)
        a_vals_test = seq(min(test$a), max(test$a), length.out = n_pts)

        x_train = subset(train, select=-c(a,y)); x_test = subset(test, select=-c(a,y))

        xa_new = cbind(x_train[rep(1:n1,length(a_vals_test)),], a=rep(a_vals_test, rep(n1,length(a_vals_test))) )
        x_new = xa_new[,-dim(xa_new)[2]]; x_new = as.matrix(x_new)

        # xa_new_test = rbind(cbind(x_test, a=test$a), cbind(x_test[rep(1:n2,length(a_vals_test)),], a=rep(a_vals_test, rep(n2,length(a_vals_test))) ))
        # x_new_test = xa_new_test[,-dim(xa_new_test)[2]]; x_new_test = as.matrix(x_new_test)

        ### estimate fhat and tau0hat on train ###
        lambda_pred_vals = lambdahat(x_new)
        # pi_hat_eval <- dbeta(xa_new[,dim(xa_new)[2]]/20, lambda_hat, 1-lambda_hat)/20
        pi_pred_eval <- dnorm(xa_new[,dim(xa_new)[2]], lambda_pred_vals, 1)
        pi_pred_eval <- ifelse(pi_pred_eval>0.01, pi_pred_eval, 0.01)
        # pi2_hat_train = pi2hat(x_new_train, pi_hat_train)

        # a_std_train = (xa_new_train$a - pi_hat_train) / sqrt(pi2_hat_train)
        # pihat_vals_train = approx(density(a_std_train)$x, density(a_std_train[1:n1])$y, xout = a_std_train)$y / sqrt(pi2_hat_train)
        # pi_hat = pihat_vals_train[1:n1]
        pi_pred_mat = matrix(pi_pred_eval, nrow = n1, ncol = length(a_vals_test))
        f_pred = predict(smooth.spline(a_vals_test, apply(pi_pred_mat, 2, mean)), x = test$a)$y

        mu_pred_vals = muhat(x_new, xa_new[,dim(xa_new)[2]])
        # mu_hat = mu_hat_vals_train[1:n1]
        mu_pred_mat = matrix(mu_pred_vals, nrow = n1, ncol = length(a_vals_test))
        tau0_pred = predict(smooth.spline(a_vals_test, apply(mu_pred_mat, 2, mean)), x = test$a)$y

        ### pseudo outcomes and local polynomial regression on test ###
        lambda_pred_test = lambdahat(as.matrix(x_test)) #; pi2_hat_test = pi2hat(x_new_test, pi_hat_test)
        pi_pred_test <- dnorm(test$a, lambda_pred_test)
        # pi_hat <- dbeta(test$a/20, lambda_hat_test, 1-lambda_hat_test)/20
        pi_pred_test <- ifelse(pi_pred_test>0.01, pi_pred_test, 0.01)
        mu_pred_test <- muhat(as.matrix(x_test), test$a)
        # a_std_test = (xa_new_test$a - pi_hat_test) / sqrt(pi2_hat_test)
        # pihat_vals_test = approx(density(a_std_test)$x, density(a_std_test[1:n2])$y, xout = a_std_test)$y / sqrt(pi2_hat_test)
        # pi_hat = pihat_vals_test[1:n2]
        # pi_hat <- ifelse(pi_hat>0.01, pi_hat, 0.01)
        # print(summary(pi_hat))
        # mu_hat_vals_test = muhat(x_new_test, test$a)
        # mu_hat = mu_hat_vals_test[1:n2]
        # print(summary(mu_hat))

        pseudo_out = (test$y - mu_pred_test)/pi_pred_test*f_pred + tau0_pred
        bws <- seq(from=0.02, to=3, length.out=100)
        mses <- numeric(length(bws))
        for (h in seq_along(bws)){
          model_fit <- locpoly(x=test$a, y=pseudo_out, drv=1, bandwidth=bws[h])
          res <- approx(model_fit, xout = a.out, rule=2)$y
          mses[h] <- mean((res-true.out)^2)
        }
        # print(mses)
        print(which.min(mses))
        h_opt <- bws[which.min(mses)]
        model_fit <- locpoly(x=test$a, y=pseudo_out, drv=1, bandwidth=h_opt)
        # res <-
        # pseudo_out = test$y
        # lm_dat <- data.frame(out=pseudo_out, a=test$a)
        # lm_fit <- lm(out~a+I(a^3), data=lm_dat)
        # locpoly(test$a, pseudo_out, drv = 0, kernel = "normal")
        # model_fit <- locpol(y~x, data=data.frame(x=test$a, y=pseudo_out))

        # model_fit <- glkerns(x=test$a, y=pseudo_out, deriv=0)
        # dctseff_fit = lokerns(x=test$a, y=pseudo_out, deriv=0)
        # res <- approx(model_fit, xout = a)$y
        # plot(a, true, col='grey', pch=20, cex=0.3, ylab=expression(theta(a)))
        # points(a, res, col='red',cex=0.3)

        # res <- lpepa(x=test$a, y=pseudo_out, bandwidth=0.8, x.out=a)
        # plot(a, true, col='grey', pch=20, cex=0.3, ylab=expression(theta(a)))
        # points(a, res$est, col='red',cex=0.3)

        thetahats[split,] = approx(model_fit, xout = a.out, rule=2)$y
      }
      # points(a, thetahats[1,], col='red',cex=0.3)
      return(colMeans(thetahats))
    }

  })

  ######## 4. supplement, Sections S5.2.1 and S5.2.2 ########

  simu34 <- quote({
    # Original simulation-3/4 function definitions, preserved verbatim.
    # Package attachments and the shared predict.SL.ranger.mc dispatcher are supplied by liv_utils().
    # Both simulation scopes use this same module and retain their original driver settings.

    # Same statistical calculations as the preceding simu34 version.
    # No clipping of finite estimates, standard errors, or LIV denominators.

    ######## 1. data generating processes ########

    simulate_data_normal <- function(seed, n,
                                     beta1 = c(0.2, 0.2, 0.3, -0.1),
                                     beta2 = c(0.1, -0.1, 0.1, 0.13),
                                     beta_pi = c(0.1, 0.1, -0.1, 0.2)) {
      set.seed(seed)
      x <- mvrnorm(n, rep(0, 4), diag(4))
      a <- rnorm(n, -0.8 + c(x %*% beta_pi), 1)
      mu <- 1 + c(x %*% beta1) +
        a * (beta2[1] + beta2[2]*x[, 1] + beta2[3]*x[, 3] - beta2[4]^2*a^2)
      y <- mu + rnorm(n, 0, 2)
      return(data.frame(y = y, a = a, x = x))
    }

    simulate_data_liv <- function(seed, n, alpha = c(0.2, 0.2, 0.3, -0.1)) {
      set.seed(seed)
      x <- mvrnorm(n, rep(0, 4), diag(4))
      z <- runif(n)
      u <- runif(n)
      a <- as.integer(u <= z)
      y <- c(x %*% alpha) + a*(1 + u^2 + x[, 1] - 0.5*x[, 2]^2*u) + rnorm(n)
      return(data.frame(y = y, a = a, z = z, x1 = x[, 1], x2 = x[, 2],
                        x3 = x[, 3], x4 = x[, 4]))
    }

    true_derivative <- function(a, beta2 = c(0.1, -0.1, 0.1, 0.13)) {
      return(beta2[1] - 3*beta2[4]^2*a^2)
    }

    true_gamma <- function(z) return(1 + z^2 - 0.5*z)
    true_denom <- function(z) return(rep(1, length(z)))

    # Put both settings into the same format. LIV has two response columns.
    simulation_data <- function(sim, seed, n) {
      if (sim == 3) {
        dat <- simulate_data_normal(seed, n)
        y <- cbind(derivative = dat$y)
        a <- dat$a
        family <- "gaussian"
        x_cols <- c("x.1", "x.2", "x.3", "x.4")
      } else {
        stopifnot(sim == 4)
        dat <- simulate_data_liv(seed, n)
        y <- cbind(numer = dat$y, denom = dat$a)
        a <- dat$z
        family <- c("gaussian", "binomial")
        x_cols <- c("x1", "x2", "x3", "x4")
      }
      x <- as.matrix(dat[, x_cols])
      return(list(y = y, a = a, x = x, family = family))
    }

    ######## 2. nuisance estimation ########

    # One forest thread per parallel replication, for fitting AND prediction.
    SL.ranger.mc <- function(Y, X, newX, family, obsWeights, num.trees = 500, ...) {
      binary <- family$family == "binomial"
      if (binary && length(unique(Y)) == 1) {
        fit <- list(value = as.numeric(Y[1]))
      } else {
        if (binary) Y <- factor(Y, levels = c(0, 1))
        mod <- ranger(x = as.data.frame(X), y = Y, num.trees = num.trees,
                      mtry = max(1, floor(sqrt(ncol(X)))),
                      min.node.size = if (binary) 1 else 5,
                      case.weights = obsWeights, probability = binary,
                      num.threads = 1, write.forest = TRUE, oob.error = FALSE,
                      respect.unordered.factors = "ignore")
        fit <- list(model = mod, binary = binary)
      }
      class(fit) <- "SL.ranger.mc"
      return(list(pred = predict.SL.ranger.mc(fit, newX), fit = fit))
    }

    fit_sl <- function(y, x, newx, family, sl_lib) {
      stopifnot(identical(names(x), names(newx)), all(is.finite(y)))
      if (length(unique(y)) == 1) {
        return(list(value = y[1], pred = rep(y[1], nrow(newx))))
      }
      # Make the custom learner available when this file is sourced on a worker.
      env <- new.env(parent = asNamespace("SuperLearner"))
      env$SL.ranger.mc <- SL.ranger.mc
      registerS3method("predict", "SL.ranger.mc", predict.SL.ranger.mc,
                       envir = asNamespace("stats"))
      V <- min(10, max(2, floor(length(y)/5)))
      stratify <- family == "binomial" && min(table(y)) >= 2
      if (stratify) V <- min(V, min(table(y)))
      mod <- SuperLearner(Y = as.numeric(y), X = x, newX = newx,
                          family = if (family == "binomial") binomial() else gaussian(),
                          SL.library = sl_lib, env = env,
                          cvControl = list(V = V, stratifyCV = stratify),
                          control = list(saveFitLibrary = TRUE))
      pred <- as.numeric(mod$SL.predict)
      stopifnot(length(pred) == nrow(newx), all(is.finite(pred)))
      return(list(model = mod, pred = pred))
    }

    predict_sl <- function(mod, newx) {
      if (!is.null(mod$value)) return(rep(mod$value, nrow(newx)))
      # Extra grid predictions must not change the next fold's random draws.
      seed <- get(".Random.seed", envir = .GlobalEnv)
      on.exit(assign(".Random.seed", seed, envir = .GlobalEnv))
      pred <- as.numeric(predict(mod$model, newdata = newx, onlySL = TRUE)$pred)
      stopifnot(length(pred) == nrow(newx), all(is.finite(pred)))
      return(pred)
    }

    predict_grid <- function(mod, x, a_grid, means_only = FALSE, chunk = 1000) {
      n <- nrow(x)
      D <- length(a_grid)
      pred <- if (means_only) numeric(D) else matrix(NA_real_, n, D)
      for (start in seq(1, n, by = chunk)) {
        rows <- start:min(start + chunk - 1, n)
        newx <- data.frame(a = rep(a_grid, each = length(rows)),
                           x[rep(rows, D), , drop = FALSE])
        block <- matrix(predict_sl(mod, newx), nrow = length(rows), ncol = D)
        if (means_only) pred <- pred + colSums(block) else pred[rows, ] <- block
      }
      if (means_only) pred <- pred/n
      return(pred)
    }

    prepare_inputs <- function(y, a, x, family) {
      y <- as.matrix(y)
      x <- as.data.frame(x)
      stopifnot(nrow(y) == length(a), nrow(x) == length(a), length(a) >= 30,
                ncol(x) >= 1, all(is.finite(y)), all(is.finite(as.matrix(x))),
                all(is.finite(a)), length(unique(a)) >= 4,
                length(family) %in% c(1, ncol(y)))
      family <- rep(family, length.out = ncol(y))
      stopifnot(all(family %in% c("gaussian", "binomial")))
      for (j in seq_len(ncol(y))) {
        if (family[j] == "binomial") stopifnot(all(y[, j] %in% c(0, 1)))
      }
      names(x) <- paste0("x", seq_len(ncol(x)))
      if (is.null(colnames(y))) colnames(y) <- paste0("response", seq_len(ncol(y)))
      return(list(y = y, a = a, x = x, family = family))
    }

    fit_density <- function(a, x, train, sl_lib, epsilon) {
      mean_mod <- fit_sl(a[train], x[train, , drop = FALSE], x, "gaussian", sl_lib)
      var_mod <- fit_sl((a[train] - mean_mod$pred[train])^2,
                        x[train, , drop = FALSE], x, "gaussian", sl_lib)
      sd_pred <- sqrt(pmax(var_mod$pred, 1e-6))
      residuals <- (a[train] - mean_mod$pred[train])/sd_pred[train]
      kde <- tryCatch(density(residuals, bw = "SJ"), error = function(e) {
        warning("SJ density bandwidth failed; using the nrd0 fallback.")
        bw <- bw.nrd0(residuals)
        if (!is.finite(bw) || bw <= 0) bw <- max(sd(residuals), 0.01)
        density(residuals, bw = bw)
      })
      return(list(mean = mean_mod$pred, sd = sd_pred, kde = kde, epsilon = epsilon))
    }

    eval_density <- function(mod, a, rows, grid = FALSE) {
      if (grid) {
        u <- sweep(outer(rep(1, length(rows)), a), 1, mod$mean[rows], "-")
        u <- sweep(u, 1, mod$sd[rows], "/")
        pred <- matrix(approx(mod$kde$x, mod$kde$y, c(u), rule = 2)$y,
                        nrow = length(rows))
        pred <- sweep(pred, 1, mod$sd[rows], "/")
      } else {
        u <- (a - mod$mean[rows])/mod$sd[rows]
        pred <- approx(mod$kde$x, mod$kde$y, u, rule = 2)$y/mod$sd[rows]
      }
      stopifnot(all(is.finite(pred)))
      return(pmax(pred, mod$epsilon))
    }

    ######## 3. LP: prepare once, evaluate over bandwidths ########

    prepare_lp <- function(y, a, x, family, sl_lib, n_pts = 100,
                           epsilon = 0.05, ifs = FALSE, n_if_points = 100) {
      dat <- prepare_inputs(y, a, x, family)
      y <- dat$y; x <- dat$x; family <- dat$family
      n <- length(a); p <- ncol(y)
      split_index <- sample(rep(1:3, length.out = n))
      folds <- vector("list", 3)

      for (split in 1:3) {
        train1 <- which(split_index == split)
        train2 <- which(split_index == split %% 3 + 1)
        test <- which(split_index == (split + 1) %% 3 + 1)
        a_grid <- seq(min(a[test]), max(a[test]), length.out = n_pts)
        dens <- fit_density(a, x, train1, sl_lib, epsilon)
        pi_test <- eval_density(dens, a[test], test)
        pi_grid <- eval_density(dens, a_grid, train2, grid = TRUE)
        f_pred <- predict(smooth.spline(a_grid, colMeans(pi_grid)), a[test])$y
        f_pred <- pmax(f_pred, epsilon)
        pseudo_out <- matrix(NA_real_, length(test), p)
        mu_if <- vector("list", p)
        # Draw in both modes so ifs=FALSE/TRUE does not change later model fits.
        a_points <- sample(a[train2], min(n_if_points, length(train2)))

        for (j in seq_len(p)) {
          xa_train <- data.frame(a = a[train1], x[train1, , drop = FALSE])
          xa_test <- data.frame(a = a[test], x[test, , drop = FALSE])
          mod <- fit_sl(y[train1, j], xa_train, xa_test, family[j], sl_lib)
          mu_grid <- predict_grid(mod, x[train2, , drop = FALSE], a_grid, means_only = TRUE)
          tau0 <- predict(smooth.spline(a_grid, mu_grid), a[test])$y
          pseudo_out[, j] <- (y[test, j] - mod$pred)/pi_test*f_pred + tau0
          if (ifs) mu_if[[j]] <- predict_grid(mod, x[test, , drop = FALSE], a_points)
        }
        stopifnot(all(is.finite(pseudo_out)))
        folds[[split]] <- list(rows = test, a = a[test], pseudo = pseudo_out,
                               a_points = a_points, mu_if = mu_if)
      }
      return(list(n = n, p = p, names = colnames(y), folds = folds,
                  split_index = split_index, with_ifs = ifs))
    }

    local_design <- function(a, a0, h) {
      u <- (a - a0)/h
      g <- cbind(1, u, u^2)
      K <- dnorm(u)/h
      D_hat <- crossprod(g, g*K)/length(a)
      rc <- tryCatch(rcond(D_hat), error = function(e) NA_real_)
      if (!is.finite(rc) || rc < 1e-12) return(NULL)
      D_inv <- tryCatch(solve(D_hat), error = function(e) {
        tryCatch(solve(D_hat + diag(1e-10*max(abs(diag(D_hat))), 3)),
                  error = function(e) NULL)
      })
      if (is.null(D_inv) || any(!is.finite(D_inv))) return(NULL)
      return(list(g = g, K = K, D_inv = D_inv))
    }

    fit_result <- function(est, ifs) {
      se <- if (is.null(ifs)) rep(NA_real_, length(est)) else
        sqrt(apply(ifs, 2, var)/nrow(ifs))
      return(list(est = as.numeric(est), ifs = ifs, sd_error = se))
    }

    eval_lp_precomp <- function(prep, a.out, h, ifs = prep$with_ifs) {
      stopifnot(length(h) %in% c(1, prep$p), all(is.finite(h) & h > 0),
                !ifs || prep$with_ifs)
      h <- rep(h, length.out = prep$p)
      D <- length(a.out)
      fits <- vector("list", prep$p)

      for (k in seq_len(prep$p)) {
        est <- matrix(NA_real_, 3, D)
        phi <- if (ifs) matrix(NA_real_, prep$n, D) else NULL
        for (split in 1:3) {
          dat <- prep$folds[[split]]
          n3 <- length(dat$rows)
          for (j in seq_len(D)) {
            fit <- local_design(dat$a, a.out[j], h[k])
            if (is.null(fit)) next  # Leave this failed grid point as NA.
            g <- fit$g; K <- fit$K; D_inv <- fit$D_inv
            beta_hat <- c(D_inv %*% crossprod(g, K*dat$pseudo[, k])/n3)
            est[split, j] <- beta_hat[2]/h[k]
            if (ifs) {
              residuals <- dat$pseudo[, k] - c(g %*% beta_hat)
              term1 <- c(g %*% D_inv[2, ])*K*residuals
              u <- (dat$a_points - a.out[j])/h[k]
              g_eval <- cbind(1, u, u^2)
              weights <- dnorm(u)/h[k] * c(g_eval %*% D_inv[2, ])
              term2 <- c(dat$mu_if[[k]] %*% weights)/length(u)
              values <- (term1 + term2 - beta_hat[2])/h[k]
              # Equal-weight fold estimates: account for unequal fold sizes.
              phi[dat$rows, j] <- (values - mean(values))*prep$n/(3*n3)
            }
          }
        }
        fits[[k]] <- fit_result(colMeans(est), phi)
      }
      names(fits) <- prep$names
      return(fits)
    }

    ######## 4. Smooth: kernel weights and grid integration ########

    normal_mass <- function(lo, hi) {
      mass <- pnorm(hi) - pnorm(lo)
      right <- lo > 0
      mass[right] <- pnorm(lo[right], lower.tail = FALSE) -
        pnorm(hi[right], lower.tail = FALSE)
      return(mass)
    }

    smooth_weights <- function(a, a.out, h, a_grid, kernel) {
      stopifnot(kernel %in% c("gaussian", "boundary_gaussian", "epanechnikov"),
                length(a_grid) >= 3, all(diff(a_grid) > 0))
      bounds <- range(a_grid)
      distance <- min(c(a.out - bounds[1], bounds[2] - a.out))
      stopifnot(distance > 0)
      if (kernel == "gaussian" && distance/h < 5.9) stop("Increase Gaussian integration padding.")
      if (kernel == "epanechnikov" && h > distance + 1e-12) stop("Kernel extends beyond support.")

      u <- outer(a, a.out, "-")
      lo <- outer(head(a_grid, -1), a.out, "-")
      hi <- outer(tail(a_grid, -1), a.out, "-")
      if (kernel == "epanechnikov") {
        Q <- 1.5*u/h^3*(abs(u) < h)
        left <- pmax(lo, -h); right <- pmin(hi, h)
        right[right < left] <- left[right < left]
        I0 <- 0.75/h^3*(right^2 - left^2)
        I1 <- 0.5/h^3*(right^3 - left^3)
      } else {
        A <- rep(0, length(a.out)); B <- rep(1/h^2, length(a.out))
        if (kernel == "boundary_gaussian") {
          # q(t,z) = K_h(t-z) * (A + B*(t-z)); integral(q)=0, integral(t*q)=1.
          left <- (bounds[1] - a.out)/h; right <- (bounds[2] - a.out)/h
          S0 <- normal_mass(left, right)
          S1 <- h*(dnorm(left) - dnorm(right))
          S2 <- h^2*(S0 + left*dnorm(left) - right*dnorm(right))
          variance <- S2/S0 - (S1/S0)^2
          stopifnot(all(is.finite(variance) & variance > 0), all(S0 > 0))
          B <- 1/(S0*variance)
          A <- -S1/S0*B
        }
        Q <- dnorm(u/h)/h * sweep(sweep(u, 2, B, "*"), 2, A, "+")
        M0 <- normal_mass(lo/h, hi/h)
        M1 <- h*(dnorm(lo/h) - dnorm(hi/h))
        M2 <- h^2*(M0 + lo/h*dnorm(lo/h) - hi/h*dnorm(hi/h))
        I0 <- sweep(M0, 2, A, "*") + sweep(M1, 2, B, "*")
        I1 <- sweep(M1, 2, A, "*") + sweep(M2, 2, B, "*")
      }
      Q[a < bounds[1] | a > bounds[2], ] <- 0
      # Integrate the piecewise-linear interpolant of the cached predictions.
      left_weights <- sweep(hi*I0 - I1, 1, diff(a_grid), "/")
      right_weights <- sweep(I1 - lo*I0, 1, diff(a_grid), "/")
      n_grid <- length(a_grid)
      W <- matrix(0, n_grid, length(a.out))
      W[1:(n_grid - 1), ] <- left_weights
      W[2:n_grid, ] <- W[2:n_grid, , drop = FALSE] + right_weights
      return(list(observed = Q, integral = W))
    }

    prepare_smooth <- function(y, a, x, family, sl_lib, support,
                               npts_int = 501, epsilon = 0.05,
                               kernel = "gaussian", ifs = FALSE) {
      dat <- prepare_inputs(y, a, x, family)
      y <- dat$y; x <- dat$x; family <- dat$family
      n <- length(a); p <- ncol(y)
      a_grid <- seq(support[1], support[2], length.out = npts_int)
      split_index <- sample(rep(1:2, length.out = n))
      folds <- vector("list", 2)

      for (split in 1:2) {
        train <- which(split_index != split)
        test <- which(split_index == split)
        dens <- fit_density(a, x, train, sl_lib, epsilon)
        pi_test <- eval_density(dens, a[test], test)
        ipw <- matrix(NA_real_, length(test), p)
        mu <- vector("list", p)
        for (j in seq_len(p)) {
          xa_train <- data.frame(a = a[train], x[train, , drop = FALSE])
          xa_test <- data.frame(a = a[test], x[test, , drop = FALSE])
          mod <- fit_sl(y[train, j], xa_train, xa_test, family[j], sl_lib)
          ipw[, j] <- (y[test, j] - mod$pred)/pi_test
          mu[[j]] <- predict_grid(mod, x[test, , drop = FALSE], a_grid, means_only = !ifs)
        }
        folds[[split]] <- list(rows = test, a = a[test], ipw = ipw, mu = mu)
      }
      return(list(n = n, p = p, names = colnames(y), folds = folds,
                  grid = a_grid, kernel = kernel, with_ifs = ifs,
                  split_index = split_index))
    }

    eval_smooth_precomp <- function(prep, a.out, h, ifs = prep$with_ifs) {
      stopifnot(length(h) %in% c(1, prep$p), all(is.finite(h) & h > 0),
                !ifs || prep$with_ifs)
      h <- rep(h, length.out = prep$p)
      D <- length(a.out)
      fits <- vector("list", prep$p)

      for (k in seq_len(prep$p)) {
        est <- numeric(D)
        phi <- if (ifs) matrix(NA_real_, prep$n, D) else NULL
        for (dat in prep$folds) {
          n_test <- length(dat$rows)
          mu_bar <- if (prep$with_ifs) colMeans(dat$mu[[k]]) else dat$mu[[k]]
          for (start in seq(1, D, by = 200)) {
            cols <- start:min(start + 199, D)
            weights <- smooth_weights(dat$a, a.out[cols], h[k], prep$grid, prep$kernel)
            sums <- c(crossprod(dat$ipw[, k], weights$observed)) +
              n_test*c(crossprod(mu_bar, weights$integral))
            est[cols] <- est[cols] + sums/prep$n
            if (ifs) {
              values <- weights$observed*dat$ipw[, k] + dat$mu[[k]] %*% weights$integral
              phi[dat$rows, cols] <- sweep(values, 2, colMeans(values), "-")
            }
          }
        }
        fits[[k]] <- fit_result(est, phi)
      }
      names(fits) <- prep$names
      return(fits)
    }

    ######## 5. LIV and confidence interval summaries ########

    combine_liv <- function(numer, denom) {
      est1 <- numer$est; est2 <- denom$est
      stopifnot(identical(dim(numer$ifs), dim(denom$ifs)), !is.null(numer$ifs))
      phi <- sweep(numer$ifs, 2, est2, "/") -
        sweep(denom$ifs, 2, est1/est2^2, "*")
      fit <- fit_result(est1/est2, phi)
      fit$est1 <- est1; fit$est2 <- est2
      fit$denominator_se <- denom$sd_error
      return(fit)
    }

    summarize_wald <- function(est, se, truth, zcrit = qnorm(0.975)) {
      stopifnot(identical(dim(est), dim(se)), ncol(est) == length(truth),
                all(is.finite(truth)))
      error <- sweep(est, 2, truth, "-")
      length_ci <- 2*zcrit*se
      valid <- is.finite(est) & is.finite(se) & se >= 0 & is.finite(length_ci)
      covered <- matrix(FALSE, nrow(est), ncol(est))
      covered[valid] <- abs(error[valid]) <= zcrit*se[valid]
      length_ci[!valid] <- NA_real_
      # Failed intervals count as noncoverage; do not silently drop them from length.
      return(list(avg_cover = mean(covered), avg_length = mean(length_ci),
                  cover_prob = colMeans(covered), length_by_point = colMeans(length_ci),
                  cov_ind = covered, interval_length = length_ci,
                  invalid = sum(!valid), failed_reps = sum(rowSums(!valid) > 0),
                  coverage_mcse = sd(rowMeans(covered))/sqrt(nrow(est)),
                  length_mcse = sd(rowMeans(length_ci))/sqrt(nrow(est))))
    }
  })

  ######## 5. NICU application ########

  application <- quote({
    ######## Application functions: preserved baseline implementations ########
    # Original application definitions are recorded at the source reference commit above.
    # Shared kernels and the universal ranger prediction method are supplied by utils.R.
    # epsilon and NICU_SL_LIB are initialized when liv_utils("application") is requested.
    # Function formals and bodies below are preserved; the unused erroneous duplicate
    # derivative from the old complier-class copy is deliberately omitted.

    .nicu_threads <- function() {
      n <- suppressWarnings(as.integer(Sys.getenv("LSB_DJOB_NUMPROC", "1")))
      if (is.na(n) || n < 1L) 1L else n
    }

    .nicu_ablock <- function() {
      n <- suppressWarnings(as.integer(Sys.getenv("NICU_ABLOCK", "2000")))
      if (is.na(n) || n < 1L) 2000L else n
    }

    .nicu_chunk <- function() {
      n <- suppressWarnings(as.integer(Sys.getenv("NICU_CHUNK", "4000")))
      if (is.na(n) || n < 1L) 4000L else n
    }

    .predict_agrid <- function(mod, X, a_seq, chunk = .nicu_chunk()) {
      n <- nrow(X); K <- length(a_seq)
      out <- matrix(NA_real_, nrow = n, ncol = K)
      for (.ib in split(seq_len(n), ceiling(seq_len(n)/chunk))) {
        .blk <- cbind(a = rep(a_seq, rep(length(.ib), K)), X[rep(.ib, K), , drop = FALSE])
        out[.ib, ] <- matrix(as.numeric(predict(mod, newdata = .blk)$pred),
                             nrow = length(.ib))
      }
      out
    }

    .ranger_p1 <- function(pred) {
      if (!is.matrix(pred)) return(pred)
      if ("1" %in% colnames(pred)) return(pred[, "1"])
      ## Degenerate fold: only one class was observed, so P(Y = 1) is 0 or 1.
      rep(if (identical(colnames(pred), "0")) 0 else 1, nrow(pred))
    }

    SL.ranger.mc <- function(Y, X, newX, family, obsWeights,
                             num.trees = 500, mtry = floor(sqrt(ncol(X))),
                             write.forest = TRUE,
                             probability = family$family == "binomial",
                             min.node.size = ifelse(family$family == "gaussian", 5, 1),
                             replace = TRUE,
                             sample.fraction = ifelse(replace, 1, 0.632),
                             num.threads = .nicu_threads(), verbose = FALSE, ...) {
      if (family$family == "binomial") Y <- as.factor(Y)
      if (is.matrix(X)) X <- data.frame(X)
      fit <- ranger::ranger(`_Y` ~ ., data = cbind(`_Y` = Y, X),
                            num.trees = num.trees, mtry = mtry,
                            min.node.size = min.node.size, replace = replace,
                            sample.fraction = sample.fraction, case.weights = obsWeights,
                            write.forest = write.forest, probability = probability,
                            num.threads = num.threads, verbose = verbose)
      pred <- predict(fit, data = newX, num.threads = num.threads)$predictions
      if (family$family == "binomial") pred <- .ranger_p1(pred)
      fit <- list(object = fit, num.threads = num.threads, verbose = verbose)
      class(fit) <- "SL.ranger.mc"
      list(pred = pred, fit = fit)
    }

    SL.gam.new <- function(..., cts.num = 5) {
      SL.gam(..., cts.num = 5)
    }

    smooth_est = function(y, a, x, a.out, h, nsplits = 2,
                             sl.lib.ps = NICU_SL_LIB,
                             sl.lib.outcome = NICU_SL_LIB, npts_int=100,
                             family="gaussian", ifs=T){
      # family = 'gaussian' if the outcome y is continuous, family = 'binomial' if the outcome is binary
      # ifs=T if influence functions are required in the outputs, ifs are used in variance calculations
      n = length(y)

      #first, divide the data into
      #a train-test split. Define the split indexes:
      splitIndex = sample(rep(1:nsplits, ceiling(n/nsplits))[1:n])

      #we will ultimately compute the estimated \psi_h
      #for each a in a.out.
      #This will be a matrix that collects
      #the estimated EIF values for each
      #observation and treatment combination.
      #rows are observations; columns are treatment values.
      # with ifs=FALSE only the COLUMN MEANS of this matrix are ever used
      # (see the return below), so we accumulate column sums instead of allocating
      # it.  In cv() a.out = c(test$a, a_seq), i.e. ~n/2 columns, which made this
      # matrix ~74 GB at n=192k -- by far the largest allocation in the pipeline.
      # Column sums are exact, so this is value-preserving.
      if (ifs) {
        thetah.ifvalues = matrix(0, nrow = n, ncol = length(a.out))
      } else {
        thetah.colsum = numeric(length(a.out))
      }


      #now we will repeat this process for
      #each sample split...
      for(split in 1:nsplits){
        #divide into training and testing
        #which splitIndex is equal to this split?
        train <- splitIndex != split
        test <- splitIndex == split
        if (nsplits == 1) {
          train <- test
        }
        #then, the datasets are
        y.train = y[train]
        y.test = y[test]
        a.train <- a[train]
        a.test <- a[test]

        a.min = min(a.test); a.max = max(a.test)
        a.seq = seq(a.min, a.max, length=npts_int)
        #it'll also be useful to have a covariate matrix
        #for the training data and for the test data.
        X.train = as.data.frame(x[train,])
        X.test = as.data.frame(x[test,])

        #first, estimate pi
        psMod.sl = SuperLearner(Y = a.train,
                                X = X.train, newX = X.test,
                                SL.library = sl.lib.ps)
        #thus, the mean estimate is (on the test data):
        meanA.est = psMod.sl$SL.predict
        #To flexibly estimate the variance, it'll be helpful
        #to first compute squared residuals from this model:
        meanA.est.train = as.numeric(predict(psMod.sl, newdata = X.train)$pred)
        piRes2 = (a.train - meanA.est.train)^2
        #Then, a flexible model for the variance is:
        pi2mod = SuperLearner(Y = piRes2,
                              X = X.train, newX = X.test,
                              SL.library = sl.lib.ps)
        varA.est = pmax(pi2mod$SL.predict, 1e-6)                       # variance floor
        varA.est.train = pmax(as.numeric(predict(pi2mod, newdata = X.train)$pred), 1e-6)
        #Then, \hat{\pi}(X, A) is:
        kde_eps <- density((a.train-meanA.est.train)/sqrt(varA.est.train), bw="SJ")
        a_std = (a.test - meanA.est) / sqrt(varA.est)
        piHat.XA_test <- approx(kde_eps$x, kde_eps$y, xout=a_std, rule = 2)$y/ sqrt(varA.est)
        piHat.XA_test <- ifelse(piHat.XA_test<=epsilon|is.na(piHat.XA_test), epsilon, piHat.XA_test)
        # piHat.XA = dnorm(data.test$a, mean = meanA.est, sd = sqrt(varA.est))

        #meanwhile, the estimated mu is...
        XA.train <- data.frame(x=x[train,],a=a[train])
        XA.test <- data.frame(x=x[test,],a=a[test])
        if (family=='gaussian'){
          muModel = SuperLearner(Y = y[train],
                                 X = XA.train,
                                 newX = XA.test,
                                 SL.library = sl.lib.outcome)
        }else{
          muModel = SuperLearner(Y = y[train],
                                 X = XA.train,
                                 newX = XA.test,
                                 SL.library = sl.lib.outcome, family=binomial())
        }


        #First, compute \hat{\mu}(X, A):
        muHat.XA_test = as.numeric(predict(muModel)$pred)

        #computing the IPW residuals
        ipwRes = (y[test] - muHat.XA_test)/piHat.XA_test

        #It'll be useful to put this into an n * length(a.eval) matrix,
        #where each column is just ipwRes
        # ipwRes.mat = matrix(rep(ipwRes, length(a.eval)),
        #                     ncol = length(a.eval))

        #now produce a matrix of estimates from the mu model,
        #where the rows correspond to subjects and the columns
        #correspond to the a.seq.
        #Thus, we must create a new data.frame, where
        #each row corresponds to a subject/a.seq combination.
        #first, create the covariate data
        # built in row chunks: the whole (n_test * length(a.seq)) frame is ~9.6M rows
        # at the full sample size.
        n.te <- length(y.test)
        muHat.a0 = matrix(NA_real_, nrow = n.te, ncol = length(a.seq))
        for (.ch in split(seq_len(n.te), ceiling(seq_len(n.te)/.nicu_chunk()))){
          .pd <- X.test[rep(.ch, length(a.seq)), , drop=FALSE]
          .pd$a <- rep(a.seq, rep(length(.ch), length(a.seq)))
          colnames(.pd) <- colnames(XA.train)
          muHat.a0[.ch, ] <- matrix(as.numeric(predict(muModel, newdata = .pd)$pred),
                                    ncol = length(a.seq))
        }
        rm(.pd); gc(FALSE)
        #Note that this is \hat{mu}(X, a_0) in the paper,
        #which is used within the integral of the estimator.

        #when computing the integral manually,
        #we need to know the "gap" between the a0s
        #(in order to compute a Riemann sum)
        a.seq.len = a.seq[2] - a.seq[1]

        #Now we just need to compute the kernel terms,
        #which we'll store in matrices.
        # the kernel/psi matrices are (n_test x length(a.out)).  They are
        # now built one COLUMN BLOCK of a.out at a time, which caps peak memory at
        # NICU_ABLOCK columns instead of all of them.  Columns are independent, so
        # the result is identical to the unblocked version.
        for (.blk in split(seq_along(a.out), ceiling(seq_along(a.out)/.nicu_ablock()))){
          #kernel.A: n_test * length(.blk); column j is K_h(A) for a.out[.blk][j].
          kernel.A = matrix(sapply(a.out[.blk], gaussianKernel_deriv, A = a[test], h = h),
                            ncol = length(.blk))
          #kernel.a0: length(a.seq) * length(.blk)
          kernel.a0 = matrix(sapply(a.out[.blk], gaussianKernel_deriv, A = a.seq, h = h),
                             ncol = length(.blk))

          #the estimator consists of two terms.
          #The first term is:
          psih.1 = kernel.A*c(ipwRes)

          #The second term then is:
          psih.2 = a.seq.len*muHat.a0%*%kernel.a0

          #then, the IF values are
          if (ifs) {
            thetah.ifvalues[test, .blk] = - psih.1 - psih.2
          } else {
            thetah.colsum[.blk] = thetah.colsum[.blk] + colSums(- psih.1 - psih.2)
          }
        }
        rm(kernel.A, kernel.a0, psih.1, psih.2, muHat.a0); gc(FALSE)
      }
      if(ifs==F){
        return(thetah.colsum/n)   # == colMeans(thetah.ifvalues)
      }
      else{
        return(list(est=colMeans(thetah.ifvalues), ifs=thetah.ifvalues))
      }
    }

    dctseff = function(y, a, x, a.out, h, n_pts = 100, sl_lib = NICU_SL_LIB, family="gaussian", ifs=T, parallel=T){
      # family = 'gaussian' if the outcome y is continuous, family = 'binomial' if the outcome is binary
      # ifs=T if influence functions are required in the outputs, ifs are used in variance calculations

      require(SuperLearner)
      # require(lokern)
      require(KernSmooth)
      if(parallel){
        num_cores <- .nicu_threads()
        # FORK workers inherit the parent's loaded packages and existing
        # objects copy-on-write, so they start far cheaper than PSOCK workers (which
        # re-load SuperLearner et al. in each process).  foreach still ships the loop
        # variables either way.  PSOCK is the fallback off Unix.
        cl <- makeCluster(num_cores, type = if (.Platform$OS.type == "unix") "FORK" else "PSOCK")
        registerDoParallel(cl)  # Register the parallel backend
        on.exit(stopCluster(cl), add = TRUE)  # Ensure cleanup
      }


      n = length(y); thetahats = matrix(NA, nrow=3, ncol=length(a.out))
      # colnamex <- colnames(x)
      dat = data.frame(y=y, a=a, x)

      if (ifs){
        theta_ifs <- matrix(NA, nrow=n, ncol=length(a.out))
      }
      ### 1. split samples into train and test ###
      split_index = sample(1:3, size=n, replace = T)
      for(split in 1:3){

        train1 = dat[split_index %% 3== split%%3, ]
        train2 <- dat[split_index %% 3== (split+1)%%3,]
        test <- dat[split_index %% 3== (split+2)%%3,]
        # n_train = nrow(train)
        # shuffled_train = train[sample(n_train), ]
        #
        # half_point = floor(n_train / 2)
        # d1 = shuffled_train[1:half_point, ]
        # d2 = shuffled_train[(half_point + 1):n_train, ]

        x_train1 = subset(train1, select=-c(a,y))
        x_train2 = subset(train2, select=-c(a,y)); x_test = subset(test, select=-c(a,y))

        n1 = nrow(train1); n2 = nrow(x_train2); n3 = nrow(test)

        ### 2. nuisance function training ###

        # set up evaluation points and matrices for predictions
        a_min = min(test$a); a_max = max(test$a)
        a_vals = seq(a_min, a_max, length.out=n_pts)

        # xa_new = rbind(cbind(x_test, a=test$a),
        #                cbind(x_test[rep(1:n2,length(a_vals)),],
        #                      a=rep(a_vals, rep(n2,length(a_vals))) ))

        # x_new = xa_new[,-dim(xa_new)[2]]
        # x_new = data.frame(x_new)

        # xa_new -- the (n2 x n_pts) cross product of the train2 rows with the
        # a-grid -- is NO LONGER materialised, and neither is x_new.  At n=192k
        # xa_new is 6,402,600 rows / 1.23 GB, rbind() made a second copy, and x_new
        # made a third as a 23-column matrix (1.77 GB) that was never read anywhere.
        # Stage 1 died exactly this way at -M 72GB on a 9.6M-row block; see
        # .predict_agrid() and the prediction block further down.
        #   xa_new[k, ] for k = (j-1)*n2 + i  was  (x_train2[i, ], a = a_vals[j]),
        # which is the column-major order .predict_agrid() returns.
        x_train1 = data.frame(x_train1)
        xa_train1 = subset(train1, select=-c(y))
        xa_test = subset(test, select=-c(y))

        # estimate nuisance functions via super learner
        meanA_mod = SuperLearner(Y = train1$a,
                                 X = x_train1, newX = rbind(x_train1, x_train2, x_test),
                                 SL.library = sl_lib)
        print(paste("Number of NA in mean of treatment", sum(is.na(meanA_mod$SL.predict))))
        meanA_pred1 <- meanA_mod$SL.predict[1:n1]
        meanA_pred2 <- meanA_mod$SL.predict[(n1+1):(n1+n2)]
        meanA_pred_test <- meanA_mod$SL.predict[(n1+n2+1):(n1+n2+n3)]
        # pimod_vals = pi_mod$SL.predict


        varA_mod = SuperLearner(Y = (train1$a - meanA_pred1)^2,
                                X = x_train1, newX = rbind(x_train1, x_train2, x_test),
                                SL.library = sl_lib)
        print(paste("Number of NA in variance of treatment", sum(is.na(varA_mod$SL.predict))))
        varA_pred1 <- varA_mod$SL.predict[1:n1]
        varA_pred2 <- varA_mod$SL.predict[(n1+1):(n1+n2)]
        varA_pred_test <- varA_mod$SL.predict[(n1+n2+1):(n1+n2+n3)]
        # the variance SuperLearner can predict <= 0, making sqrt() NaN and
        # crashing the density(bw="SJ") call below.  Floor it away from zero.
        varA_pred1 <- pmax(varA_pred1, 1e-6)
        varA_pred2 <- pmax(varA_pred2, 1e-6)
        varA_pred_test <- pmax(varA_pred_test, 1e-6)

        # The outcome regression is predicted at two sets of points: the test rows
        # themselves, and the cross product of the train2 rows with the a-grid used
        # for the integral term.  They are predicted SEPARATELY and concatenated,
        # grid block first, so that the extractions below index the block they name.
        #
        # Predicting separately also keeps the memory bounded: the cross product is
        # n2 x n_pts rows (6.4M at the full sample size) and is never materialised as
        # a single frame -- .predict_agrid() builds it .nicu_chunk() rows at a time.
        if (family=='gaussian'){
          meanY_mod = SuperLearner(Y = train1$y,
                                   X = xa_train1,
                                   SL.library = sl_lib, family=gaussian())
        }else{
          meanY_mod = SuperLearner(Y = train1$y,
                                   X = xa_train1,
                                   SL.library = sl_lib, family=binomial())
        }

        # predict() consumes random numbers, so the stream is restored afterwards to
        # keep every downstream draw independent of how the prediction was blocked.
        .mu_rng  <- get(".Random.seed", envir = globalenv())
        .p_new   <- as.numeric(.predict_agrid(meanY_mod, x_train2, a_vals))
        .p_test  <- as.numeric(predict(meanY_mod, newdata = xa_test)$pred)
        assign(".Random.seed", .mu_rng, envir = globalenv())
        .mu_all  <- c(.p_new, .p_test)
        .n_new   <- n2 * length(a_vals)
        stopifnot(length(.mu_all) == .n_new + nrow(test))
        rm(.mu_rng, .p_new, .p_test); gc(FALSE)

        meanY_pred = .mu_all[1:.n_new]
        meanY_pred_test <- .mu_all[(1+.n_new):(nrow(test)+.n_new)]
        rm(.mu_all)
        print(paste("Number of NA in mean of outcome", sum(is.na(meanY_mod$SL.predict))))


        # construct estimated pi/varpi/mu values
        kde_eps <- density((train1$a-meanA_pred1)/sqrt(varA_pred1), bw="SJ")

        # was xa_new$a, which is exactly this and needs no 24-column frame.
        a_std = (rep(a_vals, rep(n2, n_pts)) - rep(meanA_pred2, n_pts)) / sqrt(rep(varA_pred2, n_pts))
        pi_pred_vals <- approx(kde_eps$x, kde_eps$y, xout=a_std, rule = 2)$y/ sqrt(rep(varA_pred2, n_pts))
        pi_pred_vals <- ifelse(pi_pred_vals<=epsilon|is.na(pi_pred_vals), epsilon, pi_pred_vals)
        # pihat_vals = approx(density(a_std)$x, density(a_std[1:n2])$y, xout = a_std)$y / sqrt(pi2mod_vals)
        pi_pred_test <- approx(kde_eps$x, kde_eps$y, xout=(test$a-meanA_pred_test)/sqrt(varA_pred_test), rule = 2)$y/ sqrt(varA_pred_test)
        pi_pred_test <- ifelse(pi_pred_test<=epsilon|is.na(pi_pred_test), epsilon, pi_pred_test)
        # pihat = pihat_vals[1:n2]


        pi_pred_mat = matrix(pi_pred_vals, nrow = n2, ncol = n_pts)
        # print(dim(pi_pred_mat))
        f_pred = predict(smooth.spline(a_vals, apply(pi_pred_mat, 2, mean, na.rm=T)), x = test$a)$y
        # muhat = muhat_vals[1:n2]

        mu_pred_mat = matrix(meanY_pred, nrow = n2, ncol = n_pts)

        tau0_pred = predict(smooth.spline(a_vals, apply(mu_pred_mat, 2, mean, na.rm=T)), x = test$a)$y

        # mhat.mat = matrix(rep(apply(muhat.mat, 2, mean), n), byrow = T, nrow = n)

        # fhat = mean(pihat/varpihat); tau0hat = mean(muhat)
        # print(paste('fhat:', fhat))
        # print(paste('tau0hat:', tau0hat))

        ### 3. form adjusted/pseudo outcome xi ###
        pseudo_out = (test$y - meanY_pred_test) / (pi_pred_test / f_pred) + tau0_pred
        print(paste("Number of NA in pseudo-outcomes", sum(is.na(pseudo_out))))

        ### 4. local polynomial regression ###
        # bws <- seq(from=0.1,to=4,by=0.06)
        # mses <- numeric(length(bws))
        # for (h in seq_along(bws)){
        #   model_fit <- locpoly(x=test$a, y=pseudo_out, drv=1, bandwidth=bws[h])
        #   res <- approx(model_fit, xout = a.out, rule = 2)$y
        #   mses[h] <- mean((res-true.out)^2)
        # }
        # h_opt <- bws[which.min(mses)]
        model_fit = locpoly(x=test$a, y=pseudo_out, drv=1, bandwidth=h)
        thetahats[split,] = approx(model_fit, xout = a.out, rule = 2)$y
        if(ifs){
          a_points <- train2[sample(1:n2,min(100, n2), replace=F),]$a
          # build/predict the (test obs x a_points) frame in row chunks so
          # the full n3*n_ap frame is never materialised at once.  Per-row
          # predictions are chunk-independent, so this is value-preserving.
          n_ap <- length(a_points)
          mu_evals_mat <- matrix(NA_real_, nrow=n_ap, ncol=n3)
          for (.ch in split(seq_len(n3), ceiling(seq_len(n3)/.nicu_chunk()))){
            .xa <- cbind(x_test[rep(.ch, rep(n_ap, length(.ch))), , drop=FALSE],
                         a = rep(a_points, length(.ch)))
            mu_evals_mat[, .ch] <- matrix(predict(meanY_mod, newdata=.xa)$pred, nrow=n_ap)
          }
          rm(.xa); gc(FALSE)
          if (parallel){
            ifs_test <- foreach(j=seq_along(a.out), .combine='cbind', .export='gaussianKernel') %dopar%{
              g <- matrix(0, nrow=n3, ncol=3)
              g[,1] <- 1
              g[,2] <- (test$a-a.out[j])/h
              g[,3] <- g[,2]^2
              K <- gaussianKernel(test$a, a.out[j], h)
              # t(g) %*% diag(K) %*% g is written t(g) %*% (K*g): algebraically the
              # same, without materialising an n3 x n3 dense diagonal (~33 GB at the
              # full sample size).
              D_hat <- t(g)%*%(K*g)/n3
              cross_moment <- t(g) %*% (K*pseudo_out)/n3
              beta_hat <- solve(D_hat)%*%cross_moment
              # likewise t(g) %*% diag(w) is written t(g*w).
              term1 <- c((solve(D_hat)%*%t(g*(K*(pseudo_out-c(g%*%beta_hat)))))[2,])
              K2 <- gaussianKernel(a_points, a.out[j], h)
              g_eval <- matrix(0, nrow=length(a_points), ncol=3)
              g_eval[,1] <- 1
              g_eval[,2] <- (a_points-a.out[j])/h
              g_eval[,3] <- g_eval[,2]^2
              term2 <- c((solve(D_hat) %*% (t(g_eval) %*% (mu_evals_mat*K2)/length(a_points)))[2,])
              term3 <- c(beta_hat)[2]
              (term1+term2-term3)/h
            }
            theta_ifs[split_index %% 3== (split+2)%%3,] <- ifs_test
          }
          else{
            for (j in seq_along(a.out)){
              g <- matrix(0, nrow=n3, ncol=3)
              g[,1] <- 1
              g[,2] <- (test$a-a.out[j])/h
              g[,3] <- g[,2]^2
              K <- gaussianKernel(test$a, a.out[j], h)
              # t(g) %*% diag(K) %*% g is written t(g) %*% (K*g): algebraically the
              # same, without materialising an n3 x n3 dense diagonal (~33 GB at the
              # full sample size).
              D_hat <- t(g)%*%(K*g)/n3
              cross_moment <- t(g) %*% (K*pseudo_out)/n3
              beta_hat <- solve(D_hat)%*%cross_moment
              # likewise t(g) %*% diag(w) is written t(g*w).
              term1 <- c((solve(D_hat)%*%t(g*(K*(pseudo_out-c(g%*%beta_hat)))))[2,])
              # a_points <- train2[sample(1:n2,min(100, n2), replace=F),]$a
              # xa_new_var <- cbind(x_test[rep(1:n3, rep(length(a_points), n3)),], a=rep(a_points, n3))
              # mu_evals <- predict(meanY_mod, newdata = xa_new_var)$pred
              # mu_evals_mat <- matrix(mu_evals, nrow=length(a_points))
              K2 <- gaussianKernel(a_points, a.out[j], h)
              g_eval <- matrix(0, nrow=length(a_points), ncol=3)
              g_eval[,1] <- 1
              g_eval[,2] <- (a_points-a.out[j])/h
              g_eval[,3] <- g_eval[,2]^2
              term2 <- c((solve(D_hat) %*% (t(g_eval) %*% (mu_evals_mat*K2)/length(a_points)))[2,])
              term3 <- c(beta_hat)[2]
              theta_ifs[split_index %% 3== (split+2)%%3,j] <- (term1+term2-term3)/h
            }
          }
          rm(meanA_mod, varA_mod, meanY_mod, mu_evals_mat)
          gc()
        }

      }
      if (ifs){
        return(list(est=colMeans(thetahats), ifs=theta_ifs))
      }else{
        return(colMeans(thetahats))
      }
    }

    npliv_lp = function(y, a, x, z, z.out, h1, h2, family.y, family.a='binomial'){
      # family.y, family.a specify the type of y,a. By default a is binary in LIV curves.
      numer = dctseff(y, z, x, a.out=z.out, h1, family=family.y, ifs=T); denom = dctseff(a, z, x, a.out=z.out, h2, family=family.a, ifs=T)
      ifs1 <- t(numer$ifs)
      ifs2 <- t(denom$ifs)
      est1 <- numer$est
      est2 <- denom$est
      ifs_ratio <- ifs1/est2-ifs2*est1/(est2^2)
      sd_est <- apply(ifs_ratio, 1, sd)/sqrt(length(y))
      return(list(est1 = est1, est2 = est2, liv=est1/est2, sd_error=sd_est))
    }

    npliv_smooth <- function(y, a, x, z, z.out, h1, h2, family.y, family.a='binomial'){
      # family.y, family.a specify the type of y,a. By default a is binary in LIV curves.
      numer = smooth_est(y, z, x, a.out=z.out, h1, family=family.y, ifs=T); denom = smooth_est(a, z, x, a.out=z.out, h2, family=family.a,ifs=T)
      ifs1 <- t(numer$ifs)
      ifs2 <- t(denom$ifs)
      est1 <- numer$est
      est2 <- denom$est
      ifs_ratio <- ifs1/est2-ifs2*est1/(est2^2)
      sd_est <- apply(ifs_ratio, 1, sd)/sqrt(length(y))
      return(list(est=est1/est2, sd_error=sd_est))
    }

    cv = function(y, a, x, hs, method, sl_lib = NICU_SL_LIB, n_pts=100, family.y='gaussian')
    {
      # method can be "lp" or "smooth"
      # family.y specifies the type of the outcome y.
      # When y is the treatment and a is the IV, set family.y='binomial' in LIV settings.
      # When y is the outcome and a is the IV, set family.y='gaussian' in LIV settings.
      dat = data.frame(y,a,x); n = nrow(dat)

      #sl_lib = c("SL.earth", "SL.gam",
      #           "SL.glm", "SL.glm.interaction",
      #           "SL.mean", "SL.ranger.mc", "SL.rpart")

      risks = matrix(0, nrow=length(hs), ncol=2)
      n_split = 2
      split_index = sample(rep(1:n_split, ceiling(n/n_split))[1:n])
      for (split in 1:n_split){
        train = dat[split_index != split, ]; test = dat[split_index == split, ]
        n1 = nrow(train); n2 = nrow(test)
        ## set up data for training ##
        x_train = subset(train, select=-c(a,y)); x_test = subset(test, select=-c(a,y))
        a_seq = seq(min(test$a), max(test$a), length.out = n_pts)
        ax_train = subset(train, select=-c(y)); ax_test = subset(test, select=-c(y))
        # The n2 x n_pts cross product is never materialised; see .predict_agrid().
        stopifnot(identical(colnames(ax_train), c("a", colnames(x_test))))

        ## mu function used for residual term and integral
        if(family.y=='gaussian'){
          meanY_mod = SuperLearner(Y = train$y,
                                   X = ax_train,
                                   SL.library = sl_lib)
        }else{
          meanY_mod = SuperLearner(Y = train$y,
                                   X = ax_train,
                                   SL.library = sl_lib, family=binomial())
        }

        # predict() consumes random numbers (ranger).  Without this save/restore
        # every downstream draw -- meanA_mod, varA_mod, density(bw="SJ") and the
        # bandwidth loop -- would depend on how the prediction was blocked.  The
        # bandwidth loop below uses the same technique.
        .mu_rng <- get(".Random.seed", envir = globalenv())
        meanY_pred_mat  <- .predict_agrid(meanY_mod, x_test, a_seq)  # n2 x n_pts, for the integral
        meanY_pred_test <- as.numeric(predict(meanY_mod, newdata = ax_test)$pred)
        assign(".Random.seed", .mu_rng, envir = globalenv())
        rm(.mu_rng); gc(FALSE)

        # pi function used for the residual term
        meanA_mod = SuperLearner(Y = train$a,
                                 X = x_train, newX = rbind(x_train, x_test),
                                 SL.library = sl_lib)
        meanA_pred <- meanA_mod$SL.predict[1:n1]
        meanA_pred_test <- meanA_mod$SL.predict[(n1+1):(n1+n2)]

        varA_mod = SuperLearner(Y = (train$a - meanA_pred)^2,
                                X = x_train, newX = rbind(x_train, x_test),
                                SL.library = sl_lib)
        varA_pred <- varA_mod$SL.predict[1:n1]
        varA_pred_test <- varA_mod$SL.predict[(n1+1):(n1+n2)]
        # floor predicted variances away from zero (see dctseff).
        varA_pred <- pmax(varA_pred, 1e-6)
        varA_pred_test <- pmax(varA_pred_test, 1e-6)

        kde_eps <- density((train$a-meanA_pred)/sqrt(varA_pred), bw="SJ")
        a_std = (test$a - meanA_pred_test) / sqrt(varA_pred_test)
        pi_pred_test <- approx(kde_eps$x, kde_eps$y, xout=a_std, rule = 2)$y/ sqrt(varA_pred_test)
        pi_pred_test <- ifelse(pi_pred_test<=epsilon|is.na(pi_pred_test), epsilon, pi_pred_test)

        # marginal density f
        kde_a <- density(train$a, bw="SJ")
        density_a_seq <- approx(kde_a$x, kde_a$y, xout=a_seq, rule = 2)$y


        # Freeze the RNG state on entry to the bandwidth loop and restore it at the
        # top of every iteration, so every h sees an IDENTICAL random stream and the
        # risk curve compares bandwidths rather than bandwidths plus nuisance noise.
        # It also makes one multi-h call give the same risks as separate per-h calls,
        # so the grid can be split across jobs however is convenient.
        if (!exists(".Random.seed", envir = globalenv())) stats::runif(1)
        h_rng_state <- get(".Random.seed", envir = globalenv())
        for (i in 1:length(hs)){
          assign(".Random.seed", h_rng_state, envir = globalenv())
          ## an individual bandwidth can be infeasible -- a very small h
          ## leaves too few points inside the kernel window for the local fit.  It
          ## must not take the rest of the grid down with it: one array element now
          ## covers several bandwidths, and combine-cv.R needs every part file before
          ## it will assemble a curve, so an uncaught error here would discard the
          ## whole (method, variable, epsilon) cell.  A failed h gets risk = NA and
          ## is dropped, with a warning, when the curve is assembled.
          theta_hat <- try({
            if (method=='lp'){
              dctseff(y=train$y, train$a, x_train, a.out=c(test$a, a_seq), hs[i], n_pts = 100, family=family.y, ifs=F, parallel=F)
            } else if(method=='smooth'){
              smooth_est(y=train$y, train$a, x_train, a.out=c(test$a, a_seq), hs[i], family=family.y, ifs=F)
            }
          }, silent = TRUE)
          if (inherits(theta_hat, "try-error") || !all(is.finite(theta_hat))) {
            warning(sprintf("cv(): bandwidth h = %g failed or returned non-finite values; risk set to NA", hs[i]),
                    call. = FALSE, immediate. = TRUE)
            risks[i, split] <- NA_real_
            next
          }
          theta_hat_test <- theta_hat[1:n2]
          theta_hat_seq <- theta_hat[(n2+1):(n2+n_pts)]


          ## Fit the derivative for product of theta and f
          spline_fit <- smooth.spline(a_seq, density_a_seq*theta_hat_seq)
          spline_deri <- predict(spline_fit, c(test$a, a_seq), deriv = 1)$y
          deriv_test <- spline_deri[1:n2]
          deriv_seq <- spline_deri[(n2+1):(n2+n_pts)]

          # Calculate the risk
          integral <- c(meanY_pred_mat%*%deriv_seq*(a_seq[2]-a_seq[1]))
          risks[i,split] = mean(theta_hat_test^2 + 2*(integral +  deriv_test* (test$y-meanY_pred_test)/pi_pred_test))
        }
      }
      return(list(hs=hs, risks=apply(risks, 1, mean)))
    }

    drc = function(y, a, x, a.out, n_pts = 100, sl_lib = NICU_SL_LIB, family="gaussian", ifs=T){
      # family = 'gaussian' if the outcome y is continuous, family = 'binomial' if the outcome is binary
      # ifs=T if influence functions are required in the outputs, ifs are used in variance calculations

      require(SuperLearner)
      # require(lokern)
      require(KernSmooth)


      n = length(y); thetahats = matrix(NA, nrow=3, ncol=length(a.out))
      # colnamex <- colnames(x)
      dat = data.frame(y=y, a=a, x)

      if (ifs){
        theta_ifs <- matrix(NA, nrow=n, ncol=length(a.out))
      }
      ### 1. split samples into train and test ###
      split_index = sample(1:3, size=n, replace = T)
      for(split in 1:3){

        train1 = dat[split_index %% 3== split%%3, ]
        train2 <- dat[split_index %% 3== (split+1)%%3,]
        test <- dat[split_index %% 3== (split+2)%%3,]
        # n_train = nrow(train)
        # shuffled_train = train[sample(n_train), ]
        #
        # half_point = floor(n_train / 2)
        # d1 = shuffled_train[1:half_point, ]
        # d2 = shuffled_train[(half_point + 1):n_train, ]

        x_train1 = subset(train1, select=-c(a,y))
        x_train2 = subset(train2, select=-c(a,y)); x_test = subset(test, select=-c(a,y))

        n1 = nrow(train1); n2 = nrow(x_train2); n3 = nrow(test)

        ### 2. nuisance function training ###

        # set up evaluation points and matrices for predictions
        a_min = min(test$a); a_max = max(test$a)
        a_vals = seq(a_min, a_max, length.out=n_pts)

        # xa_new = rbind(cbind(x_test, a=test$a),
        #                cbind(x_test[rep(1:n2,length(a_vals)),],
        #                      a=rep(a_vals, rep(n2,length(a_vals))) ))

        # x_new = xa_new[,-dim(xa_new)[2]]
        # x_new = data.frame(x_new)

        # xa_new -- the (n2 x n_pts) cross product of the train2 rows with the
        # a-grid -- is NO LONGER materialised, and neither is x_new.  At n=192k
        # xa_new is 6,402,600 rows / 1.23 GB, rbind() made a second copy, and x_new
        # made a third as a 23-column matrix (1.77 GB) that was never read anywhere.
        # Stage 1 died exactly this way at -M 72GB on a 9.6M-row block; see
        # .predict_agrid() and the prediction block further down.
        #   xa_new[k, ] for k = (j-1)*n2 + i  was  (x_train2[i, ], a = a_vals[j]),
        # which is the column-major order .predict_agrid() returns.
        x_train1 = data.frame(x_train1)
        xa_train1 = subset(train1, select=-c(y))
        xa_test = subset(test, select=-c(y))

        # estimate nuisance functions via super learner
        meanA_mod = SuperLearner(Y = train1$a,
                                 X = x_train1, newX = rbind(x_train1, x_train2, x_test),
                                 SL.library = sl_lib)
        print(paste("Number of NA in mean of treatment", sum(is.na(meanA_mod$SL.predict))))
        meanA_pred1 <- meanA_mod$SL.predict[1:n1]
        meanA_pred2 <- meanA_mod$SL.predict[(n1+1):(n1+n2)]
        meanA_pred_test <- meanA_mod$SL.predict[(n1+n2+1):(n1+n2+n3)]
        # pimod_vals = pi_mod$SL.predict


        varA_mod = SuperLearner(Y = (train1$a - meanA_pred1)^2,
                                X = x_train1, newX = rbind(x_train1, x_train2, x_test),
                                SL.library = sl_lib)
        print(paste("Number of NA in variance of treatment", sum(is.na(varA_mod$SL.predict))))
        varA_pred1 <- varA_mod$SL.predict[1:n1]
        varA_pred2 <- varA_mod$SL.predict[(n1+1):(n1+n2)]
        varA_pred_test <- varA_mod$SL.predict[(n1+n2+1):(n1+n2+n3)]
        # the variance SuperLearner can predict <= 0, making sqrt() NaN and
        # crashing the density(bw="SJ") call below.  Floor it away from zero.
        varA_pred1 <- pmax(varA_pred1, 1e-6)
        varA_pred2 <- pmax(varA_pred2, 1e-6)
        varA_pred_test <- pmax(varA_pred_test, 1e-6)

        # The outcome regression is predicted at two sets of points: the test rows
        # themselves, and the cross product of the train2 rows with the a-grid used
        # for the integral term.  They are predicted SEPARATELY and concatenated,
        # grid block first, so that the extractions below index the block they name.
        #
        # Predicting separately also keeps the memory bounded: the cross product is
        # n2 x n_pts rows (6.4M at the full sample size) and is never materialised as
        # a single frame -- .predict_agrid() builds it .nicu_chunk() rows at a time.
        if (family=='gaussian'){
          meanY_mod = SuperLearner(Y = train1$y,
                                   X = xa_train1,
                                   SL.library = sl_lib, family=gaussian())
        }else{
          meanY_mod = SuperLearner(Y = train1$y,
                                   X = xa_train1,
                                   SL.library = sl_lib, family=binomial())
        }

        # predict() consumes random numbers, so the stream is restored afterwards to
        # keep every downstream draw independent of how the prediction was blocked.
        .mu_rng  <- get(".Random.seed", envir = globalenv())
        .p_new   <- as.numeric(.predict_agrid(meanY_mod, x_train2, a_vals))
        .p_test  <- as.numeric(predict(meanY_mod, newdata = xa_test)$pred)
        assign(".Random.seed", .mu_rng, envir = globalenv())
        .mu_all  <- c(.p_new, .p_test)
        .n_new   <- n2 * length(a_vals)
        stopifnot(length(.mu_all) == .n_new + nrow(test))
        rm(.mu_rng, .p_new, .p_test); gc(FALSE)

        meanY_pred = .mu_all[1:.n_new]
        meanY_pred_test <- .mu_all[(1+.n_new):(nrow(test)+.n_new)]
        rm(.mu_all)
        print(paste("Number of NA in mean of outcome", sum(is.na(meanY_mod$SL.predict))))


        # construct estimated pi/varpi/mu values
        kde_eps <- density((train1$a-meanA_pred1)/sqrt(varA_pred1), bw="SJ")

        # was xa_new$a, which is exactly this and needs no 24-column frame.
        a_std = (rep(a_vals, rep(n2, n_pts)) - rep(meanA_pred2, n_pts)) / sqrt(rep(varA_pred2, n_pts))
        pi_pred_vals <- approx(kde_eps$x, kde_eps$y, xout=a_std, rule = 2)$y/ sqrt(rep(varA_pred2, n_pts))
        pi_pred_vals <- ifelse(pi_pred_vals<=epsilon|is.na(pi_pred_vals), epsilon, pi_pred_vals)
        # pihat_vals = approx(density(a_std)$x, density(a_std[1:n2])$y, xout = a_std)$y / sqrt(pi2mod_vals)
        pi_pred_test <- approx(kde_eps$x, kde_eps$y, xout=(test$a-meanA_pred_test)/sqrt(varA_pred_test), rule = 2)$y/ sqrt(varA_pred_test)
        pi_pred_test <- ifelse(pi_pred_test<=epsilon|is.na(pi_pred_test), epsilon, pi_pred_test)
        # pihat = pihat_vals[1:n2]


        pi_pred_mat = matrix(pi_pred_vals, nrow = n2, ncol = n_pts)
        # print(dim(pi_pred_mat))
        f_pred = predict(smooth.spline(a_vals, apply(pi_pred_mat, 2, mean, na.rm=T)), x = test$a)$y
        # muhat = muhat_vals[1:n2]

        mu_pred_mat = matrix(meanY_pred, nrow = n2, ncol = n_pts)

        tau0_pred = predict(smooth.spline(a_vals, apply(mu_pred_mat, 2, mean, na.rm=T)), x = test$a)$y

        # mhat.mat = matrix(rep(apply(muhat.mat, 2, mean), n), byrow = T, nrow = n)

        # fhat = mean(pihat/varpihat); tau0hat = mean(muhat)
        # print(paste('fhat:', fhat))
        # print(paste('tau0hat:', tau0hat))

        ### 3. form adjusted/pseudo outcome xi ###
        pseudo_out = (test$y - meanY_pred_test) / (pi_pred_test / f_pred) + tau0_pred
        print(paste("Number of NA in pseudo-outcomes", sum(is.na(pseudo_out))))

        ### 4. local polynomial regression ###
        # bws <- seq(from=0.1,to=4,by=0.06)
        # mses <- numeric(length(bws))
        # for (h in seq_along(bws)){
        #   model_fit <- locpoly(x=test$a, y=pseudo_out, drv=1, bandwidth=bws[h])
        #   res <- approx(model_fit, xout = a.out, rule = 2)$y
        #   mses[h] <- mean((res-true.out)^2)
        # }
        # h_opt <- bws[which.min(mses)]
        h <- dpill(test$a, pseudo_out)
        model_fit = locpoly(x=test$a, y=pseudo_out, bandwidth=h)
        thetahats[split,] = approx(model_fit, xout = a.out, rule = 2)$y
        if(ifs){
            for (j in seq_along(a.out)){
              g <- matrix(0, nrow=n3, ncol=2)
              g[,1] <- 1
              g[,2] <- (test$a-a.out[j])/h
              K <- gaussianKernel(test$a, a.out[j], h)
              # t(g) %*% diag(K) %*% g is written t(g) %*% (K*g): algebraically the
              # same, without materialising an n3 x n3 dense diagonal (~33 GB at the
              # full sample size).
              D_hat <- t(g)%*%(K*g)/n3
              cross_moment <- t(g) %*% (K*pseudo_out)/n3
              beta_hat <- solve(D_hat)%*%cross_moment
              # likewise t(g) %*% diag(w) is written t(g*w).
              term1 <- c((solve(D_hat)%*%t(g*(K*(pseudo_out-c(g%*%beta_hat)))))[1,])
              a_points <- train2[sample(1:n2,min(500, n2), replace=F),]$a
              # build/predict the (test obs x a_points) frame in row chunks so
              # the full n3*n_ap frame is never materialised at once.  Per-row
              # predictions are chunk-independent, so this is value-preserving.
              n_ap <- length(a_points)
              mu_evals_mat <- matrix(NA_real_, nrow=n_ap, ncol=n3)
              for (.ch in split(seq_len(n3), ceiling(seq_len(n3)/.nicu_chunk()))){
                .xa <- cbind(x_test[rep(.ch, rep(n_ap, length(.ch))), , drop=FALSE],
                             a = rep(a_points, length(.ch)))
                mu_evals_mat[, .ch] <- matrix(predict(meanY_mod, newdata=.xa)$pred, nrow=n_ap)
              }
              rm(.xa); gc(FALSE)
              K2 <- gaussianKernel(a_points, a.out[j], h)
              g_eval <- matrix(0, nrow=length(a_points), ncol=2)
              g_eval[,1] <- 1
              g_eval[,2] <- (a_points-a.out[j])/h
              term2 <- c((solve(D_hat) %*% (t(g_eval) %*% (mu_evals_mat*K2)/length(a_points)))[1,])
              term3 <- c(beta_hat)[1]
              theta_ifs[split_index %% 3== (split+2)%%3,j] <- term1+term2-term3
            }
        }
      }
      if (ifs){
        return(list(est=colMeans(thetahats), ifs=theta_ifs))
      }else{
        return(colMeans(thetahats))
      }
    }

    comp_class = function(y, a, x, z, z.out, family.y, family.a='binomial'){
      # Compute a 2 by 2 matrix for treatment effects among the maximal complier class
      # (1,1) element is the estimated proportion of the complier
      # (2,1) element is the estimated variance for the proportion of the complier
      # (1,2) element is the estimated effects among the complier class
      # (2,2) element is the estimated variance for the estimated effects
      # family.y, family.a specify the type of y,a. By default a is binary.

      numer = drc(y,z,x,z.out, ifs=T, family=family.y); denom = drc(a,z,x,z.out, ifs=T, family=family.a)
      res <- matrix(NA, nrow=2, ncol=2)
      colnames(res) <- c('proportion', 'effect')
      rownames(res) <- c('est','sd')
      ifs1 <- c(numer$ifs[,2] - numer$ifs[,1]) # IF of the numerator
      ifs2 <- c(denom$ifs[,2] - denom$ifs[,1]) # IF of the denominator
      est1 <- numer$est[2]-numer$est[1]
      est2 <- denom$est[2]-denom$est[1]
      res[1,1] <- est2
      res[2,1] <- sd(ifs2)/sqrt(length(y))
      res[1,2] <- est1/est2
      ifs_ratio <- ifs1/est2-ifs2*est1/(est2^2)
      res[2,2] <- sd(ifs_ratio)/sqrt(length(y))
      return(res)
    }

    cdf_threshold <- function(a, x, z, z.out, family.a = "binomial") {
      if (length(z.out) != 2) stop("z.out must contain exactly two values: c(left, right).")
      if (length(a) != length(z)) stop("a and z must have the same length.")

      denom <- drc(a, z, x, z.out, ifs = TRUE, family = family.a)

      n   <- length(a)
      res <- matrix(NA_real_, nrow = 2, ncol = 2,
                    dimnames = list(c("est", "se"), c("left", "right")))
      res["est", "left"]  <- denom$est[1]
      res["se",  "left"]  <- sd(denom$ifs[, 1]) / sqrt(n)
      res["est", "right"] <- denom$est[2]
      res["se",  "right"] <- sd(denom$ifs[, 2]) / sqrt(n)
      res
    }

  })

  ######## 6. select a study without changing its calculations ########

  function(study, envir = parent.frame()) {
    stopifnot(is.character(study), length(study) == 1, !is.na(study),
              is.environment(envir))
    aliases <- c(main = "simu1_main_S7", s51 = "simu2_supp_S51",
                 sim34 = "simu3_supp_S521", nicu = "application")
    if (study %in% names(aliases)) study <- unname(aliases[study])
    studies <- c("simu1_main_S7", "simu2_supp_S51", "simu3_supp_S521",
                 "simu4_supp_S522", "application")
    if (!study %in% studies) stop("Choose study from: ", paste(studies, collapse = ", "))

    # Match the original source-time package loads; functions retain their
    # original require() calls for any packages loaded later.
    packages <- switch(study,
      simu1_main_S7 = c("MASS", "KernSmooth", "splines", "utils"),
      simu2_supp_S51 = character(),
      simu3_supp_S521 = c("MASS", "SuperLearner", "ranger", "gam"),
      simu4_supp_S522 = c("MASS", "SuperLearner", "ranger", "gam"),
      application = c("SuperLearner", "foreach", "doParallel", "ranger"))
    for (package in packages) {
      if (!require(package, character.only = TRUE, quietly = TRUE)) {
        stop("Install ", package, " for study ", study, ".")
      }
    }

    # Private bindings keep names such as rmse, meanY_hat and eval_lp_precomp
    # from being overwritten by another study. Caller variables remain visible.
    u <- new.env(parent = envir)
    eval(shared, envir = u)
    code <- switch(study,
      simu1_main_S7 = main, simu2_supp_S51 = s51,
      simu3_supp_S521 = simu34, simu4_supp_S522 = simu34,
      application = application)
    if (study == "application") {
      u$epsilon <- as.numeric(Sys.getenv("NICU_EPS", "0.05"))
      if (is.na(u$epsilon) || u$epsilon <= 0) stop("NICU_EPS must be a positive number")
      v <- Sys.getenv("NICU_SL_LIB", "")
      u$NICU_SL_LIB <- if (nzchar(v)) strsplit(v, "[ ,]+")[[1]] else
        c("SL.gam", "SL.glm", "SL.mean", "SL.ranger.mc")
    }
    eval(code, envir = u)
    if (study %in% c("simu3_supp_S521", "simu4_supp_S522", "application")) {
      registerS3method("predict", "SL.ranger.mc", u$predict.SL.ranger.mc,
                       envir = asNamespace("stats"))
    }
    attr(u, "study") <- study
    return(u)
  }
})

use_liv_utils <- function(study, envir = parent.frame()) {
  u <- liv_utils(study, envir = envir)
  list2env(as.list.environment(u, all.names = TRUE), envir = envir)
  invisible(u)
}
