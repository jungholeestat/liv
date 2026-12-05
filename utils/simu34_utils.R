library(MASS)
library(SuperLearner)
library(ranger)
library(gam)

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

predict.SL.ranger.mc <- function(object, newdata, ...) {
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
