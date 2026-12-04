
library(SuperLearner)
library(foreach)
library(doParallel)
library(ranger)

## ---------------------------------------------------------------------------
## Estimators for the LIV analysis.  Configuration is read from the environment
## so a single copy of this file serves every job in the pipeline:
##   NICU_EPS      floor on the estimated conditional density (see below)
##   NICU_SL_LIB   the SuperLearner library
##   NICU_CHUNK    rows per block when predicting mu over the a-grid
##   NICU_ABLOCK   a.out columns held at once by smooth_est
## All four have defaults, so the file can also be sourced interactively.
## ---------------------------------------------------------------------------

## epsilon is the floor on the estimated conditional density pi(a|x), which sits
## in the DENOMINATOR of the pseudo-outcome.  Lowering it means less truncation,
## larger inverse-density weights and higher variance.  Set NICU_EPS in the
## submit script.
epsilon <- as.numeric(Sys.getenv("NICU_EPS", "0.05"))
if (is.na(epsilon) || epsilon <= 0) stop("NICU_EPS must be a positive number")
message(sprintf("[utils] epsilon = %g", epsilon))

## cores allocated to this job by LSF (1 when run interactively).
.nicu_threads <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("LSB_DJOB_NUMPROC", "1")))
  if (is.na(n) || n < 1L) 1L else n
}

## number of test rows predicted at once when evaluating mu over the
## a-grid.  Pure memory knob -- per-row predictions are chunk-independent.
## number of a.out columns held in memory at once by smooth_est.
.nicu_ablock <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("NICU_ABLOCK", "2000")))
  if (is.na(n) || n < 1L) 2000L else n
}

.nicu_chunk <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("NICU_CHUNK", "4000")))
  if (is.na(n) || n < 1L) 4000L else n
}

## predict a fitted SuperLearner over the (rows of X) x (a-grid) cross
## product WITHOUT ever materialising it.  Returns an (nrow(X) x length(a_seq))
## matrix whose [i, j] is the prediction at (X[i, ], a_seq[j]) -- exactly
##   matrix(predict(mod, cbind(a = rep(a_seq, rep(n, K)), X[rep(1:n, K), ]))$pred,
##          nrow = n)
## but built .nicu_chunk() rows of X at a time.  Same idiom as the chunked mu
## prediction already used in smooth_est and dctseff.
##
## WHY: the cross product is n2 x n_pts rows -- 9,603,900 at the full sample
## size, 1.84 GB as a single frame, and every SuperLearner library member would
## have to predict over all of it at once (SL.gam builds a design matrix that
## size).  Predicting in blocks keeps the peak bounded.
##
## This does not change the fit: SuperLearner's newX drives ONLY prediction.  The
## fitted library and the SL coefficients come from the internal cross-validation
## on X, and predict.SuperLearner reuses object$fitLibrary.
##
## RNG: predict() DOES consume random numbers, so a caller that has downstream
## random draws must save and restore .Random.seed around this call.  cv() does;
## see the comment there.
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

## thread-pinned ranger.  Stock SL.ranger threads only forest GROWING;
## its predictions use all detectable cores, which on a shared LSF node grabs the
## whole machine regardless of the slot allocation.  This wrapper pins grow AND
## all predicts to LSB_DJOB_NUMPROC.
## NB: ranger splits its RNG draws across threads, so multi-thread results differ
## from single-thread at RF-noise level (statistically equivalent, not bitwise).
## Submit with -n 1 for a run that matches the local single-threaded script.
## ranger's probability forest returns one column per class PRESENT in
## the fold's training data.  With a rare binary outcome (mean(y) = 0.0275 here)
## a cross-fitting fold can contain no events at all, and the stock
## `pred[, "1"]` then dies with "subscript out of bounds" -- AFTER the expensive
## fits, and only on some seeds/subsample sizes.  Observed at n=600 and n=800 on
## this data; the same latent bug is in SuperLearner's own SL.ranger.
## Result-preserving: whenever the "1" column exists this is exactly pred[, "1"].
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
predict.SL.ranger.mc <- function(object, newdata, family, ...) {
  pred <- predict(object$object, data = newdata,
                  num.threads = object$num.threads)$predictions
  if (object$object$treetype == "Probability estimation") pred <- .ranger_p1(pred)
  pred
}

## SuperLearner resolves library members and S3 predict methods through
## the search path, so both must be visible in the global environment even when
## this file is sourced into another environment.  Without this, a run dies at
## "no applicable method for 'predict' applied to an object of class SL.ranger.mc"
## only AFTER the expensive model fits have completed.
for (.nm in c("SL.ranger.mc", "predict.SL.ranger.mc"))
  if (!exists(.nm, envir = globalenv(), inherits = FALSE))
    assign(.nm, get(.nm), envir = globalenv())
rm(.nm)


gaussianKernel_deriv = function(A, a, h){
  #the difference is
  u = A - a
  #then, the kernel is
  kernel = -(u/h^2)*(1/sqrt(2*pi*h^2))*exp(-0.5*(u/h)^2)
  return(kernel)
}

gaussianKernel = function(A, a, h){
  #the difference is
  u = A - a
  #then, the kernel is
  kernel = (1/sqrt(2*pi*h^2))*exp(-0.5*(u/h)^2)
  return(kernel)
}

epan_deriv <- function(A, a, h){
  u = A - a
  kernel <- -3*u/(2*h^3)*I(abs(u)<h)
  return(kernel)
}


## ONE SuperLearner library for every estimator in this file, so that a bandwidth
## is always selected under the same learner set as the estimator it is used for.
## SL.glm.interaction is deliberately not included: with 23 covariates it is a
## 277-term fit repeated in every internal cross-validation fold, and it dominates
## the cost of the smoothing chain.
## Override with NICU_SL_LIB="SL.gam,SL.glm,SL.mean,SL.ranger.mc".
NICU_SL_LIB <- {
  v <- Sys.getenv("NICU_SL_LIB", "")
  if (nzchar(v)) strsplit(v, "[ ,]+")[[1]] else c("SL.gam", "SL.glm", "SL.mean", "SL.ranger.mc")
}
message(sprintf("[utils] SL library = %s", paste(NICU_SL_LIB, collapse = ", ")))

SL.gam.new <- function(..., cts.num = 5) {
  SL.gam(..., cts.num = 5)
}


#This function estimates the derivative of the dose-response curve using the smooth approach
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

#' localized kernel regression estimator with pseudo outcomes
#' with cross-fitting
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
          g_eval <- matrix(0, nrow=length(a_points), ncol=3)
          g_eval[,1] <- 1
          g_eval[,2] <- (a_points-a.out[j])/h
          g_eval[,3] <- g_eval[,2]^2
          term2 <- c((solve(D_hat) %*% (t(g_eval) %*% (mu_evals_mat*K2)/length(a_points)))[2,])
          term3 <- c(beta_hat)[2]
          term1+term2-term3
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
          g_eval <- matrix(0, nrow=length(a_points), ncol=3)
          g_eval[,1] <- 1
          g_eval[,2] <- (a_points-a.out[j])/h
          g_eval[,3] <- g_eval[,2]^2
          term2 <- c((solve(D_hat) %*% (t(g_eval) %*% (mu_evals_mat*K2)/length(a_points)))[2,])
          term3 <- c(beta_hat)[2]
          theta_ifs[split_index %% 3== (split+2)%%3,j] <- term1+term2-term3
        }
      }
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
  return(list(est=est1/est2, sd_error=sd_est))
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

#' dose-response estimator with pseudo outcomes
#' with cross-fitting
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










