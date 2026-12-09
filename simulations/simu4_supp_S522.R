rm(list = ls())

source(file.path("utils", "project_paths.R"))

library(parallel)
library(ggplot2)
library(grid)

utils_path <- normalizePath(liv_path("utils", "utils.R"), mustWork = TRUE)
source(utils_path)
use_liv_utils("simu4_supp_S522")

######## 1. settings ########

seed <- 521
sim <- 4
ns <- seq(500, 5000, by = 500)
M <- 500
B_bw <- 10  # Independent pilot datasets for bandwidth selection.
D <- 80
thre <- 0.10
n_workers <- 16

sl_lib <- c("SL.gam", "SL.glm", "SL.mean", "SL.ranger.mc")
epsilon <- 0.05
n_pts <- 100
npts_int <- 501

hs4 <- seq(0.3, 1.5, by = 0.02)
smooth4 <- "boundary_gaussian"  # Or "epanechnikov", with h <= 0.10.

stopifnot(all(ns >= 30), M >= 1, D >= 2, B_bw >= 1, B_bw == floor(B_bw),
            n_workers >= 1, smooth4 %in% c("boundary_gaussian", "epanechnikov"))

out_dir <- liv_results("simulation", "routputs", "simu4_supp_S522")
fig_dir <- liv_results("simulation", "figures")
liv_ensure_dir(out_dir)
liv_ensure_dir(fig_dir)

# For a small trial run, edit the settings above, for example:
# ns <- 500; M <- 2; D <- 9; n_workers <- 1
# hs4 <- c(0.4, 0.9, 1.4); B_bw <- 2

# Trim the evaluation grid, not the observations used for fitting.
# Keep the boundary correction, LP fit and integration rule from the last version.
z_grid4 <- seq(thre, 1 - thre, length.out = D)

######## 2. bandwidth selection averaged over independent pilots ########

run_one_pilot <- function(b, sim, n, seed_n, a_grid, truths,
                           hs_lp, hs_sm, support, kernel) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  # Pilots use seed_n, seed_n - 1, ...; evaluation uses seed_n + m.
  dat <- simulation_data(sim, seed_n - b + 1, n)
  search <- list()

  for (method in c("LP", "Smooth")) {
    cat("--- sim =", sim, "| n =", n, "| pilot =", b, "|", method, "---\n")
    # Fit nuisances ONCE per method and pilot, not again for each bandwidth.
    if (method == "LP") {
      prep <- prepare_lp(dat$y, dat$a, dat$x, dat$family, sl_lib,
                          n_pts = n_pts, epsilon = epsilon, ifs = FALSE)
      evaluate <- eval_lp_precomp
      hs <- hs_lp
    } else {
      prep <- prepare_smooth(dat$y, dat$a, dat$x, dat$family, sl_lib, support,
                              npts_int = npts_int, epsilon = epsilon,
                              kernel = kernel, ifs = FALSE)
      evaluate <- eval_smooth_precomp
      hs <- hs_sm
    }
    mses <- matrix(Inf, length(hs), ncol(dat$y))
    colnames(mses) <- colnames(dat$y)

    for (i in seq_along(hs)) {
      fit <- tryCatch(evaluate(prep, a_grid, hs[i]), error = function(e) NULL)
      # Reject candidates that fail on the pilot after undersmoothing, too.
      check <- tryCatch(evaluate(prep, a_grid, hs[i]/log(n)), error = function(e) NULL)
      if (is.null(fit) || is.null(check)) next
      for (j in seq_len(ncol(dat$y))) {
        if (all(is.finite(fit[[j]]$est)) && all(is.finite(check[[j]]$est))) {
          mses[i, j] <- mean((fit[[j]]$est - truths[, j])^2)
        }
      }
    }
    search[[method]] <- list(hs = hs, mses = mses, split_index = prep$split_index)
  }
  return(search)
}

select_bandwidths <- function(sim, n, seed_n, a_grid, truths,
                              hs_lp, hs_sm, support, kernel, B_bw, cl = NULL) {
  cat("Selecting bandwidths from", B_bw, "independent pilots at n =", n, "\n")
  if (is.null(cl)) {
    pilots <- lapply(seq_len(B_bw), run_one_pilot, sim = sim, n = n,
                      seed_n = seed_n, a_grid = a_grid, truths = truths,
                      hs_lp = hs_lp, hs_sm = hs_sm, support = support, kernel = kernel)
  } else {
    pilots <- parLapply(cl, seq_len(B_bw), run_one_pilot, sim = sim, n = n,
                         seed_n = seed_n, a_grid = a_grid, truths = truths,
                         hs_lp = hs_lp, hs_sm = hs_sm, support = support, kernel = kernel)
  }
  bandwidths <- search <- list()
  for (method in c("LP", "Smooth")) {
    hs <- if (method == "LP") hs_lp else hs_sm
    mses_by_pilot <- lapply(pilots, function(res) res[[method]]$mses)
    # Average the MSE curves BEFORE choosing h, not the individual minimizers.
    # A failed candidate stays Inf; do not discard the pilots where it failed.
    mses <- Reduce("+", mses_by_pilot)/B_bw
    if (any(colSums(is.finite(mses)) == 0)) stop("No valid pilot bandwidth for ", method)
    chosen <- apply(mses, 2, which.min)
    bandwidths[[method]] <- hs[chosen]/log(n)
    if (any(chosen %in% c(1, length(hs)))) {
      warning(method, ": selected bandwidth at an edge of the search grid; see saved MSE curves.")
    }
    search[[method]] <- list(hs = hs, mses = mses, chosen = chosen,
                             mses_by_pilot = mses_by_pilot,
                             split_index = lapply(pilots, function(res) res[[method]]$split_index))
  }
  return(list(bandwidths = bandwidths, search = search, B_bw = B_bw,
               pilot_seeds = seed_n - seq_len(B_bw) + 1))
}

######## 3. one Monte Carlo replication ########

run_one_rep <- function(m, sim, n, seed_n, a_grid, bandwidths, support, kernel) {
  # Explicit seed per replication makes results independent of worker count.
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  dat <- simulation_data(sim, seed_n + m, n)
  results <- list()

  for (method in c("LP", "Smooth")) {
    notes <- character()
    fit <- tryCatch(withCallingHandlers({
      if (method == "LP") {
        prep <- prepare_lp(dat$y, dat$a, dat$x, dat$family, sl_lib,
                            n_pts = n_pts, epsilon = epsilon, ifs = TRUE)
        fits <- eval_lp_precomp(prep, a_grid, bandwidths$LP)
      } else {
        prep <- prepare_smooth(dat$y, dat$a, dat$x, dat$family, sl_lib, support,
                                npts_int = npts_int, epsilon = epsilon,
                                kernel = kernel, ifs = TRUE)
        fits <- eval_smooth_precomp(prep, a_grid, bandwidths$Smooth)
      }
      ans <- combine_liv(fits$numer, fits$denom)
      ans$ifs <- NULL  # Save estimates and SEs, not every n x D IF matrix.
      ans
    }, warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      list(est = rep(NA_real_, length(a_grid)), sd_error = rep(NA_real_, length(a_grid)),
           error = conditionMessage(e))
    })
    fit$warnings <- unique(notes)
    results[[method]] <- fit
  }
  return(results)
}

######## 4. run and summarize one sample size ########

run_for_n <- function(sim, n, cl) {
  seed_n <- seed + sim*10000000 + n*1000
  a_grid <- z_grid4
  truths <- cbind(numer = true_gamma(a_grid), denom = true_denom(a_grid))
  truth <- truths[, 1]/truths[, 2]
  hs_lp <- hs4
  hs_sm <- if (smooth4 == "epanechnikov") seq(0.02, thre, by = 0.005) else hs4
  support <- c(0, 1)
  kernel <- smooth4
  bw <- select_bandwidths(sim, n, seed_n, a_grid, truths,
                          hs_lp, hs_sm, support, kernel, B_bw, cl)
  saveRDS(bw, file.path(out_dir, paste0("bandwidths_n", n, ".rds")))
  print(bw$bandwidths)
  cat("Running", M, "replications for simulation", sim, "at n =", n, "\n")

  if (is.null(cl)) {
    res_list <- lapply(1:M, run_one_rep, sim = sim, n = n, seed_n = seed_n,
                       a_grid = a_grid, bandwidths = bw$bandwidths,
                       support = support, kernel = kernel)
  } else {
    res_list <- parLapply(cl, 1:M, run_one_rep, sim = sim, n = n, seed_n = seed_n,
                          a_grid = a_grid, bandwidths = bw$bandwidths,
                          support = support, kernel = kernel)
  }

  rows <- details <- list()
  for (method in c("LP", "Smooth")) {
    fits <- lapply(res_list, function(res) res[[method]])
    est <- do.call(rbind, lapply(fits, `[[`, "est"))
    se <- do.call(rbind, lapply(fits, `[[`, "sd_error"))
    metrics <- summarize_wald(est, se, truth)

    # Keep LP untouched.  For Smooth only, drop far-outlying interval lengths
    # before averaging: upper Tukey far-outlier fence = Q3 + 3*IQR.
    avg_length <- metrics$avg_length
    n_dropped <- 0
    length_cutoff <- NA_real_
    if (method == "Smooth") {
      length_ci <- 2*qnorm(0.975)*se
      finite_length <- length_ci[is.finite(length_ci)]
      q3 <- quantile(finite_length, 0.75)
      iqr <- IQR(finite_length)
      length_cutoff <- q3 + 3*iqr
      drop_length <- is.finite(length_ci) & length_ci > length_cutoff
      keep_length <- is.finite(length_ci) & !drop_length
      avg_length <- mean(length_ci[keep_length])
      n_dropped <- sum(drop_length)
    }

    rows[[method]] <- data.frame(simulation = sim, n = n, method = method,
                                 avg_cover = metrics$avg_cover,
                                 avg_length = avg_length,
                                 invalid = metrics$invalid,
                                 failed_reps = metrics$failed_reps,
                                 n_dropped = n_dropped,
                                 length_cutoff = length_cutoff)
    details[[method]] <- list(estimates = est, se_rep = se, metrics = metrics,
                              length_trim = list(n_dropped = n_dropped,
                                                 cutoff = length_cutoff),
                              errors = lapply(fits, `[[`, "error"),
                              warnings = lapply(fits, `[[`, "warnings"))
    # Retain components to investigate large ratios or standard errors.
    for (name in c("est1", "est2", "denominator_se")) {
      details[[method]][[name]] <- do.call(rbind, lapply(fits, function(fit) {
        if (is.null(fit[[name]])) rep(NA_real_, length(a_grid)) else fit[[name]]
      }))
    }
    if (metrics$invalid > 0) {
      warning(method, ": ", metrics$invalid, " invalid intervals. See the saved results.")
    }
  }
  summ <- do.call(rbind, rows)
  saveRDS(list(simulation = sim, n = n, M = M, B_bw = B_bw, seed_n = seed_n, grid = a_grid,
                truth = truth, bandwidths = bw, results = details, summary = summ),
           file = file.path(out_dir, paste0("results_n", n, ".rds")))
  print(summ)
  return(summ)
}

######## 5. run simulation 4 ########

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
cl <- NULL
summary_rows <- list()
tryCatch({
  if (n_workers > 1) {
    cl <- makeCluster(n_workers)
    # Each worker loads its own copy of the utility functions.
    clusterCall(cl, function(path, study) {
      source(path, local = .GlobalEnv)
      use_liv_utils(study, envir = .GlobalEnv)
      NULL
    }, utils_path, "simu4_supp_S522")
    clusterExport(cl, c("sl_lib", "epsilon", "n_pts", "npts_int"))
  }
  for (n in ns) {
    summary_rows[[length(summary_rows) + 1]] <- run_for_n(sim, n, cl)
  }
}, finally = { if (!is.null(cl)) stopCluster(cl) })

summ <- do.call(rbind, summary_rows)
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
saveRDS(summ, file.path(out_dir, "summary.rds"))

######## 6. coverage and interval length plots ########

plot_data <- summ
p_cov <- ggplot(plot_data, aes(x = n, y = avg_cover, color = method, group = method)) +
  geom_line(linewidth = 1) + geom_point(size = 1.5) +
  geom_hline(yintercept = 0.95, linetype = 3) +
  labs(x = "n", y = "Average coverage", color = "Method") +
  theme_minimal(base_size = 16)

p_length <- ggplot(plot_data, aes(x = n, y = avg_length, color = method, group = method)) +
  geom_line(linewidth = 1) + geom_point(size = 1.5) +
  labs(x = "n", y = "Average interval length", color = "Method") +
  theme_minimal(base_size = 16)

# LP is unchanged; Smooth average length uses the trimming rule above.
ggsave(file.path(fig_dir, "simu4_supp_S522_average_coverage.pdf"),
        p_cov, width = 7, height = 7)
ggsave(file.path(fig_dir, "simu4_supp_S522_average_interval_length.pdf"),
        p_length, width = 7, height = 7)

pdf(file.path(out_dir, "FigS3.pdf"), width = 14, height = 7)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2)))
print(p_cov + ggtitle("(a) Estimated coverage probability"), newpage = FALSE,
       vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_length + ggtitle("(b) Average interval length"), newpage = FALSE,
       vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
popViewport()
dev.off()

