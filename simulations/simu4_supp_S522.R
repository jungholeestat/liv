library(parallel)
library(ggplot2)
library(grid)

source(file.path("utils", "project_paths.R"))
utils_path <- liv_path("utils", "utils.R")
source(utils_path)
study <- "simu4_supp_S522"
use_liv_utils(study)

out_dir <- liv_results("simulation", "routputs", study)
fig_dir <- liv_results("simulation", "figures")

# Simulation settings
sim <- 4
seed <- 521
ns <- seq(500, 5000, by = 500)
M <- 500
B_bw <- 10
D <- 80
thre <- 0.10
n_workers <- 16

sl_lib <- c("SL.gam", "SL.glm", "SL.mean", "SL.ranger.mc")
epsilon <- 0.05
n_pts <- 100
npts_int <- 501

# LIV numerator and denominator
a_grid <- seq(thre, 1 - thre, length.out = D)
truths <- cbind(numer = true_gamma(a_grid), denom = true_denom(a_grid))
truth <- truths[, 1]/truths[, 2]

hs4 <- seq(0.3, 1.5, by = 0.02)
smooth4 <- "boundary_gaussian"
hs <- list(LP = hs4, Smooth = hs4)
if (smooth4 == "epanechnikov") hs$Smooth <- seq(0.02, thre, by = 0.005)
support <- c(0, 1)

# Fit nuisance models once per method and dataset.
prepare_method <- function(dat, method, ifs) {
  if (method == "LP") {
    prepare_lp(dat$y, dat$a, dat$x, dat$family, sl_lib,
               n_pts = n_pts, epsilon = epsilon, ifs = ifs)
  } else {
    prepare_smooth(dat$y, dat$a, dat$x, dat$family, sl_lib, support,
                   npts_int = npts_int, epsilon = epsilon, kernel = smooth4, ifs = ifs)
  }
}

# One pilot dataset for bandwidth selection
run_one_pilot <- function(pilot_seed, n) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  dat <- simulation_data(sim, pilot_seed, n)
  search <- list()

  for (method in names(hs)) {
    prep <- prepare_method(dat, method, ifs = FALSE)
    evaluate <- if (method == "LP") eval_lp_precomp else eval_smooth_precomp

    # A candidate must work at both h and h/log(n). Invalid scores stay Inf.
    h <- hs[[method]]
    mses <- matrix(Inf, length(h), ncol(truths), dimnames = list(NULL, colnames(truths)))
    for (i in seq_along(h)) {
      fit <- tryCatch(evaluate(prep, a_grid, h[i]), error = function(e) NULL)
      check <- tryCatch(evaluate(prep, a_grid, h[i]/log(n)), error = function(e) NULL)
      if (is.null(fit) || is.null(check)) next
      for (j in seq_len(ncol(truths))) {
        if (all(is.finite(fit[[j]]$est)) && all(is.finite(check[[j]]$est))) {
          mses[i, j] <- mean((fit[[j]]$est - truths[, j])^2)
        }
      }
    }
    search[[method]] <- list(mses = mses, split_index = prep$split_index)
  }
  search
}

# One Monte Carlo replication
run_one_rep <- function(rep_seed, n, bandwidths) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  dat <- simulation_data(sim, rep_seed, n)
  results <- list()

  for (method in names(hs)) {
    results[[method]] <- tryCatch({
      prep <- prepare_method(dat, method, ifs = TRUE)
      evaluate <- if (method == "LP") eval_lp_precomp else eval_smooth_precomp
      fits <- evaluate(prep, a_grid, bandwidths[[method]])
      ans <- combine_liv(fits$numer, fits$denom)
      ans$ifs <- NULL
      ans
    }, error = function(e) {
      # Keep the failed method in the coverage denominator.
      na_est <- rep(NA_real_, length(a_grid))
      list(est = na_est, sd_error = na_est, est1 = na_est, est2 = na_est,
           denominator_se = na_est)
    })
  }
  results
}

# Parallel setup
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
summary_rows <- list()
myCluster <- makeCluster(n_workers)
tryCatch({
  clusterExport(myCluster, c("utils_path", "study", "sim", "a_grid", "truths", "hs",
                             "sl_lib", "epsilon", "n_pts", "npts_int", "support", "smooth4",
                             "prepare_method"))
  clusterEvalQ(myCluster, {
    source(utils_path)
    use_liv_utils(study, envir = .GlobalEnv)
    NULL
  })

  for (n in ns) {
    message("Running n = ", n)
    seed_n <- seed + sim*10000000 + n*1000

    # Average pilot MSE curves before choosing each bandwidth.
    pilot_seeds <- seed_n - seq_len(B_bw) + 1
    pilots <- parLapply(myCluster, pilot_seeds, run_one_pilot, n = n)
    bandwidths <- search <- list()
    for (method in names(hs)) {
      fits <- lapply(pilots, "[[", method)
      mses_by_pilot <- lapply(fits, "[[", "mses")
      mses <- Reduce("+", mses_by_pilot)/B_bw
      if (any(colSums(is.finite(mses)) == 0)) stop("No valid pilot bandwidth for ", method)
      chosen <- apply(mses, 2, which.min)
      bandwidths[[method]] <- hs[[method]][chosen]/log(n)
      search[[method]] <- list(hs = hs[[method]], mses = mses, chosen = chosen,
                               mses_by_pilot = mses_by_pilot,
                               split_index = lapply(fits, "[[", "split_index"))
    }
    bw <- list(bandwidths = bandwidths, search = search, B_bw = B_bw, pilot_seeds = pilot_seeds)
    saveRDS(bw, file.path(out_dir, paste0("bandwidths_n", n, ".rds")))

    # Monte Carlo estimates and confidence intervals
    reps <- parLapply(myCluster, seed_n + seq_len(M), run_one_rep, n = n, bandwidths = bandwidths)
    rows <- details <- list()
    for (method in names(hs)) {
      fits <- lapply(reps, "[[", method)
      est <- do.call(rbind, lapply(fits, "[[", "est"))
      se <- do.call(rbind, lapply(fits, "[[", "sd_error"))
      metrics <- summarize_wald(est, se, truth)

      # Trim only Smooth interval lengths, pooling all grid points and replications.
      avg_length <- metrics$avg_length
      n_dropped <- 0
      cutoff <- NA_real_
      if (method == "Smooth") {
        lengths <- 2*qnorm(0.975)*se
        lengths <- lengths[is.finite(lengths)]
        cutoff <- quantile(lengths, 0.75) + 3*IQR(lengths)
        n_dropped <- sum(lengths > cutoff)
        avg_length <- mean(lengths[lengths <= cutoff])
      }

      rows[[method]] <- data.frame(simulation = sim, n = n, method = method,
                                   avg_cover = metrics$avg_cover, avg_length = avg_length,
                                   invalid = metrics$invalid, failed_reps = metrics$failed_reps,
                                   n_dropped = n_dropped, length_cutoff = cutoff)
      details[[method]] <- list(estimates = est, se_rep = se, metrics = metrics,
                                length_trim = list(n_dropped = n_dropped, cutoff = cutoff))
      for (name in c("est1", "est2", "denominator_se")) {
        details[[method]][[name]] <- do.call(rbind, lapply(fits, "[[", name))
      }
    }

    summ <- do.call(rbind, rows)
    summary_rows[[length(summary_rows) + 1]] <- summ
    saveRDS(list(simulation = sim, n = n, M = M, B_bw = B_bw, seed_n = seed_n, grid = a_grid,
                 truth = truth, bandwidths = bw, results = details, summary = summ),
            file.path(out_dir, paste0("results_n", n, ".rds")))
  }
}, finally = stopCluster(myCluster))

summ <- do.call(rbind, summary_rows)
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
saveRDS(summ, file.path(out_dir, "summary.rds"))

# Plot
p <- ggplot(summ, aes(x = n, color = method, group = method)) +
  geom_line(linewidth = 1) + geom_point(size = 1.5) +
  labs(x = "n", color = "Method") + theme_minimal(base_size = 16)
p_cov <- p + aes(y = avg_cover) + labs(y = "Average coverage") +
  geom_hline(yintercept = 0.95, linetype = 3)
p_length <- p + aes(y = avg_length) + labs(y = "Average interval length")

ggsave(file.path(fig_dir, paste0(study, "_average_coverage.pdf")), p_cov, width = 7, height = 7)
ggsave(file.path(fig_dir, paste0(study, "_average_interval_length.pdf")), p_length, width = 7, height = 7)

pdf(file.path(out_dir, "FigS3.pdf"), width = 14, height = 7)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2)))
print(p_cov + ggtitle("(a) Estimated coverage probability"), newpage = FALSE,
      vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_length + ggtitle("(b) Average interval length"), newpage = FALSE,
      vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
popViewport()
dev.off()
