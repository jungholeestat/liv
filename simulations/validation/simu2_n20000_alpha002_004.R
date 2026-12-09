# Recompute the disputed LP cells, with Plug-in as a control, using the
# unchanged S5.1 functions and the seeds/settings of simu2_supp_S51.R.
# Run from the repository root. Smooth is not rerun: all its reference points
# agree, and its deterministic calculation does not affect LP or later seeds.
args <- commandArgs(trailingOnly = TRUE)
n_workers <- if (length(args)) as.integer(args[1]) else 6L
pilot <- length(args) >= 2L && args[2] == "pilot"
stopifnot(is.finite(n_workers), n_workers >= 1L)

source("utils/utils.R")
use_liv_utils("simu2_supp_S51")
library(MASS)
library(KernSmooth)
library(numDeriv)

nsim <- 100L
n <- 20000L
alphas <- c(0.02, 0.03, 0.04)
beta1 <- c(0.2, 0.2, 0.3, -0.1)
beta2 <- c(0.1, -0.1, 0.1, 0.13)
beta_pi <- c(0.1, 0.1, -0.1, 0.2)
a.out <- simulate_data_normal(521, 500, beta1, beta2, beta_pi)$a
lb <- quantile(a.out, 0.1)
ub <- quantile(a.out, 0.9)
a.out <- sort(a.out[a.out >= lb & a.out <= ub])
true.out <- beta2[1] - 3*beta2[4]^2*a.out^2
stopifnot(length(a.out) == 400L)
out_dir <- "results/simulation/routputs/simu2_supp_S51/validation_n20000_alpha002_004"
dir.create(file.path(out_dir, "checkpoints"), recursive = TRUE, showWarnings = FALSE)

run_rep <- function(sim, alpha) {
  start <- proc.time()[3]
  # simulate_data_normal sets the replication seed itself, as in the driver.
  dat <- simulate_data_normal(sim*2024, n, beta1, beta2, beta_pi)
  y <- dat$y
  a <- dat$a
  x <- cbind(dat$x.1, dat$x.2, dat$x.3, dat$x.4)
  order_a <- order(a)
  a <- a[order_a]
  y <- y[order_a]
  x <- x[order_a, ]
  # Keep these arguments lazy, exactly as in the driver. muhat forces its
  # random draw during Plug-in; lambdahat forces its draw only AFTER LP has
  # sampled its split. Drawing both perturbations eagerly would change RNG
  # order and produce a different simulation.
  muhat <- meanY_hat(beta1, beta2, 5*rnorm(1, n^(-alpha), n^(-alpha)))
  lambdahat <- meanA_hat(beta_pi, -0.8, 5*rnorm(1, n^(-alpha), n^(-alpha)))
  plugin <- dctseff_plugin_simu(a.out, x, muhat)
  rng_before_lp <- .Random.seed
  selected_bw <- capture.output({
    lp <- dctseff_simu(y, a, x, muhat, lambdahat, a.out = a.out)
  })
  rng_after_lp <- .Random.seed
  delta_mu <- get("epsilon", envir = environment(muhat), inherits = FALSE)
  delta_lambda <- get("epsilon", envir = environment(lambdahat), inherits = FALSE)
  stopifnot(all(is.finite(plugin)), all(is.finite(lp)))
  result <- list(n = n, alpha = alpha, sim = sim, seed = sim*2024,
                 rng_scheme = "original_lazy_promises",
                 plugin = plugin, LP = lp, delta_mu = delta_mu,
                 delta_lambda = delta_lambda,
                 rng_before_lp = rng_before_lp, rng_after_lp = rng_after_lp,
                 selected_bandwidth_output = selected_bw,
                 elapsed_seconds = unname(proc.time()[3]-start))
  name <- sprintf("alpha%03d_sim%03d.rds", as.integer(round(1000*alpha)), sim)
  saveRDS(result, file.path(out_dir, "checkpoints", name))
  cat(sprintf("alpha=%.2f sim=%03d seconds=%.2f\n", alpha, sim, result$elapsed_seconds))
  result
}

if (pilot) {
  result <- run_rep(1L, alphas[1])
  print(result[c("alpha", "sim", "delta_mu", "delta_lambda", "elapsed_seconds")])
  quit(save = "no")
}

set.seed(521)
jobs <- expand.grid(sim = seq_len(nsim), alpha = alphas)
run_job <- function(i) {
  sim <- jobs$sim[i]
  alpha <- jobs$alpha[i]
  name <- sprintf("alpha%03d_sim%03d.rds", as.integer(round(1000*alpha)), sim)
  path <- file.path(out_dir, "checkpoints", name)
  if (file.exists(path)) {
    v <- readRDS(path)
    stopifnot(v$n == n, v$alpha == alpha, v$sim == sim,
              identical(v$rng_scheme, "original_lazy_promises"))
    return(v)
  }
  run_rep(sim, alpha)
}
results <- parallel::mclapply(seq_len(nrow(jobs)), run_job,
                              mc.cores = n_workers, mc.preschedule = FALSE,
                              mc.set.seed = FALSE)
stopifnot(!any(vapply(results, inherits, logical(1), "try-error")))

summary <- raw_results <- list()
for (alpha in alphas) {
  selected <- results[jobs$alpha == alpha]
  lp <- do.call(rbind, lapply(selected, `[[`, "LP"))
  plugin <- do.call(rbind, lapply(selected, `[[`, "plugin"))
  stopifnot(identical(dim(lp), c(nsim, 400L)), all(is.finite(lp)),
            identical(dim(plugin), c(nsim, 400L)), all(is.finite(plugin)))
  summary[[as.character(alpha)]] <- data.frame(
    n = n, alpha = alpha, nsim = nsim,
    method = c("Plug-in", "LP"),
    rmse = c(rmse(true.out, plugin), rmse(true.out, lp)))
  raw_results[[as.character(alpha)]] <- list(
    LP = lp, plugin = plugin,
    replication_parameters = data.frame(
      sim = seq_len(nsim), seed = seq_len(nsim)*2024,
      delta_mu = vapply(selected, `[[`, numeric(1), "delta_mu"),
      delta_lambda = vapply(selected, `[[`, numeric(1), "delta_lambda")),
    selected_bandwidth_output = lapply(selected, `[[`, "selected_bandwidth_output"))
}
summary <- do.call(rbind, summary)
rownames(summary) <- NULL
write.csv(summary, file.path(out_dir, "rmse_rerun.csv"), row.names = FALSE)
saveRDS(list(
  settings = list(n = n, nsim = nsim, alphas = alphas,
                  replication_seeds = seq_len(nsim)*2024,
                  evaluation_seed = 521, evaluation_population = 500,
                  evaluation_quantiles = c(0.1, 0.9),
                  beta1 = beta1, beta2 = beta2, beta_pi = beta_pi,
                  nuisance_multiplier = 5, lp_n_pts = 100,
                  lp_bandwidth_grid = seq(0.02, 3, length.out = 100),
                  rng_kind = RNGkind(), rng_scheme = "original_lazy_promises",
                  trimming = "none", methods = c("Plug-in", "LP")),
  a.out = a.out, true.out = true.out, results = raw_results, summary = summary,
  r_version = R.version.string,
  source_md5 = tools::md5sum(c("utils/utils.R", "simulations/simu2_supp_S51.R",
                               "simulations/validation/simu2_n20000_alpha002_004.R"))),
  file.path(out_dir, "replications.rds"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))

reference_path <- "results/simulation/routputs/simu2_supp_S51/rmse_n20000.csv"
if (file.exists(reference_path)) {
  reference <- as.matrix(read.csv(reference_path))
  stopifnot(identical(dim(reference), c(3L, 29L)))
  lp_rerun <- summary$rmse[summary$method == "LP"]
  plugin_rerun <- summary$rmse[summary$method == "Plug-in"]
  comparison <- data.frame(
    n = n, alpha = alphas, nsim = nsim,
    lp_rerun = lp_rerun, lp_csv = reference[2, 1:3],
    # Approximate values read from the supplied historical PDF's vector paths.
    lp_pdf_approx = c(0.076323, 0.064463, 0.055820),
    lp_difference_csv = lp_rerun-reference[2, 1:3],
    plugin_rerun = plugin_rerun, plugin_csv = reference[1, 1:3],
    plugin_difference_csv = plugin_rerun-reference[1, 1:3],
    lp_errors_squared_above_10 = vapply(raw_results, function(v) {
      sum(sweep(v$LP, 2, true.out, "-")^2 > 10)
    }, integer(1)))
  rownames(comparison) <- NULL
  write.csv(comparison, file.path(out_dir, "comparison.csv"), row.names = FALSE)
}
print(summary, digits = 17)
