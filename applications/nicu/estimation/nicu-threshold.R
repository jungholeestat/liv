## nicu-threshold.R -- the threshold-CDF diagnostic, one job.
## =============================================================================
## Estimates F_T(z) = P(T <= z) at z = 30 under the latent threshold model, and
## reports P(T > 30) = 1 - F_T(30).  Writes results/applications/nicu/routput/cdf-threshold.rds, which
## applications/nicu/main/Summarize-Threshold.R reads.
##
## Single job, not an array: the estimator is one drc() call.  At the full sample
## size it takes roughly 80-90 minutes on 8 threads.
##
##     Rscript nicu-threshold.R          # or: bsub < threshold.sh
## =============================================================================
t0 <- Sys.time()
source("applications/nicu/estimation/common.R")
cfg <- nicu_cfg()

Sys.setenv(NICU_EPS = format(NICU_EPS_MAIN, scientific = FALSE))
suppressPackageStartupMessages({
  library(mvtnorm); library(ranger); library(SuperLearner)
  library(lokern);  library(KernSmooth); library(numDeriv)
})
source(liv_path("applications", "nicu", "functions", "complier-class-utils.R"))
source(liv_path("applications", "nicu", "functions", "threshold-utils.R"))

nicu_banner(cfg, "threshold  F_T(30)")

d <- prep_nicu(cfg)                     # same prep as every other estimation step
set.seed(cfg$seed)

## Two evaluation points.  z = 30 is the quantity of interest; min(z) is a
## boundary companion that does not affect it and is not interpreted.
z_eval <- 30
z.out  <- c(min(d$z), z_eval)
cat(sprintf("        z.out = (%.2f, %.2f)\n", z.out[1], z.out[2]))

res <- cdf_threshold(d$a, d$x, d$z, z.out, family.a = "binomial")

F30  <- res["est", "right"]; se30 <- res["se", "right"]
Pgt  <- 1 - F30
ci   <- Pgt + c(-1, 1) * 1.96 * se30
cat(sprintf("        F_T(30) = %.4f (se %.4f);  P(T > 30) = %.4f  95%% CI (%.4f, %.4f)\n",
            F30, se30, Pgt, ci[1], ci[2]))

elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
f <- file.path(cfg$outdir, "cdf-threshold.rds")
saveRDS(list(result = res, z.out = z.out, z_eval = z_eval,
             P_T_gt_30 = Pgt, se_P_T_gt_30 = se30, ci_P_T_gt_30 = ci,
             n = d$n, n_int = 500L,
             chunk_size = as.integer(Sys.getenv("NICU_CHUNK", "4000")),
             ranger_threads = cfg$threads, elapsed_min = elapsed_min,
             data_path = cfg$data, seed = cfg$seed), f)
nicu_done(t0, f)

