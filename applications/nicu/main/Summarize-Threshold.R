source("utils/project_paths.R")
nicu_outdir <- Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput"))
nicu_figdir <- Sys.getenv("NICU_FIGDIR", liv_results("applications", "nicu", "figures"))

## Summarize-Threshold.R
## Report the threshold-CDF diagnostic saved by nicu-threshold.R: the share of
## the population whose latent threshold exceeds an excess travel time of 30.
##
## Usage:  Rscript applications/nicu/main/Summarize-Threshold.R [path/to/cdf-threshold.rds]
##         (defaults to results/applications/nicu/routput/cdf-threshold.rds, relative to the repository root)

args <- commandArgs(TRUE)
path <- if (length(args)) args[1] else file.path(nicu_outdir, "cdf-threshold.rds")
if (!file.exists(path))
  stop(sprintf("threshold result not found at '%s' (resolved from '%s'). Run nicu-threshold.R first.",
               path, getwd()))
o   <- readRDS(path)
res <- o$result                      # rows: est, se ; cols: left = min(z), right = z = 30

## P(T > 30) = 1 - F_T(30).  The standard error is unchanged under 1 - F.
F30  <- res["est", "right"];  se30 <- res["se", "right"]
Pgt  <- 1 - F30
ci   <- Pgt + c(-1, 1) * 1.96 * se30

cat("=========================================================\n")
cat("  NICU threshold-CDF diagnostic  -- P(T > 30)\n")
cat("=========================================================\n")
cat(sprintf("  n           : %s\n", format(o$n, big.mark = ",")))
cat(sprintf("  z eval / ref: %g  (companion min(z) = %.3g)\n", o$z_eval, o$z.out[1]))
cat("---------------------------------------------------------\n")
cat(sprintf("  F_T(30) = E{lambda(X,30)} : %.4f  (se %.4f)\n", F30, se30))
cat(sprintf("  P(T > 30) = 1 - F_T(30)   : %.4f  (se %.4f)\n", Pgt, se30))
cat(sprintf("  95%% CI for P(T > 30)      : (%.4f, %.4f)\n", ci[1], ci[2]))
cat("---------------------------------------------------------\n")
cat("  NOTE: the min(z) 'left' column is an unstable boundary\n")
cat("  companion (not the reported quantity); do not interpret.\n")
cat("=========================================================\n")

## One-row tidy summary, written next to the .rds as a .csv
summary_df <- data.frame(
  n = o$n, z_eval = o$z_eval, F_T_30 = F30, se = se30,
  P_T_gt_30 = Pgt, ci_lo = ci[1], ci_hi = ci[2],
  n_int = o$n_int, chunk_size = o$chunk_size, runtime_min = o$elapsed_min
)
out_csv <- file.path(dirname(path), "cdf-threshold-summary.csv")
write.csv(summary_df, out_csv, row.names = FALSE)
cat(sprintf("  -> %s\n", out_csv))
summary_df

