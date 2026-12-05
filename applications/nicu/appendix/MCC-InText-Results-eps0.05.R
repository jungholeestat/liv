## Appendix version of the in-text maximal complier class numbers, at the larger
## density-truncation value epsilon = 0.05.  Run from the repository root.
##
## The ivmte bounds are not repeated here: they do not depend on epsilon, so the
## value in applications/nicu/main/MCC-Bounds-InText-Results.R applies to both.

rm(list = ls())
source("utils/project_paths.R")
nicu_outdir <- Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput"))
nicu_figdir <- Sys.getenv("NICU_FIGDIR", liv_results("applications", "nicu", "figures"))

load(file.path(nicu_outdir, "complier-class-out-eps0.05.RData"))

## Same sign convention as applications/nicu/main/MCC-Bounds-InText-Results.R: multiply by -1 so
## the class size is a positive proportion and the effect is fewer deaths per
## 1,000 births with high-level delivery.
prop <- res_complier[, "proportion"]; prop["est"] <- -prop["est"]   # flip the sign of the
eff  <- res_complier[, "effect"];     eff["est"]  <- -eff["est"]     # estimate only, not the se

cat("Maximal complier class, epsilon = 0.05\n")
cat(sprintf("  size            : %7.2f%%   (se %.2f)\n", 100 * prop["est"], 100 * prop["sd"]))
cat(sprintf("  95%% CI          : (%.2f%%, %.2f%%)\n",
            100 * (prop["est"] - 1.96 * prop["sd"]),
            100 * (prop["est"] + 1.96 * prop["sd"])))
cat(sprintf("  effect          : %7.2f per 1,000 births   (se %.2f)\n",
            1000 * eff["est"], 1000 * eff["sd"]))
cat(sprintf("  95%% CI          : (%.2f, %.2f)\n",
            1000 * (eff["est"] - 1.96 * eff["sd"]),
            1000 * (eff["est"] + 1.96 * eff["sd"])))

