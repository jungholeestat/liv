## In-text numbers: the maximal complier class and the ivmte bounds on the ATE.
## Run from the repository root.  epsilon = 0.02 (main text).

rm(list = ls())
source("utils/project_paths.R")
nicu_outdir <- Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput"))
nicu_figdir <- Sys.getenv("NICU_FIGDIR", liv_results("applications", "nicu", "figures"))

load(file.path(nicu_outdir, "complier-class-out.RData"))

prop <- res_complier[, "proportion"]; prop["est"] <- -prop["est"]   # flip the sign of the
eff  <- res_complier[, "effect"];     eff["est"]  <- -eff["est"]     # estimate only, not the se

cat("Maximal complier class\n")
cat(sprintf("  size            : %7.2f%%   (se %.2f)\n", 100 * prop["est"], 100 * prop["sd"]))
cat(sprintf("  95%% CI          : (%.2f%%, %.2f%%)\n",
            100 * (prop["est"] - 1.96 * prop["sd"]),
            100 * (prop["est"] + 1.96 * prop["sd"])))
cat(sprintf("  effect          : %7.2f per 1,000 births   (se %.2f)\n",
            1000 * eff["est"], 1000 * eff["sd"]))
cat(sprintf("  95%% CI          : (%.2f, %.2f)\n",
            1000 * (eff["est"] - 1.96 * eff["sd"]),
            1000 * (eff["est"] + 1.96 * eff["sd"])))

## Sign convention: the complier-class step codes the treatment as high-level NICU
## delivery and orders the evaluation points from the smallest to the largest
## differential travel time, so the raw class-size difference is negative and the
## raw effect is the change in risk from high-level delivery (negative = fewer
## deaths). Multiplying by -1 reports the class size as a positive proportion and
## the effect as fewer deaths per 1,000 births with high-level delivery, as in the
## paper.

rm(list = ls())
source("utils/project_paths.R")
nicu_outdir <- Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput"))
nicu_figdir <- Sys.getenv("NICU_FIGDIR", liv_results("applications", "nicu", "figures"))

load(file.path(nicu_outdir, "Bounds-Est.RData"))
## Bounds-Est.R codes the treatment as high-level NICU delivery (treat = A, with A =
## high.level.NICU.overall), so res$bounds bound the ATE of high-level delivery. The
## paper's treatment is low-level delivery, whose ATE is the negative of this one,
## so its bound is the negated interval with the endpoints swapped.
lo <- res$bounds["lower"]; up <- res$bounds["upper"]
cat("\nivmte bounds on the ATE\n")
cat(sprintf("  high-level delivery (as estimated): (%.4f, %.4f)\n", lo, up))
cat(sprintf("  low-level delivery (as reported)  : (%.4f, %.4f)\n", -up, -lo))

