## Appendix version of Figure 2b: the same estimator and bandwidth as the
## main-text figure, at the larger density-truncation value epsilon = 0.05.
## Run from the repository root.

library(ggplot2)
library(dplyr)

rm(list=ls())
source("utils/project_paths.R")
nicu_outdir <- Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput"))
nicu_figdir <- Sys.getenv("NICU_FIGDIR", liv_results("applications", "nicu", "figures"))

load(file.path(nicu_outdir, "nicu-liv-output-sm-se-eps0.05.RData"))

## Smoothing approximation estimator, bandwidths h1 = 7, h2 = 6.
results_sm = data.frame(
  z.out = z.out,
  y.z = out.nicu.sm$est1,
  a.z = out.nicu.sm$est2,
  ci.1 = out.nicu.sm$liv - 1.96*out.nicu.sm$sd_error,
  ci.2 = out.nicu.sm$liv + 1.96*out.nicu.sm$sd_error,
  y.a = out.nicu.sm$liv
)

results_sm <- results_sm %>% filter(z.out < 30)

p1 <- ggplot(results_sm, aes(x = z.out, y = y.a)) +
  geom_line() + ylab("Risk difference (fetal death)") +
  geom_ribbon(aes(ymin = ci.1, ymax = ci.2), alpha = 0.2) +
  geom_hline(yintercept = 0) +
  xlab("Excess travel time") +
  theme_bw() +
  ylim(c(-0.01, .06))   # same y-axis as panel (a) 
  
if (interactive()) print(p1)
liv_ensure_dir(nicu_figdir)
ggsave(file.path(nicu_figdir, "Figure-2b-eps0.05.pdf"), p1, width = 5, height = 4)


