## Appendix version of Figure 2a: the same estimator and bandwidth as the
## main-text figure, at the larger density-truncation value epsilon = 0.05.
## Run from the replication root.

library(ggplot2)
library(dplyr)


rm(list=ls())

set.seed(234343)

load("./routput/nicu-liv-output-lp-eps0.05.RData")
  
results_lp = data.frame(
  z.out = z.out,
  y.z = out.nicu.lp$est1,
  a.z = out.nicu.lp$est2,
  ci.1 = out.nicu.lp$liv - 1.96*(out.nicu.lp$sd_error),
  ci.2 = out.nicu.lp$liv + 1.96*(out.nicu.lp$sd_error),
  y.a = out.nicu.lp$liv
)
 
    
results_lp <- results_lp %>% filter(z.out < 30)


p1 <- ggplot(results_lp, aes(x = z.out, y = y.a)) +
  geom_line() + ylab("Risk difference (fetal death)") +
  geom_hline(yintercept = 0) +
  geom_ribbon(aes(ymin = ci.1, ymax = ci.2), alpha=0.2) +
  xlab("Excess travel time") +
  theme_bw() +
 ylim(c(-0.01, .06)) 
    
if (interactive()) print(p1)
dir.create("figures", showWarnings = FALSE)
ggsave("figures/Figure-2a-eps0.05.pdf", p1, width = 5, height = 4)
