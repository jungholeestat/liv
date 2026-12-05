
library(ggplot2)
library(np)

rm(list=ls())
source("utils/project_paths.R")
nicu_outdir <- Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput"))
nicu_figdir <- Sys.getenv("NICU_FIGDIR", liv_results("applications", "nicu", "figures"))

## ------------------------------------------------------------
## 1) Conditional density estimation:  pi(z | X)
##    Using np::npcdens with data-driven bandwidth selection
## ------------------------------------------------------------

 
load(file.path(nicu_outdir, "cdenz.RData"))
 
pi_hat <- as.numeric(fitted(cde_fit))  # { \hat pi(Z_i | X_i) }_{i=1}^n

df_plot <- data.frame(pi_hat = pi_hat)

p1 <- ggplot(df_plot, aes(x = pi_hat)) +
  geom_histogram(
    bins = 50,
    fill = "gray85",
    color = "white"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 1
  ) +
  labs(x = expression(hat(pi)(Z[i]~"|"~bold(X)[i])),
    y = "Frequency"
  ) + theme_bw() + xlim(0, 0.15)
  
if (interactive()) print(p1)
## ------------------------------------------------------------
## 2) Marginal density estimation of Z
##    Using np::npudens with data-driven bandwidth selection
## ------------------------------------------------------------

load(file.path(nicu_outdir, "mdenz.RData"))

## Z-Density-Est.R saves the fitted object but not the data frame it was fitted
## on.  marg_fit was fitted with trainiseval = TRUE, so its evaluation points ARE
## the training data and df_full can be recovered from it exactly -- the refit
## below then reproduces the cached bandwidth (0.9275) to the digit.
df_full <- data.frame(z = as.numeric(marg_fit$eval[[1]]))

bw_marg <- npudensbw(~ z, data = df_full, bwmethod = "normal-reference")

## Explicit grid control, for a publication-ready line.
z_grid <- seq(min(df_full$z, na.rm = TRUE), max(df_full$z, na.rm = TRUE), length.out = 200)
marg_fit_grid <- npudens(bws = bw_marg, edat = data.frame(z = z_grid))

df_marg <- data.frame(
  z = z_grid,
  density = as.numeric(fitted(marg_fit_grid))
)

p2 <- ggplot(df_marg, aes(x = z, y = density)) +
  geom_line(linewidth = .5) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Travel time differential (Z)",
    y = "Density"
  ) + theme_bw()

if (interactive()) print(p2)
liv_ensure_dir(nicu_figdir)
ggsave(file.path(nicu_figdir, "Figure-S4a.pdf"), p1, width = 5, height = 4)
ggsave(file.path(nicu_figdir, "Figure-S4b.pdf"), p2, width = 5, height = 4)

