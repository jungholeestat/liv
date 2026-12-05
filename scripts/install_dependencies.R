# Install packages for the active simulation and application workflows.
# Run from the repository root: Rscript scripts/install_dependencies.R
packages <- c(
  "MASS", "KernSmooth", "foreach", "doParallel", "ggplot2", "numDeriv",
  "SuperLearner", "ranger", "gam", "foreign", "mvtnorm", "lokern",
  "dplyr", "np", "ivmte"
)
missing <- packages[!vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
cat("Active-workflow package installation completed.\n")
cat("Bounds re-estimation also needs a separately installed, licensed Gurobi R package.\n")
cat("These are installation instructions, not a package-version lockfile.\n")
