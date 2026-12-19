# Shared filesystem paths. Run entry points from the repository root.
liv_root <- local({
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  required <- c("utils/project_paths.R", "simulations", "application", "results")
  if (!all(file.exists(file.path(root, required)))) {
    stop("Run this command from the liv repository root (the directory containing README.md).")
  }
  function() root
})

liv_path <- function(...) file.path(liv_root(), ...)

liv_results <- function(...) liv_path("results", ...)
