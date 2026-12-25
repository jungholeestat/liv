# Figure S4. From the repository root, source this file in Figure2.R.
# The public inputs contain only the values displayed in the two panels.
local({
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Figure S4 requires ggplot2. Please install it before plotting.")

  input <- file.path("application", "data")
  paths <- file.path(input, c("Figure-S4a-counts.csv", "Figure-S4b-grid.csv"))
  if (!all(file.exists(paths)))
    stop("Run from the liv repository root. Missing: ",
         paste(paths[!file.exists(paths)], collapse = ", "))

  bars <- utils::read.csv(paths[1])
  curve <- utils::read.csv(paths[2])
  stopifnot(
    identical(names(bars), c("xmin", "xmax", "count")),
    identical(names(curve), c("z", "density")),
    nrow(bars) == 48L, nrow(curve) == 200L,
    all(is.finite(as.matrix(bars))), all(is.finite(as.matrix(curve))),
    all(bars$xmin < bars$xmax), all(diff(bars$xmin) > 0),
    all(bars$count >= 0 & bars$count == floor(bars$count)),
    all(diff(curve$z) > 0), all(curve$density >= 0)
  )

  # The original 50-bin histogram omitted two bins crossing the axis limits.
  # Draw the 48 visible rectangles directly to preserve the original counts.
  p1 <- ggplot2::ggplot(bars) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = count),
      fill = "gray85", colour = "white", linewidth = 0.5
    ) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 1) +
    ggplot2::labs(x = expression(hat(pi)(Z[i]~"|"~bold(X)[i])),
                  y = "Frequency") +
    ggplot2::theme_bw() + ggplot2::xlim(0, 0.15)

  # The grid is equally spaced. Its points do not represent individual records.
  p2 <- ggplot2::ggplot(curve, ggplot2::aes(x = z, y = density)) +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::labs(x = "Travel time differential (Z)", y = "Density") +
    ggplot2::theme_bw()

  out <- Sys.getenv("NICU_FIGDIR", file.path("results", "application", "figures"))
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE))
    stop("Cannot create figure directory: ", out)
  ggplot2::ggsave(file.path(out, "Figure-S4a.pdf"), p1, width = 5, height = 4)
  ggplot2::ggsave(file.path(out, "Figure-S4b.pdf"), p2, width = 5, height = 4)
})
