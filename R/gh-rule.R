# The native likelihood receives the order, grid level (zero for Hermite)
# and adaptation flag in this order. The model supplies the dimension.
gh_rule <- function(order, genz.level, adaptive) {
  if (!is.logical(x = adaptive) || length(x = adaptive) != 1L || is.na(x = adaptive))
    stop("'adaptive' must be TRUE or FALSE.")
  if (!is.numeric(x = order) || length(x = order) != 1L ||
      !is.finite(x = order) || order < 1 || order != floor(x = order) ||
      order > 256)
    stop("Supply an integer from 1 to 256 for the Gauss-Hermite order.")
  if (is.null(x = genz.level)) {
    genz.level <- 0L
  } else if (!is.numeric(x = genz.level) || length(x = genz.level) != 1L ||
             !genz.level %in% 2:16) {
    stop("'genz.level' must be an integer from 2 to 16.")
  }
  as.integer(x = c(order, genz.level, adaptive))
}

print_gh_rule <- function(x, order = NULL) {
  mode <- if (isTRUE(x = x$adaptive)) "Adaptive" else "Fixed"
  if (!is.null(x = x$genz.level)) {
    cat("   ", mode, " Genz-Keister quadrature at level ", x$genz.level, "\n", sep = "")
  } else {
    if (is.null(x = order))
      order <- if (is.null(x = x$nb.gh)) x$n.nodes else x$nb.gh
    cat("   ", mode, " Gauss-Hermite quadrature with ", order,
        " nodes per dimension\n", sep = "")
  }
}
