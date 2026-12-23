# Rscript --vanilla benchmark/accuracy.R /absolute/pr/lib
.libPaths(new = c(commandArgs(trailingOnly = TRUE)[1L], .libPaths()))
library(package = frailtypack)

# Compare the same cluster at fixed parameters. This removes variation from
# the outer Marquardt optimization. See tests/testthat/test-gh.R for assertions.
compare <- function(cov) {
  dim <- if (cov[2] == 0) 1L else 2L
  if (dim == 1L) {
    load <- c(1, 0, 1.3, 0, -.8, 0)
    ref <- log(x = integrate(f = function(b) {
      exp(x = 3.5*b - .4*exp(x = b) - 1.7*exp(x = 1.3*b) - .3*exp(x = -.8*b)) *
        dnorm(x = b, sd = sqrt(x = cov[1]))
    }, lower = -Inf, upper = Inf, rel.tol = 1e-12)$value)
  } else {
    load <- c(1, 0, 0, 1, 1.2, -.8)
    reference <- function(order) {
      gh <- statmod::gauss.quad.prob(n = order, dist = "normal")
      u <- sqrt(x = cov[1]) * gh$nodes
      v <- outer(X = cov[3]*gh$nodes, Y = sqrt(x = 1-cov[3]^2)*gh$nodes,
                 FUN = "+") * sqrt(x = cov[2])
      eta <- 1.2*u - .8*v
      logf <- 3*u + v + eta - .4*exp(x = u) - 1.7*exp(x = v) - .3*exp(x = eta)
      log(x = sum(outer(X = gh$weights, Y = gh$weights) * exp(x = logf)))
    }
    ref <- reference(order = 150L)
    stopifnot(abs(x = ref - reference(order = 120L)) < 1e-11)
  }
  rules <- data.frame(order = c(5, 9, 15, 20, 32, 50, 9, 9, 9),
                      level = c(rep(x = 0, times = 6), 5, 10, 16))
  error <- function(adaptive) {
    vapply(X = seq_len(length.out = nrow(x = rules)), FUN = function(i) {
      ans <- .Fortran(frailtypack:::C_frailtygh,
        as.integer(x = c(rules$order[i], rules$level[i], adaptive, dim)),
        as.double(x = cov), as.double(x = load), c(3, 1, 1), c(.4, 1.7, .3),
        value = double(length = 1L))
      abs(x = ans$value - ref)
    }, FUN.VALUE = numeric(length = 1L))
  }
  cat("Dimension", dim, "covariance inputs", cov, "reference", format(x = ref, digits = 14), "\n")
  rules$fixed <- error(adaptive = FALSE)
  rules$adaptive <- error(adaptive = TRUE)
  rules$order[rules$level > 0] <- NA
  print(x = rules, digits = 5)
}

compare(cov = c(.7, 0, 0))
compare(cov = c(4, 0, 0))
compare(cov = c(.8, .5, -.35))
