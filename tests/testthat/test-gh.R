# The native inputs are the order, grid level, adaptation flag and dimension,
# then two variances and a correlation, and one loading column per process.
cluster_loglik <- function(order, level, adaptive, cov, load, counts, risk) {
  d <- if (cov[2] == 0) 1L else 2L
  .Fortran(C_frailtygh, as.integer(x = c(order, level, adaptive, d)),
           as.double(x = cov), as.double(x = load), as.double(x = counts),
           as.double(x = risk), value = double(length = 1L))$value
}

test_that(desc = "adaptive integration includes the prior and the change of scale", code = {
  for (variance in c(.7, 4)) {
    ref <- integrate(f = function(b) {
      exp(x = 3.5*b - .4*exp(x = b) - 1.7*exp(x = 1.3*b) - .3*exp(x = -.8*b)) *
        dnorm(x = b, sd = sqrt(x = variance))
    }, lower = -Inf, upper = Inf, rel.tol = 1e-12)
    estimate <- function(order, level) {
      cluster_loglik(order = order, level = level, adaptive = TRUE,
                     cov = c(variance, 0, 0), load = c(1, 0, 1.3, 0, -.8, 0),
                     counts = c(3, 1, 1), risk = c(.4, 1.7, .3))
    }
    expect_lt(object = abs(x = estimate(order = 50, level = 0) - log(x = ref$value)),
              expected = 1e-10)
    expect_lt(object = abs(x = estimate(order = 9, level = 10) - log(x = ref$value)),
              expected = 1e-6)
  }
})

test_that(desc = "tensor rows are counted once and correlated frailties use both axes", code = {
  # Independent full product on standard normals, transformed with a lower
  # triangular factor. This also catches a missing off-diagonal Jacobian.
  gh <- statmod::gauss.quad.prob(n = 100L, dist = "normal")
  u <- sqrt(x = .8)*gh$nodes
  v <- outer(X = -.35*gh$nodes, Y = sqrt(x = 1-.35^2)*gh$nodes, FUN = "+") * sqrt(x = .5)
  eta <- 1.2*u - .8*v
  logf <- 3*u + v + eta - .4*exp(x = u) - 1.7*exp(x = v) - .3*exp(x = eta)
  ref <- log(x = sum(outer(X = gh$weights, Y = gh$weights) * exp(x = logf)))
  estimate <- function(order, level, adaptive) {
    cluster_loglik(order = order, level = level, adaptive = adaptive,
                   cov = c(.8, .5, -.35), load = c(1, 0, 0, 1, 1.2, -.8),
                   counts = c(3, 1, 1), risk = c(.4, 1.7, .3))
  }
  expect_lt(object = abs(x = estimate(order = 50, level = 0, adaptive = FALSE) - ref),
            expected = 1e-9)
  expect_lt(object = abs(x = estimate(order = 32, level = 0, adaptive = TRUE) - ref),
            expected = 1e-9)
  expect_lt(object = abs(x = estimate(order = 9, level = 16, adaptive = TRUE) - ref),
            expected = 1e-6)
  expect_lt(object = abs(x = estimate(order = 9, level = 16, adaptive = FALSE) - ref),
            expected = 5e-4)
})

test_that(desc = "fixed scalar cache refreshes when the order or loading changes", code = {
  for (n in c(9, 20, 20, 9)) {
    for (a in c(-1, .7)) {
      gh <- statmod::gauss.quad(n = n, kind = "hermite")
      x <- gh$nodes
      ref <- log(x = sum(gh$weights * exp(x = x^2 + a*x - 4*exp(x = a*x)) *
                          dnorm(x = x, sd = .6)))
      result <- cluster_loglik(order = n, level = 0, adaptive = FALSE,
                               cov = c(.36, 0, 0), load = c(a, 0, 0, 0, 0, 0),
                               counts = c(1, 0, 0), risk = c(4, 0, 0))
      expect_equal(object = result, expected = ref, tolerance = 1e-12)
    }
  }
})

test_that(desc = "invalid rules fail before fitting", code = {
  for (level in list(NA, 1, 2.5, 17, c(3, 4), "5"))
    expect_error(object = gh_rule(order = 9, genz.level = level, adaptive = TRUE),
                 regexp = "genz.level")
  expect_error(object = gh_rule(order = 9, genz.level = NULL, adaptive = 1),
               regexp = "adaptive")
})

test_that(desc = "adaptive shared fits agree with direct integration", code = {
  data("readmission", package = "frailtypack", envir = environment())
  d <- readmission[readmission$id %in% head(x = unique(x = readmission$id), n = 150L), ]
  d$time <- d$time / 365
  for (level in list(NULL, 16L)) {
    fit <- frailtyPenal(
      formula = Surv(time = time, event = event) ~ cluster(id) + sex,
      data = d, hazard = "Weibull", RandDist = "LogN", nb.gh = 20L,
      adaptive = TRUE, genz.level = level, print.times = FALSE)
    expect_equal(object = fit$istop, expected = 1)
    shape <- fit$b[1]^2
    scale <- fit$b[2]^2
    sd <- abs(x = fit$b[3])
    lp <- model.matrix(object = ~ sex, data = d)[, 2] * fit$b[4]
    H <- (d$time / scale)^shape * exp(x = lp)
    contributions <- d$event * log(x = shape * H / d$time)
    clusters <- split(x = seq_len(length.out = nrow(x = d)), f = d$id)
    reference <- sum(contributions) + sum(vapply(X = clusters, FUN = function(i) {
      events <- sum(d$event[i])
      risk <- sum(H[i])
      value <- integrate(f = function(b) {
        dnorm(x = b, sd = sd) * exp(x = events*b - risk*exp(x = b))
      }, lower = -Inf, upper = Inf, rel.tol = 1e-10)
      log(x = value$value)
    }, FUN.VALUE = numeric(length = 1L)))
    expect_lt(object = abs(x = fit$logLik - reference), expected = 1e-5)
  }
})

test_that(desc = "quadrature controls leave Monte Carlo and pseudo-adaptation separate", code = {
  expect_error(object = jointSurroPenal(data = data.frame(), int.method = 0, adaptive = TRUE),
               regexp = "supported quadrature")
  expect_error(object = jointSurroCopPenal(data = data.frame(), int.method = 1,
                                          adaptatif = 1, genz.level = 5L),
               regexp = "adaptatif")
  expect_output(object = print_gh_rule(x = list(adaptive = TRUE, genz.level = 5L)),
                regexp = "Adaptive Genz-Keister quadrature at level 5")
})
