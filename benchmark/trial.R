# The first argument is the absolute path to the standalone test driver.
driver <- dyn.load(x = commandArgs(trailingOnly = TRUE)[1L])

# Integrate the independent trial and patient normals in standardized
# coordinates. The two event hazards are one at zero random effects.
reference <- function(copula, n) {
  gh <- statmod::gauss.quad.prob(n = n, dist = "normal")
  x <- .5 * gh$nodes
  y <- .6 * gh$nodes
  if (copula == 0L) {
    conditional <- function(b) {
      s <- x + b
      t <- y + .8*b
      sum(gh$weights * exp(x = s - .25*exp(x = s))) *
        sum(gh$weights * exp(x = t - .35*exp(x = t)))
    }
    return(log(x = sum(gh$weights * vapply(X = .4*gh$nodes, FUN = conditional,
                                            FUN.VALUE = numeric(length = 1L)))))
  }
  grid <- expand.grid(s = x, t = y)
  a <- .25*exp(x = grid$s)
  b <- .35*exp(x = grid$t)
  theta <- 1.2
  if (copula == 1L) {
    # Clayton. Factor out the largest exponent to avoid overflow.
    m <- pmax(a, b)
    logC <- -m - log(x = exp(x = theta*(a-m)) + exp(x = theta*(b-m)) -
                       exp(x = -theta*m))/theta
    z <- log1p(x = theta) + theta*(a+b) + (1+2*theta)*logC
  } else {
    # Gumbel.
    p <- 1 + theta
    q <- (a^p + b^p)^(1/p)
    z <- -q + theta*log(x = a*b/q^2) + log1p(x = theta/q)
  }
  log(x = sum(outer(X = gh$weights, Y = gh$weights) * exp(x = grid$s + grid$t + z)))
}

for (copula in 0:2) {
  ref <- reference(copula = copula, n = 80L)
  stopifnot(abs(x = ref - reference(copula = copula, n = 60L)) < 1e-10)
  estimate <- function(order, level) {
    .Fortran("checktrial", as.integer(x = order), as.integer(x = level), copula,
             value = double(length = 1L), PACKAGE = driver[["name"]])$value
  }
  print(x = c(copula = copula, reference = ref,
              GH9 = estimate(order = 9, level = 0),
              GH15 = estimate(order = 15, level = 0),
              GK10 = estimate(order = 9, level = 10),
              GK16 = estimate(order = 9, level = 16)), digits = 12)
}
