# Rscript --vanilla benchmark/longitudinal.R /absolute/pr/lib
.libPaths(new = c(commandArgs(trailingOnly = TRUE)[1L], .libPaths()))
library(package = frailtypack)
data("colorectal", "colorectalLongi", package = "frailtypack")
s <- subset(x = colorectal, subset = id %in% 1:35 & new.lesions == 0)
l <- subset(x = colorectalLongi, subset = id %in% 1:35)

run <- function(order, adaptive = FALSE, level = NULL) {
  fit <- longiPenal(
    formula = Surv(time = time1, event = state) ~ treatment,
    formula.LongitudinalData = tumor.size ~ year + treatment,
    data = s, data.Longi = l, random = "1", id = "id",
    hazard = "Weibull", n.nodes = order, print.times = FALSE,
    adaptive = adaptive, genz.level = level, maxit = 100L)
  stopifnot(!is.null(x = fit), fit$istop == 1L)
  c(logLik = fit$logLik, fit$b)
}

estimates <- rbind(
  fixed9 = run(order = 9L),
  fixed32 = run(order = 32L),
  fixed100 = run(order = 100L),
  fixedGK10 = run(order = 9L, level = 10L),
  adaptive9 = run(order = 9L, adaptive = TRUE),
  adaptiveGK10 = run(order = 9L, adaptive = TRUE, level = 10L),
  adaptive32 = run(order = 32L, adaptive = TRUE))
print(x = estimates, digits = 10)
reference <- estimates["adaptive32", ]
differences <- abs(x = sweep(x = estimates, MARGIN = 2L, STATS = reference))
print(x = cbind(logLik = differences[, 1L], parameters = apply(
  X = differences[, -1L], MARGIN = 1L, FUN = max)), digits = 5)
