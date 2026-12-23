# Rscript --vanilla benchmark/other-fits.R /absolute/base/lib /absolute/pr/lib
source(file = "benchmark/fits.R")

other_fit <- function(model, mode) {
  d <- subset(x = readmission, subset = (t.start == 0 & event == 1) | event == 0)
  d$group <- d$id %% 5 + 1
  fit <- function(...) {
    switch(model,
      grouped = frailtyPenal(
        formula = Surv(time = time, event = event) ~
          cluster(group) + num.id(id) + sex + terminal(death),
        formula.terminalEvent = ~ sex, data = d, hazard = "Weibull",
        RandDist = "LogN", Alpha = "None", ...),
      bivariate = frailtyPenal(
        formula = Surv(time = time, event = event) ~ cluster(id) + sex + terminal(death),
        formula.terminalEvent = ~ sex, data = d, hazard = "Weibull",
        RandDist = "LogN", biv_surv = TRUE, Alpha = "None", ...),
      splines = frailtyPenal(
        formula = Surv(time = time, event = event) ~ cluster(id) + sex,
        data = d, n.knots = 5, kappa = 1, RandDist = "LogN", ...),
      piecewise = frailtyPenal(
        formula = Surv(time = time, event = event) ~ cluster(id) + sex,
        data = d, hazard = "Piecewise-equi", nb.int = 3, RandDist = "LogN", ...))
  }
  f <- switch(mode,
    fixed = fit(nb.gh = 20L, print.times = FALSE),
    adaptive = fit(nb.gh = 20L, adaptive = TRUE, print.times = FALSE),
    genz = fit(nb.gh = 20L, adaptive = TRUE, genz.level = 16L, print.times = FALSE))
  stopifnot(!is.null(x = f), f$istop == 1)
  if (model == "splines") f$logLikPenal else f$logLik
}

other_fits <- function(args) {
  libs <- normalizePath(path = args[1:2], mustWork = TRUE)
  workers <- parallel::makePSOCKcluster(names = 2L)
  on.exit(expr = parallel::stopCluster(cl = workers))
  parallel::clusterApply(cl = workers, x = libs, fun = setup)
  for (model in c("grouped", "bivariate", "splines", "piecewise")) {
    run <- function(j, mode) {
      parallel::clusterCall(cl = workers[j], fun = other_fit, model = model,
                            mode = mode)[[1L]]
    }
    value <- c(base = run(j = 1L, mode = "fixed"), fixed = run(j = 2L, mode = "fixed"),
               adaptive = run(j = 2L, mode = "adaptive"), genz = run(j = 2L, mode = "genz"))
    print(x = data.frame(model = model, t(x = value)), digits = 12)
    stopifnot(abs(x = value[1] - value[2]) < 1e-4)
  }
}

other_fits(args = commandArgs(trailingOnly = TRUE))
