# Rscript --vanilla benchmark/fits.R /absolute/base/lib /absolute/pr/lib 5
setup <- function(lib) {
  .libPaths(new = c(lib, .libPaths()))
  library(package = frailtypack)
  stopifnot(find.package(package = "frailtypack") == file.path(lib, "frailtypack"))
  data("readmission", "dataMultiv", "reduce", package = "frailtypack",
       envir = .GlobalEnv)
  # Years keep Weibull scales close to one in the finite-difference optimizer.
  for (v in c("t.start", "t.stop", "time"))
    readmission[[v]] <<- readmission[[v]] / 365
  sessionInfo()
}

fit_once <- function(model, n, order, method, level = 16L) {
  take <- function(x, id) x[id %in% head(x = unique(x = id), n = n), ]
  data <- switch(model,
    multi = take(x = dataMultiv, id = dataMultiv$PATIENT),
    competing = take(x = reduce, id = reduce$id),
    take(x = readmission, id = readmission$id))
  run <- function(...) {
    switch(model,
      shared = frailtyPenal(
        formula = Surv(time = time, event = event) ~ cluster(id) + sex,
        data = data, hazard = "Weibull", RandDist = "LogN", nb.gh = order,
        init.Theta = .8, init.hazard.weib = c(.7, 3),
        print.times = FALSE, ...),
      ag = frailtyPenal(
        formula = Surv(time = t.start, time2 = t.stop, event = event) ~ cluster(id) + sex,
        data = data, recurrentAG = TRUE, hazard = "Weibull", RandDist = "LogN",
        nb.gh = order, print.times = FALSE, ...),
      joint = frailtyPenal(
        formula = Surv(time = t.start, time2 = t.stop, event = event) ~
          cluster(id) + sex + terminal(death),
        formula.terminalEvent = ~ sex, data = data, recurrentAG = TRUE,
        hazard = "Weibull", RandDist = "LogN", nb.gh = order, print.times = FALSE, ...),
      competing = jointRecCompet(
        formula = Surv(time = t.start, time2 = t.stop, event = del) ~
          cluster(id) + treatment + terminal(death) + terminal2(discharge),
        formula.terminalEvent = ~ treatment, formula.terminalEvent2 = ~ treatment,
        data = data, GHpoints = order, recurrentAG = TRUE, hazard = "Weibull",
        constraint.frailty = "exponential", ...),
      multi = multivPenal(
        formula = Surv(time = TIMEGAP, event = INDICREC) ~
          cluster(PATIENT) + v1 + event2(INDICMETA) + terminal(INDICDEATH),
        formula.Event2 = ~ v1, formula.terminalEvent = ~ v1, data = data,
        hazard = "Weibull", print.times = FALSE, ...))
  }
  gc()
  t <- system.time(gcFirst = FALSE, expr = {
    fit <- switch(method,
      default = run(),
      tensor = run(nb.gh = order),
      adaptive = if (model == "multi") run(nb.gh = order, adaptive = TRUE) else run(adaptive = TRUE),
      genz = run(adaptive = TRUE, genz.level = level),
      fixed.genz = run(genz.level = level))
  })
  # These Weibull shape/scale and frailty parameters enter as squares.
  par <- fit$b
  if (model %in% c("shared", "ag", "joint")) {
    idx <- if (model == "joint") 1:5 else 1:3
    par[idx] <- par[idx]^2
  }
  list(ms = 1000 * t[["elapsed"]], loglik = fit$logLik, b = par,
       status = if (model == "competing") fit$critCV[2] else fit$istop,
       se = if (is.matrix(x = fit$varH)) sqrt(x = diag(x = fit$varH)) else if (length(x = fit$varH)) sqrt(x = fit$varH) else NULL)
}

compare <- function(args) {
  libs <- normalizePath(path = args[1:2], mustWork = TRUE)
  reps <- as.integer(x = args[3])
  workers <- parallel::makePSOCKcluster(names = 2L)
  on.exit(expr = parallel::stopCluster(cl = workers))
  print(x = parallel::clusterApply(cl = workers, x = libs, fun = setup))
  cases <- data.frame(model = c("shared", "ag", "joint", "shared", "ag", "joint",
                                "competing", "multi"),
                      n = c(150, 150, 150, 400, 400, 400, 150, 60),
                      order = c(20, 20, 20, 32, 32, 32, 20, 30))
  results <- list()
  indices <- if (length(x = args) > 3L) as.integer(x = args[-(1:3)]) else seq_len(length.out = nrow(x = cases))
  for (i in indices) {
    case <- cases[i, ]
    modes <- c("base", "default", "adaptive", "genz")
    if (case$model == "multi") modes <- c("base", "default", "tensor", "adaptive", "genz")
    rounds <- list()
    for (r in 0:reps) {
      pair <- list()
      for (m in if (r %% 2L) modes else rev(x = modes)) {
        j <- if (m == "base") 1L else 2L
        pair[[m]] <- parallel::clusterCall(
          cl = workers[j], fun = fit_once, model = case$model, n = case$n,
          order = case$order, method = if (j == 1L) "default" else m)[[1L]]
      }
      if (r > 0) rounds[[r]] <- pair
      message("Finished case ", i, ", round ", r)
    }
    results[[i]] <- rounds
    saveRDS(object = results, file = paste0("fits-", indices[1], ".rds"))
    for (m in modes) {
      values <- vapply(X = rounds, FUN = function(pair) {
        f <- pair[[m]]
        b <- pair$base
        c(ms = f$ms, status = f$status, likelihood = f$loglik,
          delta = abs(x = f$loglik - b$loglik), parameters = max(abs(x = f$b - b$b)),
          se = if (length(x = f$se)) max(abs(x = f$se - b$se)) else NA_real_)
      }, FUN.VALUE = numeric(length = 6L))
      print(x = cbind(case, method = m, as.data.frame(x = t(x = apply(
        X = values, MARGIN = 1L, FUN = median)))), digits = 9)
      if (m %in% c("base", "default"))
        stopifnot(all(values["status", ] == 1), all(values["delta", ] < 1e-3))
    }
  }
}

if (sys.nframe() == 0L) compare(args = commandArgs(trailingOnly = TRUE))
