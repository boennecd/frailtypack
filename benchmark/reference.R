# Rscript --vanilla benchmark/reference.R fits-4.rds
# Evaluate the marginal likelihood from the data and the reported parameters.
# Cases 4 to 6 have one Gaussian frailty per patient and no delayed entry.
reference <- function(b, model, data) {
  joint <- model == "joint"
  sex <- model.matrix(object = ~ sex, data = data)[, 2]
  stop <- if (model == "shared") data$time else data$t.stop
  start <- if (model == "shared") 0 else data$t.start
  risk <- exp(x = b[if (joint) 7 else 4] * sex)
  H <- (stop / b[2])^b[1] * risk
  exposure <- H - (start / b[2])^b[1] * risk
  events <- data$event * log(x = b[1] * H / stop)
  sd <- sqrt(x = b[if (joint) 5 else 3])
  patients <- split(x = seq_len(length.out = nrow(x = data)), f = data$id)
  marginal <- function(i) {
    count <- sum(data$event[i])
    total <- sum(exposure[i])
    terminal <- alpha <- log_hazard <- 0
    if (joint) {
      last <- i[which.max(x = stop[i])]
      terminal <- (stop[last] / b[4])^b[3] * exp(x = b[8] * sex[last])
      alpha <- b[6]
      count <- count + alpha * data$death[last]
      log_hazard <- data$death[last] * log(x = b[3] * terminal / stop[last])
    }
    value <- integrate(f = function(u) {
      dnorm(x = u, sd = sd) * exp(x = count*u - total*exp(x = u) -
                                     terminal*exp(x = alpha*u))
    }, lower = -Inf, upper = Inf, rel.tol = 1e-11, abs.tol = 1e-18)
    log_hazard + log(x = value$value)
  }
  sum(events) + sum(vapply(X = patients, FUN = marginal, FUN.VALUE = numeric(length = 1L)))
}

fits <- readRDS(file = commandArgs(trailingOnly = TRUE)[1])
load(file = "data/readmission.rda")
d <- readmission[readmission$id %in% head(x = unique(x = readmission$id), n = 400L), ]
for (v in c("t.start", "t.stop", "time")) d[[v]] <- d[[v]] / 365
for (i in 4:6) {
  model <- c("shared", "ag", "joint")[i - 3L]
  print(x = model)
  values <- t(x = vapply(X = fits[[i]][[1L]], FUN = function(f) {
    stopifnot(f$status == 1L)
    ref <- reference(b = f$b, model = model, data = d)
    c(fitted = f$loglik, reference = ref, error = abs(x = f$loglik - ref))
  }, FUN.VALUE = numeric(length = 3L)))
  print(x = values, digits = 10)
  stopifnot(values["adaptive", "error"] < 1e-5, values["genz", "error"] < 5e-3)
}
