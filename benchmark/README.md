# Checking the Gaussian quadrature fits

Use two separate library trees. Run the following from the root of this branch
on Linux with R 4.4 or newer and the usual frailtypack dependencies installed.
The scripts use the data distributed with the package.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
mkdir "$work/old" "$work/pr"
git worktree add --detach "$work/base" 110a316488c66f7f862c296ade574bd42721b7c5
git clone https://github.com/boennecd/quadLik.git "$work/quadLik"
git -C "$work/quadLik" checkout 130e430a765044ddc76037c5e80141e91977aafb
Rscript --vanilla -e 'install.packages(pkgs = c("psqn", "Rcpp", "RcppArmadillo", "testthat"), repos = "https://cloud.r-project.org")'
R CMD INSTALL "$work/quadLik/quadLik"
R CMD INSTALL --preclean -l "$work/old" "$work/base"
R CMD INSTALL --preclean -l "$work/pr" .

Rscript --vanilla benchmark/accuracy.R "$work/pr"
Rscript --vanilla benchmark/other-fits.R "$work/old" "$work/pr"
Rscript --vanilla benchmark/longitudinal.R "$work/pr"
gfortran -fPIC -c -Isrc -o "$work/trial.o" benchmark/trial.f90
g++ -shared -o "$work/trial.so" "$work/trial.o" "$work/pr/frailtypack/libs/frailtypack.so"
Rscript --vanilla benchmark/trial.R "$work/trial.so"

# Set the last argument to the number of measured rounds.
# Append case numbers to run a subset, for example 3 4 5 6 for three rounds of cases 4–6.
Rscript --vanilla benchmark/fits.R "$work/old" "$work/pr" 3
Rscript --vanilla benchmark/reference.R fits-1.rds
```

The trial driver uses the Fortran module files left in `src` by the local
installation. Run it in a fresh R process. It sets up a small trial directly
in the same module variables that the optimizer uses. It is excluded from
the package and adds no test entry point to the installed library.

## What the scripts compare

* `fits.R` creates one R worker per installation. It runs the workers in turn,
  reverses the order each round and discards one warm-up per case. It measures
  whole Weibull fits with elapsed wall time. Data selection and an explicit
  garbage collection precede each measurement. The script prints medians and
  saves every measured fit summary to `fits-<first case>.rds`. The two workers
  must load the requested installations. Both fixed fits must converge and
  their absolute log-likelihood difference must be below 0.001.
* Cases 1–3 use the first 150 IDs in `readmission` with 20 nodes. Cases 4–6
  use 400 IDs with 32 nodes. Each set covers gap time, Andersen–Gill and a
  joint recurrent and terminal event model. Times are in years. The gap-time
  models use identical explicit starting values for the frailty and baseline
  hazards. The comparison squares the Weibull and variance parameters that
  enter these likelihoods as squares. It reports maximum absolute parameter
  and standard error differences where available.
* `reference.R` reads cases 4–6 from the saved results. If you ran only
  those three cases, use `fits-4.rds`. For each fit in the first measured
  round it reconstructs the Weibull likelihood from the reported parameters
  and data, then uses R's `integrate()` on each patient's Gaussian frailty.
  This measures integration error at each fit's own parameter values.
* Cases 7 and 8 use 150 IDs from `reduce` and 60 from `dataMultiv`.
  Case 8 compares the historical default with a correctly summed 30 by 30
  tensor and two adaptive rules. Compare the adaptive results with the
  corrected tensor. The original loop carries the inner sum to the next row.
* `other-fits.R` checks grouped and bivariate joint fits, a spline fit and a
  piecewise fit. The grouped example puts multiple subjects in each cluster.
  The new rules count terminal events over those subjects. The historical
  fixed rule uses a single subject's event indicator for the cluster.
* `longitudinal.R` fits the first 35 colorectal patient IDs with a random
  intercept. It compares all parameters and the log likelihood with a
  32-node adaptive fit. The 100-node fixed fit is a second reference.
* `accuracy.R` holds the parameters fixed. It compares the log integral
  with R's `integrate()` in one dimension and an independent 150 by 150
  normal product from `statmod` in two dimensions. The latter must agree
  with a 120 by 120 product within 1e-11. A grid level replaces the Hermite
  order. For example, level 16 has 31 points in one dimension and 285 in two.
* `trial.R` checks patient and trial effects, Clayton and Gumbel copulas,
  and both placements of the Monte Carlo step. Cases 5 and 6 check a
  200-patient trial with a log integral below −800 and an extreme Clayton
  parameter. The reference uses an independent normal product or a direct
  log formula. The two highest rules must agree within 1e-7.

## Accuracy at fixed parameters

Absolute errors in cluster log likelihood on Linux with R 4.5.0 and
`statmod` 1.5.0 are shown below. In the last row the two variances are
0.8 and 0.5 and the correlation is −0.35.

| Frailties | Fixed GH9 | Adaptive GH9 | Fixed GH20 | Adaptive GH20 | Adaptive GK16 |
|---|---:|---:|---:|---:|---:|
| One, variance 0.7 | 7.57e-3 | 4.55e-6 | 1.45e-5 | 4.20e-9 | 1.55e-7 |
| One, variance 4 | 4.28e-4 | 1.35e-6 | 1.05e-4 | 4.66e-8 | 2.08e-6 |
| Two, correlated | 1.60e-3 | 1.71e-7 | 3.90e-6 | 1.72e-8 | 7.56e-7 |

The Hermite order is per dimension. Increasing a sparse grid level can
increase error. Signed weights can even give a nonpositive integral. Check
the optimizer status and compare with higher-order adaptive Hermite before
using a sparse grid result.

## Sensitivity to starting values and units

With automatic starts on the 400-ID gap-time fit in years, the base optimizer
reported −639.90150 and this branch reported −578.56670. Starting both at
`init.Theta = .8` and `init.hazard.weib = c(.7, 3)` gave −578.56670 on both.
The fixed estimates can differ near the boundary because the new kernels
use double-precision nodes and accumulate on the log scale.

With time in days, some exploratory level-16 adaptive fits failed or reached
the iteration limit. On the 150-ID joint example level 5 converged and level
10 failed. Level 16 also converged on a separate run. To repeat the
sensitivity check in a fresh process, replace the library path below.

```r
source(file = "benchmark/fits.R")
info <- setup(lib = "/absolute/pr/library")
for (v in c("t.start", "t.stop", "time"))
  readmission[[v]] <- readmission[[v]] * 365
for (level in c(5L, 10L, 16L)) {
  fit <- fit_once(model = "joint", n = 150L, order = 20L, method = "genz",
                  level = level)
  print(x = c(level = level, status = fit$status, logLik = fit$loglik))
}
```
