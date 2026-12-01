# How do the two model comparisons in tests/testthat/test-slow_model_selection.R
# behave with more posterior draws and with more studies?
# This repeats both tests for a given number of studies K and prints the log
# marginal likelihoods and posterior model probabilities, with the corrected
# priors and with the old (unnormalised) priors. The old values follow exactly
# from the new ones:  old logml = new logml - M * log(2) - log(M!)
# cv is the coefficient of variation of the bridge-sampling estimate of the
# marginal likelihood (its approximate relative error).
#
# Run from the package root:  Rscript scratch/model_selection_diagnostic.R 300
#                             Rscript scratch/model_selection_diagnostic.R 1000

devtools::load_all(".", quiet = TRUE)
library(bridgesampling)

K <- as.integer(commandArgs(trailingOnly = TRUE)[1])
mcmc <- list(chains = 4, cores = 4, iter = 5000, warmup = 1000, seed = 1, refresh = 0)
cat("K =", K, "studies; 4 chains with 4000 post-warmup draws each\n")

report <- function(fits, M) {
  bridges <- lapply(fits, function(f) bridge_sampler(f, silent = TRUE))
  logml <- sapply(bridges, function(b) b$logml)
  cv    <- sapply(bridges, function(b) error_measures(b)$cv)
  logml_old <- logml - M * log(2) - lgamma(M + 1)
  pmp     <- exp(logml - max(logml)) / sum(exp(logml - max(logml)))
  pmp_old <- exp(logml_old - max(logml_old)) / sum(exp(logml_old - max(logml_old)))
  print(round(cbind(M = M, logml = logml, cv = cv, pmp = pmp, pmp_old_constants = pmp_old), 3))
}

fit_re <- function(dat, M) {
  suppressWarnings(do.call(re_mix, c(list(dat$y, dat$sds, M = M), mcmc)))
}
fit_sel <- function(dat, M) {
  suppressWarnings(do.call(sel_mix, c(list(dat$y, dat$sds, M = M, steps = c(0.95, 0.975)), mcmc)))
}

# ---- test 1: one component, no publication bias (true model: re1) ----
set.seed(42)
dat <- sim_mix(K = K, M = 1, mu = 0, tau = 0.2, steps = c(0.5, 0.95), weights = c(1, 1, 1), one_sided = TRUE)
fits <- list(re1 = fit_re(dat, 1), re2 = fit_re(dat, 2), sel1 = fit_sel(dat, 1), sel2 = fit_sel(dat, 2))
cat("\nTest 1: data from one component without publication bias (true model: re1)\n")
report(fits, M = c(1, 2, 1, 2))

# ---- test 2: two components with publication bias (true model: sel2) ----
set.seed(42)
dat <- sim_mix(K = K, M = 2, mu = c(0, 1), tau = c(0.1, 0.2), steps = c(0.95, 0.975),
               weights = c(0.2, 0.5, 1), one_sided = TRUE)
fits <- list(re1 = fit_re(dat, 1), re2 = fit_re(dat, 2), re3 = fit_re(dat, 3),
             sel1 = fit_sel(dat, 1), sel2 = fit_sel(dat, 2), sel3 = fit_sel(dat, 3))
cat("\nTest 2: data from two components with publication bias (true model: sel2)\n")
report(fits, M = c(1, 2, 3, 1, 2, 3))
