# Second normalisation check: everything not covered by prior_normalisation_check.R
#
# Part A: prior-only bridge sampling for the remaining prior configurations.
#         A normalised prior gives a log marginal likelihood of 0.
# Part B: does the likelihood of one study integrate to 1 over y?
#         For fixed parameter values,
#           log likelihood(y) = log_prob(fit with data y) - log_prob(prior-only fit),
#         both evaluated by Stan itself, so nothing is re-implemented in R.
#         The integral over a grid of y values must be 1. This checks the
#         denominator of the selection likelihood in all four branches.
#
# Run from the package root:  Rscript scratch/normalisation_check_2.R

devtools::load_all(".", quiet = TRUE)
library(bridgesampling)

# ---------------------------------------------------------------- Part A ----
y  <- c(0.1, 0.2)   # ignored because prior_only = TRUE
se <- c(0.1, 0.1)
mcmc <- list(chains = 4, iter = 6000, warmup = 1000, seed = 1, refresh = 0)

logml <- function(fit) round(bridge_sampler(fit, silent = TRUE)$logml, 3)

cat("Part A: prior-only log marginal likelihoods\n")

fit <- suppressWarnings(do.call(re_mix, c(list(y, se, M = 3, mean_prior = "gap", tau_prior = "inv_gamma",
                                               gap_min = 0.1, prior_only = TRUE), mcmc)))
cat("re_mix  gap prior with gap_min = 0.1, inv_gamma, M = 3:      ", logml(fit), " expected 0\n")

fit <- suppressWarnings(do.call(sel_mix, c(list(y, se, M = 2, steps = 0.95, mean_prior = "gap",
                                                tau_prior = "inv_gamma", prior_only = TRUE), mcmc)))
cat("sel_mix one step, one-sided, gap, inv_gamma, M = 2:          ", logml(fit), " expected 0\n")

fit <- suppressWarnings(do.call(sel_mix, c(list(y, se, M = 2, steps = c(0.95, 0.975), one_sided = FALSE,
                                                mean_prior = "gap", tau_prior = "inv_gamma",
                                                prior_only = TRUE), mcmc)))
cat("sel_mix two steps, two-sided, gap, inv_gamma, M = 2:         ", logml(fit), " expected 0\n")

fit <- suppressWarnings(do.call(sel_flexpb, c(list(y, se, grp = c(1, 2), M = 2, steps = c(0.95, 0.975),
                                                   mean_prior = "gap", tau_prior = "inv_gamma",
                                                   prior_only = TRUE), mcmc)))
cat("sel_flexpb two groups, gap, inv_gamma, M = 2:                ", logml(fit), " expected 0\n")

fit <- suppressWarnings(do.call(sel_flexpb, c(list(y, se, grp = c(1, 2), M = 2, steps = c(0.95, 0.975),
                                                   unselected = 2, mean_prior = "gap",
                                                   tau_prior = "inv_gamma", prior_only = TRUE), mcmc)))
cat("sel_flexpb two groups, one unselected, gap, inv_gamma, M = 2:", logml(fit), " expected 0\n")

fit <- suppressWarnings(do.call(sel_flexpb, c(list(y, se, grp = c(1, 2), M = 2, steps = c(0.95, 0.975),
                                                   prior_only = TRUE), mcmc)))
cat("sel_flexpb two groups, default priors, M = 2:                ", logml(fit),
    " expected 0\n")

# gap_min is ignored under the normal prior (it is set to 0 inside the R functions)
fit <- suppressWarnings(do.call(re_mix, c(list(y, se, M = 3, gap_min = 0.3, prior_only = TRUE), mcmc)))
cat("re_mix  default priors with gap_min = 0.3, M = 3:            ", logml(fit), " expected 0\n")

# ---------------------------------------------------------------- Part B ----
# One study with standard error 0.25 and z cutoffs at 1 and 2, so the cutoffs on
# the y scale are 0.25 and 0.5 (and -0.25, -0.5 for two-sided selection).
# The grid holds the midpoints of cells of width 0.05, so every cutoff falls
# exactly on a cell edge and the midpoint rule is accurate.
se1    <- 0.25
h      <- 0.05
y_grid <- seq(-2.475, 3.475, by = h)
quick  <- list(chains = 1, iter = 1, warmup = 0, algorithm = "Fixed_param", refresh = 0)

# parameter values at which the likelihood is evaluated (M = 2)
base_pars <- list(mu1 = 0, mu_gap = array(0.6, dim = 1), tau = c(0.1, 0.3), theta = c(0.4, 0.6))
omega_raw_1 <- c(0.3, 0.7)        # omega = (0.3, 1)
omega_raw_2 <- c(0.2, 0.3, 0.5)   # omega = (0.2, 0.5, 1)

# make_fit(y, prior_only) must return a stanfit for a single study with effect y
lik_integral <- function(make_fit, pars) {
  fit0     <- make_fit(0, TRUE)
  u        <- rstan::unconstrain_pars(fit0, pars)
  lp_prior <- rstan::log_prob(fit0, u)
  lik <- numeric(length(y_grid))
  for (j in seq_along(y_grid)) {
    fit_j  <- make_fit(y_grid[j], FALSE)
    lik[j] <- exp(rstan::log_prob(fit_j, u) - lp_prior)
  }
  sum(lik) * h
}

cat("\nPart B: integral of the likelihood of one study over y (should be 1)\n")

make_fit <- function(y, prior_only) {
  suppressWarnings(do.call(re_mix, c(list(array(y, dim = 1), array(se1, dim = 1), M = 2, prior_only = prior_only), quick)))
}
cat("re_mix:                               ", round(lik_integral(make_fit, base_pars), 4), "\n")

for (one_sided in c(TRUE, FALSE)) {
  for (n_step in 1:2) {
    if (n_step == 1) {
      steps <- pnorm(1)
      omega_raw <- omega_raw_1
    } else {
      steps <- pnorm(c(1, 2))
      omega_raw <- omega_raw_2
    }

    # sel_mix
    make_fit <- function(y, prior_only) {
      suppressWarnings(do.call(sel_mix, c(list(array(y, dim = 1), array(se1, dim = 1), M = 2, steps = steps, one_sided = one_sided,
                                               prior_only = prior_only), quick)))
    }
    pars <- c(base_pars, list(omega_raw = omega_raw))
    cat("sel_mix    one_sided =", one_sided, " steps =", n_step, ": ",
        round(lik_integral(make_fit, pars), 4), "\n")

    # sel_flexpb: the study is in group 2, group 1 is unselected
    make_fit <- function(y, prior_only) {
      suppressWarnings(do.call(sel_flexpb, c(list(array(y, dim = 1), array(se1, dim = 1), grp = 2, M = 2, steps = steps,
                                                  one_sided = one_sided, unselected = 1,
                                                  prior_only = prior_only), quick)))
    }
    pars <- c(base_pars, list(omega_raw = rbind(omega_raw, omega_raw)))
    cat("sel_flexpb one_sided =", one_sided, " steps =", n_step, ": ",
        round(lik_integral(make_fit, pars), 4), "\n")
  }
}
