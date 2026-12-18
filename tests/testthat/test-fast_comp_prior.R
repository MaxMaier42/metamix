# The log density of every model is
#   log likelihood + log of the (normalised) priors on the parameters
#   + M * log(comp_prior_rate) - lgamma(M + 1)
# where the last term is the Poisson prior weight of the number of components.
#
# The tests below evaluate the log density of the Stan model at one fixed
# parameter value with rstan::log_prob() and compare it with the same quantity
# computed by hand in R. The comparison is exact (no sampling is involved): the
# fits are only needed to get access to the compiled model, so they are tiny.
# adjust_transform = FALSE gives the density on the original parameter scale
# (without the Jacobian of Stan's internal transformation).

y  <- c(-0.1, 0.2, 0.4, 0.7, 0.1, 0.5)
sd <- c(0.2, 0.15, 0.3, 0.25, 0.2, 0.1)

# parameter value at which the densities are compared (two components)
mu1    <- -0.2
mu_gap <- 0.5
mu     <- c(mu1, mu1 + mu_gap)
tau    <- c(0.1, 0.3)
theta  <- c(0.4, 0.6)

test_that("the log density of re_mix matches the documented priors and Poisson weight", {
  # log likelihood of the two-component random-effects mixture
  loglik <- sum(log(theta[1] * dnorm(y, mu[1], sqrt(sd^2 + tau[1]^2)) +
                    theta[2] * dnorm(y, mu[2], sqrt(sd^2 + tau[2]^2))))

  for (rate in c(0.5, 1)) {
    for (mean_prior in c("normal", "gap")) {
      for (tau_prior in c("half_normal", "inv_gamma")) {
        fit <- suppressWarnings(re_mix(y, sd, M = 2, mean_prior = mean_prior, tau_prior = tau_prior,
                                       comp_prior_rate = rate,
                                       chains = 1, iter = 10, seed = 1, refresh = 0))
        upars <- rstan::unconstrain_pars(fit, list(mu1 = mu1, mu_gap = as.array(mu_gap),
                                                   tau = tau, theta = theta))
        log_density <- rstan::log_prob(fit, upars, adjust_transform = FALSE)

        if (mean_prior == "normal") {
          # two independent normal(0, 1) priors restricted to mu[1] < mu[2]:
          # the restriction keeps 1/2! of the mass, so the density is multiplied by 2!
          log_prior_mu <- sum(dnorm(mu, 0, 1, log = TRUE)) + lgamma(2 + 1)
        } else {
          # normal(0, 1) on the first mean, lognormal(log(0.2), 0.3) on the gap
          log_prior_mu <- dnorm(mu1, 0, 1, log = TRUE) + dlnorm(mu_gap, log(0.2), 0.3, log = TRUE)
        }
        if (tau_prior == "half_normal") {
          # half-normal(0, 0.2): twice the normal density on tau > 0, per component
          log_prior_tau <- sum(dnorm(tau, 0, 0.2, log = TRUE)) + 2 * log(2)
        } else {
          # inverse-gamma(a = 2.5, b = 0.15): b^a / Gamma(a) * tau^(-a - 1) * exp(-b / tau)
          log_prior_tau <- sum(2.5 * log(0.15) - lgamma(2.5) - (2.5 + 1) * log(tau) - 0.15 / tau)
        }
        # Dirichlet(1, 1) on the mixing weights: density 1, log density 0
        log_prior_theta <- 0
        # Poisson weight of M = 2 components: rate^2 / 2!
        log_prior_M <- 2 * log(rate) - lgamma(2 + 1)

        expect_equal(log_density,
                     loglik + log_prior_mu + log_prior_tau + log_prior_theta + log_prior_M,
                     tolerance = 1e-8,
                     info = paste(mean_prior, tau_prior, "rate", rate))
      }
    }
  }
})

test_that("the prior part of the log density of the selection models contains the Poisson weight", {
  # With prior_only = TRUE no data enter the model, so the log density is the
  # log of the priors plus the Poisson weight. Default priors, two components.
  omega_raw <- c(0.2, 0.3, 0.5)
  log_prior_mu  <- sum(dnorm(mu, 0, 1, log = TRUE)) + lgamma(2 + 1)
  log_prior_tau <- sum(dnorm(tau, 0, 0.2, log = TRUE)) + 2 * log(2)
  # Dirichlet(1, 1, 1) on the three selection weights: density 2! = 2
  log_prior_omega <- log(2)

  for (rate in c(0.5, 1)) {
    log_prior_M <- 2 * log(rate) - lgamma(2 + 1)

    # sel_mix: one selection model
    fit <- suppressWarnings(sel_mix(y, sd, M = 2, prior_only = TRUE, comp_prior_rate = rate,
                                    chains = 1, iter = 10, seed = 1, refresh = 0))
    upars <- rstan::unconstrain_pars(fit, list(mu1 = mu1, mu_gap = as.array(mu_gap), tau = tau,
                                               omega_raw = omega_raw, theta = theta))
    expect_equal(rstan::log_prob(fit, upars, adjust_transform = FALSE),
                 log_prior_mu + log_prior_tau + log_prior_omega + log_prior_M,
                 tolerance = 1e-8, info = paste("sel_mix rate", rate))

    # sel_flexpb: two groups, i.e. two selection models with a Dirichlet prior each
    fit <- suppressWarnings(sel_flexpb(y, sd, grp = c(1, 1, 1, 2, 2, 2), M = 2, prior_only = TRUE,
                                       comp_prior_rate = rate,
                                       chains = 1, iter = 10, seed = 1, refresh = 0))
    upars <- rstan::unconstrain_pars(fit, list(mu1 = mu1, mu_gap = as.array(mu_gap), tau = tau,
                                               omega_raw = rbind(omega_raw, omega_raw), theta = theta))
    expect_equal(rstan::log_prob(fit, upars, adjust_transform = FALSE),
                 log_prior_mu + log_prior_tau + 2 * log_prior_omega + log_prior_M,
                 tolerance = 1e-8, info = paste("sel_flexpb rate", rate))
  }
})

test_that("comp_prior_rate = 1 raises the log density by M * log(2) compared with 0.5", {
  # with data, three components, same point in the unconstrained parameter space
  grp <- c(1, 1, 1, 2, 2, 2)
  fit_05 <- suppressWarnings(sel_mix(y, sd, M = 3, comp_prior_rate = 0.5,
                                     chains = 1, iter = 10, seed = 1, refresh = 0))
  fit_1  <- suppressWarnings(sel_mix(y, sd, M = 3, comp_prior_rate = 1,
                                     chains = 1, iter = 10, seed = 1, refresh = 0))
  upars <- rep(0.1, rstan::get_num_upars(fit_05))
  expect_equal(rstan::log_prob(fit_1, upars) - rstan::log_prob(fit_05, upars),
               3 * log(2), tolerance = 1e-8)

  fit_05 <- suppressWarnings(sel_flexpb(y, sd, grp, M = 3, comp_prior_rate = 0.5,
                                        chains = 1, iter = 10, seed = 1, refresh = 0))
  fit_1  <- suppressWarnings(sel_flexpb(y, sd, grp, M = 3, comp_prior_rate = 1,
                                        chains = 1, iter = 10, seed = 1, refresh = 0))
  upars <- rep(0.1, rstan::get_num_upars(fit_05))
  expect_equal(rstan::log_prob(fit_1, upars) - rstan::log_prob(fit_05, upars),
               3 * log(2), tolerance = 1e-8)
})
