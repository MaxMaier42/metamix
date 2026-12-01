# Are the priors normalised?
#
# With prior_only = TRUE no data enter the model, so the marginal likelihood is
# the integral of the prior density over the parameter space. For a properly
# normalised prior that integral is 1, i.e. the bridge-sampling estimate of the
# log marginal likelihood should be 0. Any other value is a constant that is
# missing from (or wrongly added to) the prior, and it distorts comparisons
# between models with different numbers of components.
#
# Constants that were missing before the fix (now added in the Stan programs):
#   half-normal tau:          normal_lpdf(tau | 0, sd) on tau > 0 integrates to 1/2
#                             per component   -> log marginal likelihood - M * log(2)
#   normal on ordered means:  prod N(mu_m) on mu_1 < ... < mu_M integrates to 1/M!
#                                             -> log marginal likelihood - log(M!)
#
# Run from the package root:  Rscript scratch/prior_normalisation_check.R

devtools::load_all(".", quiet = TRUE)
library(bridgesampling)

y  <- c(0.1, 0.2)   # ignored because prior_only = TRUE
se <- c(0.1, 0.1)

res <- NULL
for (mean_prior in c("normal", "gap")) {
  for (tau_prior in c("half_normal", "inv_gamma")) {
    for (M in 1:4) {
      fit <- suppressWarnings(re_mix(y, se, M = M, mean_prior = mean_prior, tau_prior = tau_prior,
                                     prior_only = TRUE, chains = 4, iter = 6000, warmup = 1000,
                                     seed = 1, refresh = 0))
      logml <- bridge_sampler(fit, silent = TRUE)$logml
      expected <- 0
      res <- rbind(res, data.frame(mean_prior = mean_prior, tau_prior = tau_prior, M = M,
                                   logml_prior_only = round(logml, 3),
                                   predicted = round(expected, 3)))
    }
  }
}
print(res, row.names = FALSE)

# the same check for the selection model with the default priors
for (M in 1:3) {
  fit <- suppressWarnings(sel_mix(y, se, M = M, steps = c(0.5, 0.975), prior_only = TRUE,
                                  chains = 4, iter = 6000, warmup = 1000, seed = 1, refresh = 0))
  cat("sel_mix default priors, M =", M, ": logml =",
      round(bridge_sampler(fit, silent = TRUE)$logml, 3),
    " expected 0\n")
}
