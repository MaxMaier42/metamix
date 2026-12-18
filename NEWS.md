# metamixr 0.1.1

## Prior on the number of components and prior normalisation

* The Stan programs now contain two normalising constants of the priors:
  `lgamma(M + 1)` for the normal prior on the ordered component means
  (`mean_prior = "normal"`) and `M * log(2)` for the half-normal prior on
  `tau` (`tau_prior = "half_normal"`). The priors on the parameters are now
  normalised densities for every combination of `mean_prior` and `tau_prior`.
* `re_mix()`, `sel_mix()` and `sel_flexpb()` gain the argument
  `comp_prior_rate` (`0.5` by default, or `1`). The log density of every model
  now includes the weight of a Poisson prior on the number of components `M`,
  `M * log(comp_prior_rate) - lgamma(M + 1)`. The value returned by
  `bridgesampling::bridge_sampler()` is therefore the marginal likelihood of
  the data multiplied by the prior weight `comp_prior_rate^M / M!`:
    * normalising these values across models gives posterior model
      probabilities under the Poisson prior (no further prior model
      probabilities should be supplied);
    * results obtained when fitting the method are the same as with the
      previous version for the default priors (normal prior on the means and
      half-normal prior on `tau`), but the update makes the Poisson prior
      explicit and allows users to vary the rate of the Poisson prior on the
      number of components;
    * ratios between models with different `M` should be interpreted as
      posterior odds rather than directly as Bayes factors.

# metamixr 0.1.0

Initial release.

* `re_mix()`, `sel_mix()` and `sel_flexpb()` fit Bayesian meta-analytic
  mixture models without publication bias adjustment, with a common
  step-function selection model, and with group-specific selection models.
* `sim_mix()` simulates data from the models.
* `mertens_nudge` provides the nudging meta-analysis of Mertens et al. (2022).
* Four vignettes: getting started, an application to the nudging literature,
  resolving multimodality, and a comparison with RoBMA.
