## R CMD check results

0 errors | 0 warnings | 0 notes

* This is an update of metamixr 0.1.0 (see NEWS.md): the priors are now
  normalised for all prior settings and a prior on the number of mixture
  components is made explicit through the new argument `comp_prior_rate`.

## Notes for the reviewers

* The package contains Stan models compiled at install time (rstantools
  package structure); installation takes several minutes.
* The vignettes are pre-computed (static R Markdown with the output included),
  because fitting the models takes minutes to hours. Their executable sources
  (`vignettes/*.Rmd.orig`) are excluded from the build. Consequently the
  RoBMA package and JAGS, which one vignette compares against, are not
  dependencies.
* Tests that run MCMC for more than a few seconds are skipped on CRAN
  (`skip_on_cran()`); the tests that run on CRAN take under a minute.
