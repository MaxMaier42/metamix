# metamixr: prior normalisation fix — status and how to resume

Written 2026-12-01 on the home PC. Purpose: pick this work up on the office
computer, in particular the two long diagnostic runs that were stopped here.

## 1. Where things stand

- Two normalising constants were missing from the default priors in all three
  Stan programs. They are now added, the package is recompiled, and the fix is
  verified (section 3).
- A guard was added so that `gap_min` is only used with `mean_prior = "gap"`.
- `R CMD check --as-cran` on the rebuilt package: no errors. Fast and quick test
  tiers pass. In the slow tier, the two model-selection tests fail (section 5).
- Open question: with the corrected priors, an extra mixture component is only
  weakly penalised at K = 300. Two diagnostic runs to quantify this were started
  and then stopped; they are the thing to resume (section 6).
- Nothing is committed. Version is still 0.1.0, which is already on CRAN.

## 2. What was wrong

With the default priors, the prior density in Stan did not integrate to 1:

| prior | what was missing | why |
|---|---|---|
| half-normal on each `tau` (`tau_prior = "half_normal"`) | `M * log(2)` | a normal density restricted to `tau > 0` holds half the mass per component |
| normal on the ordered means (`mean_prior = "normal"`) | `lgamma(M + 1)` = log(M!) | the ordered region holds 1/M! of the mass of M independent normals |

Total missing constant c(M) = M log 2 + log M!: 0.693, 2.079, 3.871, 5.951 for
M = 1, 2, 3, 4.

Consequences:

- Posterior estimates are unaffected (a constant does not change the posterior).
- Comparisons between models with the same M are unaffected (for example
  selection vs no selection, or the RoBMA comparison).
- Comparisons across different M under the default priors were biased towards
  fewer components. Every Bayes factor for M over M + 1 components was inflated
  by a fixed factor: 4 (1 vs 2), 6 (2 vs 3), 8 (3 vs 4).
- The gap prior and the inverse-gamma prior were already correctly normalised,
  so analyses using `mean_prior = "gap"` with `tau_prior = "inv_gamma"` are
  unaffected.
- All marginal likelihoods and model probabilities in the vignettes (getting
  started, nudging, multimodality) were computed with the old constants and are
  out of date. The same applies to default-prior comparisons across M in the
  preprint.

## 3. What was changed

Stan programs (same two lines in each):
`inst/stan/random_effects_mix.stan`, `inst/stan/selection_mix.stan`,
`inst/stan/selection_flexpb.stan`

```stan
    // the ordered region holds 1/M! of the mass of M independent normals
    target += normal_lpdf(mu | 0, mu_sd) + lgamma(M + 1);
```

```stan
    // half-normal: a normal restricted to tau > 0 holds half the mass per component
    target += normal_lpdf(tau | 0, tau_sd) + M * log(2);
```

R functions `R/re_mix.R`, `R/sel_mix.R`, `R/sel_flexpb.R`, right after the
existing `gap_min` validation:

```r
  # gap_min only applies to the gap prior
  if(mean_prior != "gap"){
    gap_min <- 0
  }
```

Also changed: `src/stanExports_*.h` (regenerated from the Stan files by
`rstantools::rstan_config()`), and `.Rbuildignore` (added `^scratch$`).

Verification after the fix (logs in `scratch/`):

- Prior-only bridge sampling gives a log marginal likelihood within 0.02 of 0
  for every prior combination, M = 1 to 4, in `re_mix`, `sel_mix` and
  `sel_flexpb` (before the fix: down to -5.96). This includes the gap prior with
  `gap_min > 0` and the default priors with `gap_min = 0.3` (the guard works).
- The likelihood of a single study integrates to 1 over y for `re_mix` and for
  all four selection branches (one-/two-sided, one/two steps) in `sel_mix` and
  `sel_flexpb` (0.9996 to 1.0000; the shortfall is grid error).
- No other missing constants were found. The Dirichlet priors, the gap prior
  with its truncation, the inverse-gamma prior and the denominator of the
  selection likelihood are all fine.

## 4. Check and test status

`R CMD check --as-cran` on `metamixr_0.1.0.tar.gz`: 0 errors, 2 warnings, 3 notes.

- Warning that matters: "Insufficient package version (submitted: 0.1.0,
  existing: 0.1.0)". Version 0.1.0 is on CRAN, so the fix needs a new version.
- The other warning and two of the notes come from a missing LaTeX font package
  (`inconsolata.sty`) on the home PC, not from the package. The third note
  ("unable to verify current time") is harmless.

Tests: fast tier and quick tier pass (120 expectations). Slow tier: all
recovery tests pass; both tests in `test-slow_model_selection.R` fail.

## 5. The open question: model selection with the corrected priors

Both failing tests simulate K = 300 studies (seed 42), fit several models with
the default priors (2 chains, 1000 post-warmup draws each), and require the true
model to have posterior probability above 0.5.

Test 1, data from one component without publication bias:

| model | log marginal likelihood | probability, corrected | probability, old constants |
|---|---|---|---|
| `re_mix` M = 1 (true) | -48.648 | 0.439 | 0.532 |
| `re_mix` M = 2 | -49.802 | 0.138 | 0.042 |
| `sel_mix` M = 1 | -48.937 | 0.329 | 0.398 |
| `sel_mix` M = 2 | -50.197 | 0.093 | 0.028 |

Test 2, data from two components (means 0 and 1, tau 0.1 and 0.2) with
one-sided selection (weights 0.2, 0.5, 1 at steps 0.95, 0.975):

| model | log marginal likelihood | probability, corrected | probability, old constants |
|---|---|---|---|
| `re_mix` M = 1 | -207.918 | 0.000 | 0.000 |
| `re_mix` M = 2 | -185.655 | 0.007 | 0.014 |
| `re_mix` M = 3 | -184.777 | 0.017 | 0.005 |
| `sel_mix` M = 1 | -207.619 | 0.000 | 0.000 |
| `sel_mix` M = 2 (true) | -181.599 | 0.398 | 0.789 |
| `sel_mix` M = 3 | -181.223 | 0.579 | 0.192 |

Reading:

- Test 1: the true model is still the most probable, but below 0.5. Its closest
  rival is the one-component selection model (Bayes factor about 1.3), which
  the fix does not affect.
- Test 2: one component and no selection are decisively rejected, but two vs
  three components is essentially a tie (Bayes factor about 1.5 for three
  components). With the old constants the true model passed only because of the
  built-in factor of 6 against three components.
- Bayes factors for the true number of components over one more: 3.2 and 3.5 in
  test 1, 0.42 and 0.69 in test 2. So a redundant component is barely penalised
  at K = 300 with the default priors.
- These numbers come from one dataset and few draws, so part of the two-vs-three
  tie may be Monte Carlo noise. That is what the runs below are meant to settle.
- Untested explanation: the default priors let an extra component be absorbed
  cheaply (nearly empty, or duplicating an existing one), so the genuine penalty
  grows only slowly with K.

Decision taken so far: do not change the priors for now.

## 6. Runs to resume on the office computer

Both use `scratch/model_selection_diagnostic.R`, which repeats the two tests for
a given K with 4 chains and 4000 post-warmup draws per chain (fixed seed). For
every model it prints the log marginal likelihood, the bridge-sampling error
(`cv`), the model probability with the corrected priors, and the model
probability with the old constants. Each run uses 4 cores.

| run | command | question it answers | estimated time on the home PC |
|---|---|---|---|
| 1 | `Rscript scratch/model_selection_diagnostic.R 300` | How much of the two-vs-three tie at K = 300 is Monte Carlo noise? | about 1 hour |
| 2 | `Rscript scratch/model_selection_diagnostic.R 1000` | How fast does the genuine penalty for an extra component grow with K? | about 3 hours |

Both were started on the home PC and stopped after a few minutes; no results
exist yet. The files `scratch/model_selection_diagnostic_K300.log` and
`scratch/model_selection_diagnostic_K1000.log` are leftovers from the stopped
runs and can be overwritten or deleted.

Steps:

1. Get the changes onto the office computer. Nothing is committed yet. In
   GitHub Desktop on the home PC, commit everything it lists to the development
   branch (not to `main`) and push, then pull that branch on the office
   computer. The check folder, the tarball and the log files are git-ignored,
   so only about 20 files are listed and the logs stay on the home PC; the
   numbers that matter are in section 5 of this document.
2. Recompile the package, from the package folder (about 10 to 15 minutes):

   ```
   Rscript scratch/recompile.R
   ```

3. Optional sanity check that the compiled build has the fix (a few minutes;
   every `logml_prior_only` value should be close to 0):

   ```
   Rscript scratch/prior_normalisation_check.R
   ```

4. Run the two diagnostics, each in its own terminal so they run side by side:

   ```
   Rscript scratch/model_selection_diagnostic.R 300
   ```

   ```
   Rscript scratch/model_selection_diagnostic.R 1000
   ```

Needed on the office computer: R with the C++ toolchain (Rtools on Windows) and
the packages rstan, rstantools, devtools, pkgbuild and bridgesampling. The
scripts load the package source with `devtools::load_all()`, so an older
installed copy of metamixr in the R library is not used. On Windows, do not let
`devtools::load_all()` compile the package itself (it uses debug flags and fails
with "file too big"); always run `scratch/recompile.R` first.

How to read the results:

- Compare the `sel2` and `sel3` rows of test 2, and `re1` against `re2` in
  test 1. If the difference in `logml` is no larger than the `cv` values
  suggest, it is noise.
- If the probability of the true model rises clearly from K = 300 to K = 1000,
  a larger K in the slow tests is a workable fix. If it barely moves, a larger K
  will not rescue the tests and the pass criterion needs changing instead.

## 7. Decisions still open after the runs

1. Slow model-selection tests: increase K, change the criterion from "above 0.5"
   to "true model has the highest probability", or both.
2. Version bump to 0.1.1 and a NEWS entry describing the fix (marginal
   likelihoods under the default priors change; estimates do not).
3. Re-knit the vignettes whose marginal likelihoods changed: getting started,
   nudging (consider adding M = 5, since four components may now be preferred)
   and multimodality (its `compare` chunk hard-codes the nudging values).
4. Whether and how to correct the default-prior model comparisons in the
   preprint.
5. Parked earlier, unrelated to this fix: `re_mix()`, `sel_mix()` and
   `sel_flexpb()` fail for a single study because `y` and `v` are not wrapped in
   `as.array()`; user-specifiable Dirichlet priors; a `sel_flexpb` vignette.

Do not submit `metamixr_0.1.0.tar.gz`: it contains the fix but still carries the
version number that is already on CRAN.

## 8. Files in `scratch/`

| file | what it is |
|---|---|
| `HANDOFF_prior_normalisation.md` | this document |
| `recompile.R` | regenerates the C++ sources and recompiles the package |
| `prior_normalisation_check.R` | prior-only bridge sampling for all prior combinations |
| `normalisation_check_2.R` | remaining prior configurations and the likelihood integral |
| `run_tests.R` | test suite; add the argument `slow` to include the slow tier |
| `model_selection_diagnostic.R` | the diagnostic for the two failing tests (takes K as argument) |
| `model_selection_diagnostic.log` | results of the first diagnostic (K = 300, 2 chains), as in section 5 |
| other `.log` files | logs of the build, check, tests and normalisation checks from the home PC |
| `metamixr.Rcheck/` | output folder of `R CMD check`; can be deleted |
| `gap_guard.txt`, `gap_min_block.txt`, `line.txt` | leftover helper snippets; can be deleted |
