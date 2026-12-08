# Changelog

## BAS (development version)

### Changes

- New argument `tree.prob` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  for `method = "MCMC+BAS"`: with `"dependent"` the tree of models
  sampled in the BAS stage has the probabilities of the dependent
  proposal of `"AMCMC"`, the conditional probability of each variable
  given those before it in the tree, from the regressions of the
  indicators on those before them estimated in the MCMC stage (with the
  inverse-Wishart shrinkage of `lambda`, and bounded by `delta`), rather
  than the product of independent Bernoulli probabilities
  (`"independent"`, the default). These are also the sampling
  probabilities q of `estimator = "BFPS"`, with the marginals of the
  proposal estimated by simulating from it. With `force.heredity = TRUE`
  a variable whose parent is missing has probability 0, so that q is a
  distribution over the models that satisfy the constraints. The tree is
  not updated in the BAS stage (for now). On `UScrime` with 1000 models,
  the RMSE of the marginal inclusion probabilities with `"BFPS"` is
  0.015 with the dependent tree, against 0.41 with the independent tree
  and 0.049 renormalized. `update_tree_AMC()`, written for this but not
  used, set the indicators of each model once for all models, so that
  the path of each model included the variables of the models before it.

- New argument `estimator` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  for the estimators of the posterior probabilities of models, marginal
  inclusion probabilities and BMA quantities from a sample of models
  (Clyde, “Estimating posterior model probabilities via Bayesian model
  based sampling”), computed in C on the log scale by
  `compute_FPS_estimates()`:

  - with `method = "AMCMC"` and `importance.sampling = TRUE`: `"HT"`
    (the default and the previous estimator; Horvitz-Thompson ratio
    estimators), `"HH"` (Hansen-Hurwitz, self-normalized importance
    sampling), `"Bayes_HT"` (the super-population model whose posterior
    mean of the normalizing constant is the Horvitz-Thompson estimate,
    Ghosh and Sinha 1990: the probability of a sampled model is its
    marginal likelihood times prior over that estimate, rather than with
    an importance weight; the BMA estimates are those of `"HT"`) and
    `"Bayes_Basu"` (Basu’s 1971 super-population model with the proposal
    probabilities as the size variable; the marginal inclusion
    probabilities from the model stratified by each variable’s
    inclusion, with the marginals of the proposal estimated by the
    average of the conditional probabilities used in the draws);
  - with `method = "MCMC+BAS"`: `"renormalized"` (the default) or
    `"BFPS"`, Basu’s estimator with the independent Bernoulli sampling
    probabilities. This replaces `FPS = "Bayes_HT"` (`FPS` is
    deprecated), whose marginal inclusion probabilities allocated the
    probability of the models not sampled in proportion to 1 - rho_j,
    the probability of excluding variable j, rather than to the
    probability of the models not sampled that include it; they were off
    by up to 0.8 on `UScrime`. The functions it used,
    `compute_modelprobs_Bayes_HT()` and
    `compute_margprobs_Bayes_BAS_MCMC()`, which were not covered by the
    tests (the test was skipped), are removed.
  - The results have `missing.mass` (the estimated posterior probability
    of the models not sampled), `logC` (the log of the estimated
    normalizing constant), `Pq` (the marginals of the proposal) and, for
    `"Bayes_HT"`, `"Bayes_Basu"` and `"BFPS"`, `postprobs.bma`, the
    weights used by
    [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
    and
    [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md);
    `postprobs` are then the probabilities of the sampled models, which
    sum to one less the missing mass. `postprobs.RN` and `probne0.RN`
    are the renormalized estimates (they were copies of the HT estimates
    with importance sampling).
    [`print()`](http://merliseclyde.github.io/BAS/dev/reference/print.bas.md)
    reports the estimator and the missing mass.

- The log prior probabilities of the models are initialized to -Inf
  (probability 0) in every sampler, so that the slots not filled when a
  sampler stops early are dropped; with the log scale they were 0
  (probability 1).

- Prior probabilities of the models are computed on the log scale, as
  the probabilities underflowed to 0 for large p: the prior of each
  model under `Bernoulli(rep(0.5, p))` is 2^-p, which is 0 in double
  precision for p \> 1074, and the beta-binomial and truncated priors
  are 0 for models of moderate size with smaller p. A model with prior
  probability 0 was never accepted by the MCMC samplers (“initial model
  has 0 prior probability”), and was dropped from the results (BAS
  returned no models with `Bernoulli(rep(0.5, 1100))`, and 100 of 500
  with `beta.binomial(1, 1)`). The results have a new component
  `logprior`, the log prior probabilities; `priorprobs` is
  `exp(logprior)`, which may still be 0.
  [`force.heredity.bas()`](http://merliseclyde.github.io/BAS/dev/reference/force.heredity.bas.md),
  [`update()`](http://merliseclyde.github.io/BAS/dev/reference/update.md),
  [`EB.global()`](http://merliseclyde.github.io/BAS/dev/reference/EB.global.md)
  and the Jeffreys prior in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  renormalize the probabilities on the log scale (two of them scaled the
  marginal likelihoods by their minimum rather than their maximum, which
  could overflow).

- `method = "AMCMC"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  rejected every model proposed after the burnin when p is about 1000 or
  more (or the initial inclusion probabilities are small): the check for
  heredity constraints took the product over the variables of
  `got_parents()`, which without constraints is the initial probability
  of the variable, and the product underflowed to 0. The check is now
  made only with constraints, and for each variable.

- `method = "MCMC+BAS"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md):
  the MCMC stage never returned to its initial model. The tree did not
  record where the initial model was stored, so that proposing it again
  read the log marginal likelihood and prior probability before the
  start of their vectors, and the prior probability found there was 0.
  With the initial model the best model of Hald (posterior probability
  0.25) its frequency was 0.002. The tree of models is also updated at
  the end of the MCMC stage whether or not the inclusion probabilities
  changed, as
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  does, since that update removes the probability of the models already
  visited from the sampling of the BAS stage.

- Fixed the frequencies of the models from the MCMC samplers
  (`method = "MCMC"` and `"AMCMC"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md),
  `"MCMC"` in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md),
  and the MCMC stage of `"MCMC+BAS"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md))
  with `thin > 1`. A model accepted on an iteration that was thinned out
  was not stored, and its visits were counted in the next empty slot,
  which the next model stored then overwrote: the inclusion
  probabilities from `freq` and `which` differed from `probne0.MCMC` by
  about 0.02 on `UScrime` with `thin = 3`. Such a model is now stored
  when the chain is still at it on an iteration that is counted, so that
  the stored models are the states of the thinned chain.

- The burnin of the MCMC samplers is no longer counted in `freq`,
  `postprobs.MCMC` and `probne0.MCMC`, as documented for
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  (“iterations to discard”); the models visited in the burnin are kept,
  with frequency 0, and are used with `renormalize = TRUE`.
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  with `thin > 1` now counts every `thin` iterations, as
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  does, rather than every iteration. The initial model was also counted
  twice in `freq` (but once in `probne0.MCMC`). With
  `MCMC.iterations = 0` the probabilities are from the marginal
  likelihoods of the models visited (as with `renormalize = TRUE`). The
  MCMC results change accordingly (the same models, with the same
  marginal likelihoods).

- `bas.lm(method = "MCMC+BAS")` started the BAS stage from inclusion
  probabilities that left out the last model of the MCMC stage
  (`compute_modelprobs()` was given `nUnique - 1` models).

- [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  did not drop `deviance` and `intercept` with the models it drops
  (those with prior probability 0), so that the intercepts used by
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  for the models after a dropped one were those of other models; it also
  did not drop `postprobs.RN`.

- `method = "AMCMC"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md):

  - the conditional inclusion probabilities of the adaptive proposal are
    kept between `delta` and `1 - delta`, as intended; only values at or
    beyond 0 and 1 were truncated, so that a probability such as 1e-12
    gave the proposal, and the importance weights, extreme values;
  - the probability of a model under the proposal is computed on the log
    scale, as the product underflowed to 0 for large p, after which the
    chain could not move; the Horvitz-Thompson estimates with
    `importance.sampling = TRUE` use log(1 - (1 - q)^T) computed without
    cancellation for small q;
  - an error is given when the estimated covariance of the indicators is
    not positive definite (for example with `lambda` below p + 1 and a
    short burnin), rather than continuing with the values left by the
    failed Cholesky decomposition;
  - with `importance.sampling = TRUE` the models kept are those drawn
    from the proposal (`freq > 0`), rather than those with `sampleprobs`
    different from 0, which underflows for large p.

- With `force.heredity = TRUE`,
  [`print()`](http://merliseclyde.github.io/BAS/dev/reference/print.bas.md),
  [`summary()`](http://merliseclyde.github.io/BAS/dev/reference/summary.md),
  [`image()`](http://merliseclyde.github.io/BAS/dev/reference/image.bas.md)
  and `plot(which = 4)` show a factor (and its interactions) as one term
  rather than a row for each level, and each degree of
  [`poly()`](https://rdrr.io/r/stats/poly.html) as its own term;
  `by.term = FALSE` gives the columns as before. The fitted objects keep
  the `parents` matrix and the `assign` attribute for this. [GitHub
  issue](https://github.com/merliseclyde/BAS/issues/20)
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- Fixed biased MCMC with `force.heredity = TRUE` (`method = "MCMC"`, and
  the MCMC phase of `"MCMC+BAS"`, in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)).
  The proposals flipped one column and then added its parents or dropped
  the terms that require it, which has no reverse move of the same kind
  (the null model to `x1 + x2 + x1:x2` in one step, but not back), with
  a Metropolis-Hastings ratio of 1; the frequencies overstated the
  models with interactions (two to three times their probability for
  `y ~ x1 * x2 * x3` with no signal). The proposals now add, drop or
  swap whole terms (the levels of a factor, or one degree of
  [`poly()`](https://rdrr.io/r/stats/poly.html)) chosen uniformly among
  the moves possible in the model, with the ratio of the numbers of
  moves in the acceptance probability; the frequencies agree with the
  exact probabilities. As the moves add all the levels of a factor at
  once, MCMC also mixes better over models with factors. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- `force.heredity = TRUE` includes the columns of `poly(x, degree)` by
  degree: degree 2 only with degree 1, also in interactions such as
  `poly(x, 2):z`, rather than all the columns of the polynomial or none;
  the levels of a factor are still included together, and a multivariate
  polynomial `poly(x, z, degree = 2)` as a whole. `poly(x1, 3) + x2` has
  8 models rather than 4. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- `force.heredity = TRUE` is supported with `method = "MCMC+BAS"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md):
  the updates of the sampling probabilities in the tree keep the
  constraint. It is still not implemented for `method = "deterministic"`
  (or `"AMCMC"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)),
  and is now ignored there with a warning rather than silently. GitHub
  issue [\#20](https://github.com/merliseclyde/BAS/issues/20)

- Fixed `method = "MCMC+BAS"` stopping with an error (“BAS finished
  sampling at … models”) when the MCMC phase stayed at its initial
  model: the tree of sampling probabilities was not updated for a single
  model, as new nodes had the stamp of the first model, so its nodes
  kept a placeholder probability. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- Fixed `method = "BAS"` with `force.heredity = TRUE` returning models
  that violate the heredity constraint when an interaction was sorted
  before one of its main effects: the samplers sort the variables by how
  far their inclusion probabilities are from 0.5, and checked the
  constraint only against the variables sorted earlier, so an
  interaction with `initprobs` further from 0.5 than its main effects,
  or a tie that `qsort()` ordered differently (as on macOS), could be
  sampled without them. With heredity constraints the variables are now
  ordered so that each comes after the terms it requires, and ties are
  broken by the order of the columns on every platform. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- With `force.heredity = TRUE`, terms in `include.always` are always
  included with the terms they require (the main effects and lower order
  interactions of an interaction), with a warning if these were not in
  `include.always`. Before, forcing an interaction without its main
  effects made the initial model fail the heredity check, so it was
  reset to the null model and the forced term was dropped. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- With `force.heredity = TRUE`,
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  allocate space for the number of models that satisfy the heredity
  constraints and include the terms in `include.always` (at most
  `n.models`), counted from the same matrix of parents that the samplers
  use, so that the levels of a factor and the columns of
  [`poly()`](https://rdrr.io/r/stats/poly.html) count as one term, as in
  the samplers.
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  counted from the terms of the formula without `include.always`, and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  did not count. The count takes 0.01 s for 30 predictors with a four
  way interaction (11 billion models). GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- New argument `coefficients` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  (default `TRUE`). With `coefficients = FALSE` the coefficients and
  standard errors of each model (`mle` and `mle.se`) are not stored,
  only the summaries of each model (log marginal likelihood, shrinkage,
  R2 or deviance, rank and size, probabilities);
  [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md),
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md),
  [`fitted()`](http://merliseclyde.github.io/BAS/dev/reference/fitted.md),
  [`confint()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md)
  and
  [`list2matrix.bas()`](http://merliseclyde.github.io/BAS/dev/reference/list2matrix.md)
  compute the coefficients of the models they use with the same C code
  as the samplers, by default the top models with posterior probability
  0.999 (at most 10,000). Enumerating 21 predictors (2 million models)
  with
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  takes a 377 MB object and 1.4 GB at most, rather than 1.1 GB and 4.5
  GB, and
  [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
  takes 0.4 s rather than 19 s. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- Fixed a memory leak in the linear model samplers: the Cholesky
  decomposition with pivoting kept its work arrays (about 1.4 KB) for
  every model fit until the sampler returned, so that enumerating 21
  predictors with
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  needed more than 8 GB; it now needs 4.5 GB with the coefficients
  stored. The numerical integration for the CCH priors kept its work
  arrays the same way. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- Fixed a crash (segfault) in `bas.glm(method = "MCMC+BAS")` when
  `bestmodel` was not the null model: the update of the sampling
  probabilities after the MCMC phase read past the last model.

- [`bayesglm.fit()`](http://merliseclyde.github.io/BAS/dev/reference/bayesglm.fit.md)
  gives an error for priors other than
  [`bic.prior()`](http://merliseclyde.github.io/BAS/dev/reference/IC.prior.md),
  [`aic.prior()`](http://merliseclyde.github.io/BAS/dev/reference/IC.prior.md)
  and
  [`IC.prior()`](http://merliseclyde.github.io/BAS/dev/reference/IC.prior.md),
  which are the ones it implements:
  [`g.prior()`](http://merliseclyde.github.io/BAS/dev/reference/g.prior.md)
  crashed R and the others gave obscure errors.
  [`bic.prior()`](http://merliseclyde.github.io/BAS/dev/reference/IC.prior.md)
  without `n` used `n` rather than `log(n)` as the penalty, and the
  standard errors of aliased coefficients were not set. Unsupported
  families and links give the same errors as in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md).

- `initprobs = "marg-eplogp"` in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  gave an error for a factor response.

- [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  with `newdata` used the default contrasts rather than those given to
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  (always) or
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  (when some weights are zero), as the contrasts were taken from the
  model matrix after centering or subsetting.

- `hypergeometric1F1(a, a, x)` returns `x` (the log of `exp(x)`); for
  large `x` it gave `-Inf`.

- Removed code that was not used: the old linear model MCMC sampler
  (`lm_mcmc.c`).

- `method = "MCMC"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  finds the models it has already stored with a hash table rather than
  the tree used for sampling without replacement (`method = "BAS"`),
  which took up to p nodes of about 56 bytes for each model: up to 56 KB
  per model when p = 1000, against about 280 bytes in the table. For
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  with p = 1000 and 500,000 iterations, the peak memory drops by 185 MB
  and the run time from 12.9 s to 2.3 s. Results are unchanged. GitHub
  issue [\#20](https://github.com/merliseclyde/BAS/issues/20)

- The `"MCMC"` samplers in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md),
  and `"MCMC+BAS"` in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md),
  keep the log marginal likelihoods of the models that they fit but do
  not store, such as rejected proposals, so that a model proposed again
  is not refit; such a model that is accepted later is refit for its
  coefficients and standard errors. The models are kept in the same hash
  table as a bit set (`8 * ceiling(p/64) + 12` bytes, with the table at
  most half full; about 370,000 models in the default 100 MB when p
  = 1000) up to a memory limit set by the new argument `MCMC.cache`
  (megabytes, default 100; 0 turns it off). Results are unchanged. For a
  Poisson regression with n = 5190 and 12 predictors, 10,000 MCMC
  iterations take 0.6 s rather than 7.4 s with
  [`bic.prior()`](http://merliseclyde.github.io/BAS/dev/reference/IC.prior.md),
  and 3 s rather than 9 s with the
  [`CCH()`](http://merliseclyde.github.io/BAS/dev/reference/CCH.md) and
  [`EB.local()`](http://merliseclyde.github.io/BAS/dev/reference/EB.local.md)
  priors. GitHub issue
  [\#20](https://github.com/merliseclyde/BAS/issues/20)

- `tools/regression` has scripts that compare results with the release
  on CRAN (or any git commit), model by model, with intended changes
  listed in `tools/regression/known-changes.R`;
  `.github/workflows/regression.yaml` runs them on pushes and pull
  requests. The cases include the data from the BACE replication (Porwal
  and Raftery).

- Faster model fitting in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md):
  each IRLS iteration solves the weighted least squares problem by the
  Cholesky decomposition of X’WX (BLAS and LAPACK) rather than the
  LINPACK QR decomposition, which is kept as a fallback for
  rank-deficient or ill-conditioned problems; IRLS starts from the
  fitted values of the previous model fit to the same data, which
  roughly halves the number of iterations (refitting from the family’s
  initial values if it does not converge); and the standard errors are
  computed once, at the final fitted values, rather than at every
  iteration. For a Poisson regression with n = 5190 and 12 predictors,
  enumerating the 4096 models takes about half as long. Results agree
  with previous versions to the convergence tolerance of IRLS (`epsilon`
  in [`glm.control()`](https://rdrr.io/r/stats/glm.control.html)), which
  for the Gamma and negative binomial families (non-canonical links, for
  which IRLS converges linearly) determines the coefficients to about
  sqrt(epsilon); the standard errors are more accurate.

- New families for
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  to account for overdispersion in GLMs.  
  Fully Bayes (`_FB`), integrates out the dispersion parameters or
  empirical Bayes (`_EB`) plugs in the estimate maximizing the marginal
  likelihood of each model). Families are:
  [`Gamma_EB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md),
  [`Gamma_FB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md),
  [`gaussian_EB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md),
  [`gaussian_FB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md),
  [`quasipoisson_EB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md)
  and
  [`quasipoisson_FB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md),
  the `stats` families [`Gamma()`](https://rdrr.io/r/stats/family.html),
  [`gaussian()`](https://rdrr.io/r/stats/family.html) and
  [`quasipoisson()`](https://rdrr.io/r/stats/family.html) are the fully
  Bayes versions (faster as a default); and the negative binomial,
  [`negbin_EB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md)
  (also
  [`negbin()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md),
  the default) and
  [`negbin_FB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md),
  with `variance = "mu + mu^2/theta"` or `"NB2"`), the default of
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) or
  `variance = "phi * mu"` (or `"NB1"`), approximated by quasi-Poisson.
  For NB2 the EB estimate of theta maximizes the marginal likelihood of
  each model (the MLE for AIC and BIC), and the FB version integrates
  over theta with a half-Cauchy(0, 1) prior on 1/theta. Addresses GitHub
  issues [\#15](https://github.com/merliseclyde/BAS/issues/15) and
  [\#106](https://github.com/merliseclyde/BAS/issues/106)

- [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  with `method = "BAS"` returned posterior probabilities of zero when
  constraints (`force.heredity = TRUE`) left fewer models than
  requested: the probabilities were computed in vectors that had been
  replaced when the output was resized. The model inclusion
  probabilities were correct. GitHub issue
  [\#118](https://github.com/merliseclyde/BAS/issues/118)

- [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  accepts the [`quasipoisson()`](https://rdrr.io/r/stats/family.html)
  family (log link) for over-dispersed counts: the Poisson fit with the
  unknown dispersion integrated out (or estimated by empirical Bayes) as
  for the Gamma family, with the extended quasi-likelihood of Nelder and
  Pregibon (1987) as the likelihood, which is also that of the negative
  binomial model with variance phi mu (NB1). Standard errors of the MLEs
  use the Pearson estimate of the dispersion, as in
  [`glm()`](https://rdrr.io/r/stats/glm.html), and
  `confint(parm = "pred")` draws new counts from the negative binomial
  distribution with variance dispersion \* mu when the dispersion
  exceeds 1. GitHub issue
  [\#15](https://github.com/merliseclyde/BAS/issues/15)

- For the [`Gamma()`](https://rdrr.io/r/stats/family.html) family,
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  now integrates the unknown dispersion out of the marginal likelihoods
  under the reference prior 1/phi, with the g-prior on the coefficients
  scaled by the dispersion, rather than plugging in the model-specific
  estimate deviance / sum(weights) and treating it as known. With the
  saddlepoint (extended quasi-likelihood) form of the likelihood the
  result is in closed form in g, (1 + g)^(-p/2) (D + Q/(1 +
  g))^(-(n-1)/2) for the deviance D and Wald statistic Q at unit
  dispersion, and the mixtures of g-priors are computed by the same
  numerical integration as for the other families. The family
  [`Gamma_EB()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md)
  uses instead the empirical Bayes (marginal maximum likelihood)
  estimate of the dispersion for each model. The estimate of the
  dispersion for each model is returned in the new component
  `dispersion` and is used by
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  and
  [`confint()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md).
  The AIC, BIC and test-based Bayes factor priors are unchanged. This
  changes the marginal likelihoods, posterior probabilities and `Q` for
  Gamma models with the other priors. GitHub issue
  [\#106](https://github.com/merliseclyde/BAS/issues/106)

- For the [`Gamma()`](https://rdrr.io/r/stats/family.html) family the
  dispersion is integrated out of the exact likelihood rather than its
  saddlepoint form, which drops the terms of Stirling’s series for log
  Gamma(1/phi) beyond the first and understated log Bayes factors by
  about n (phi_0 - phi_M)/12 (1 to 1.5 for n = 60 and shape 4). The
  correction is computed by adaptive Gauss-Hermite quadrature, exactly
  for the g-prior and local EB and to second order in D + Q u for the
  mixtures of g-priors (errors of about 1e-6 in the log marginal
  likelihood for n = 60 and 5e-4 for n = 15). It adds 5 to 50 percent to
  the time of a Gamma fit. The EB estimate of the dispersion uses an
  O(1) form of the Gamma log-likelihood. GitHub issue
  [\#106](https://github.com/merliseclyde/BAS/issues/106)

- [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  accepts the [`gaussian()`](https://rdrr.io/r/stats/family.html) family
  with the identity link, for which the results above are exact: the
  marginal likelihoods, posterior probabilities, shrinkage and
  predictions agree with
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  for the g-prior, hyper-g, hyper-g/n and local EB priors. GitHub issue
  [\#106](https://github.com/merliseclyde/BAS/issues/106)

- Credible intervals for predictions from
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  on the response scale
  ([`confint()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md)
  for `predict(..., type = "response", se.fit = TRUE)`) are now obtained
  by simulation for all estimators, as an approximation to what a full
  MCMC analysis would give: a model is drawn with its posterior
  probability (the selected model for HPM, MPM and BPM), the linear
  predictor is drawn from its approximate posterior, and the inverse
  link is applied. Intervals for the mean are HPD intervals; previously,
  for HPM, MPM and BPM, the endpoints of the interval for the linear
  predictor were transformed, which gives an equal-tailed interval.
  GitHub issue [\#117](https://github.com/merliseclyde/BAS/issues/117)

- Prediction intervals for new observations from
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  (`parm = "pred"`) are now HPD sets of draws from the posterior
  predictive distribution of the family given the mean (binomial with
  the number of trials given by the new `weights` argument of
  [`predict.basglm()`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md),
  Poisson, or Gamma), computed from the estimated probability mass
  function for the binomial and Poisson families, with coverage at least
  the nominal level. Previously they were based on a delta-method
  standard deviation on the link scale, which gave intervals for a
  probability rather than for a binary outcome or a count. `se.pred` and
  `se.bma.pred` are now the posterior predictive standard deviations of
  a new observation on the response scale, sqrt(Var(mu) + E\[dispersion
  V(mu) / weights\]), and are `NULL` for `type = "link"`, for which
  `confint(parm = "pred")` gives an error. GitHub issue
  [\#117](https://github.com/merliseclyde/BAS/issues/117)

- For the binomial and Poisson families, where the dispersion is 1,
  intervals use the normal distribution for the linear predictor rather
  than a t distribution with n - rank degrees of freedom (`df` is
  `Inf`). GitHub issue
  [\#117](https://github.com/merliseclyde/BAS/issues/117)

- The `laplace` arguments of
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  and
  [`hypergeometric1F1()`](http://merliseclyde.github.io/BAS/dev/reference/hypergeometric1F1.md)
  are deprecated (with
  [`lifecycle::deprecate_soft()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html))
  and ignored. The Laplace approximation to the integral over g was
  inaccurate (errors of up to 136 in the log marginal likelihood, and
  1.6 in log 1F1 for Wald statistics below 1000) and not faster for a
  whole fit: it saves about 1 microsecond per integral, which is
  negligible beside fitting the GLM for each model (the 2^15 models of a
  logistic regression for UScrime take 1.7 s either way). The integrals
  are now computed by a series or numerical integration. GitHub issue
  [\#116](https://github.com/merliseclyde/BAS/issues/116)

- `prior = "hyper-g-laplace"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and `newprior = "hyper-g-laplace"` in
  [`update()`](http://merliseclyde.github.io/BAS/dev/reference/update.md)
  are deprecated (with
  [`lifecycle::deprecate_soft()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html))
  in favour of `"hyper-g"`, which is exact. The Laplace approximation
  has errors of about 0.1 in the log marginal likelihood and up to about
  0.035 in the shrinkage for all n. GitHub issue
  [\#115](https://github.com/merliseclyde/BAS/issues/115)

- `prior = "hyper-g-n"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  now obtains the marginal likelihood and the posterior mean of the
  shrinkage factor g/(1 + g) by numerical integration over log(g) rather
  than a Laplace approximation, so results change slightly (by about 0.1
  in the log marginal likelihoods; marginal inclusion probabilities for
  UScrime change by less than 0.001). GitHub issue
  [\#115](https://github.com/merliseclyde/BAS/issues/115)

- [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`update()`](http://merliseclyde.github.io/BAS/dev/reference/update.md)
  give an error if `alpha` is not greater than 2 for the hyper-g priors
  (for which the prior is otherwise improper) or not positive for
  `"JZS"`. GitHub issue
  [\#115](https://github.com/merliseclyde/BAS/issues/115)

- The default prior in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  is now `prior = "JZS"` (Jeffreys-Zellner-Siow), which obtains marginal
  likelihoods and posterior means of the shrinkage factor g/(1 + g) by
  numerical integration, rather than `prior = "ZS-null"`, which uses a
  Laplace approximation for the same prior. Results with the default
  prior will change slightly (e.g. marginal inclusion probabilities for
  the Hald and UScrime examples change by up to about 0.02); use
  `prior = "ZS-null"` for the old results. `prior = "ZS-null"` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and `newprior = "ZS-null"` in
  [`update()`](http://merliseclyde.github.io/BAS/dev/reference/update.md)
  are deprecated (with
  [`lifecycle::deprecate_soft()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html)),
  and examples, the vignette and tests now use `"JZS"`. GitHub issue
  [\#114](https://github.com/merliseclyde/BAS/issues/114)

- The argument `bestmodel` of
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  is renamed `initial_model`, as it is the model used to start sampling
  (and to fit a single model with `n.models = 1`) rather than a “best”
  model. `bestmodel` still works but is deprecated (with
  [`lifecycle::deprecate_soft()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html),
  which warns once per session when `bestmodel` is used directly, but
  not when it is used by another package, such as JASP); giving both is
  an error. BAS now imports the lifecycle package. The help pages and
  vignette describe how the initial model is used, with examples of
  restarting MCMC at the highest probability model and fitting a single
  model. GitHub issue
  [\#42](https://github.com/merliseclyde/BAS/issues/42)

- `method = "deterministic"` never uses `initial_model`, as it
  enumerates models in order of their probability under `initprobs`; a
  warning is now given if `initial_model` (or `bestmodel`) is supplied.
  Variables with `initprobs` of exactly 0.5 now start out of the model
  rather than in it, so that with `n.models = 1` the deterministic
  sampler returns the model with the variables whose `initprobs` are
  greater than 0.5 (the same rule as the median probability model)
  rather than the full model (e.g. the null model for the default
  `initprobs = "Uniform"`). This changes which models are returned only
  when `n.models` is less than the number of models and some `initprobs`
  are 0.5. GitHub issue
  [\#42](https://github.com/merliseclyde/BAS/issues/42)

### New Features

- [`extract_model()`](http://merliseclyde.github.io/BAS/dev/reference/extract_model.md)
  returns a `bas` or `basglm` object for a single model: the highest
  probability model, median probability model or best predictive model
  (`"HPM"`, `"MPM"` or `"BPM"`), or a model given by a formula, column
  names or a 0/1 vector. The model is refit with the same prior
  distributions and other arguments as the original object, so that
  [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md),
  [`confint()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md),
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md),
  [`summary()`](http://merliseclyde.github.io/BAS/dev/reference/summary.md)
  and other methods give inference conditional on that model. GitHub
  issue [\#53](https://github.com/merliseclyde/BAS/issues/53)

- [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  has a new argument `bpm` for `estimator = "BPM"` with `newdata`. With
  `bpm = "newdata"` (the default and the previous behaviour) the best
  predictive model is the model whose predictions are closest to the BMA
  predictions at `newdata`, so it may depend on `newdata`; with
  `bpm = "insample"` it is the model whose fitted values are closest to
  the BMA fitted values for the data used in fitting, as for
  [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
  and
  [`extract_model()`](http://merliseclyde.github.io/BAS/dev/reference/extract_model.md),
  and predictions at `newdata` are from that model. GitHub issue
  [\#49](https://github.com/merliseclyde/BAS/issues/49)

### Bug Fixes

- Tests now cover every line if `src/glm_sampleworep.c` and
  `src/glm_sampleworep_grow.c`, where uncovered lines returned posterior
  probabilities that were zero when constraints
  (`force.heredity = TRUE`) left fewer models than requested. GitHub
  issue [\#118](https://github.com/merliseclyde/BAS/issues/118)

- Tests now cover every reachable line of `R/predict.R`: an unknown
  `estimator`, `newdata` given as a matrix or vector (whose error
  message now reads “deprecated”), the Pearson dispersion for Gamma GLMs
  (against [`predict.glm()`](https://rdrr.io/r/stats/predict.glm.html))
  and a saturated model with estimated dispersion; lines that cannot be
  reached are marked `# nocov` with a note. GitHub issue
  [\#117](https://github.com/merliseclyde/BAS/issues/117)

- [`robust()`](http://merliseclyde.github.io/BAS/dev/reference/robust.md)
  in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  gave `NaN` for a Wald statistic Q of 0; Q is now at least machine
  epsilon. GitHub issue
  [\#116](https://github.com/merliseclyde/BAS/issues/116)

- The marginal likelihoods and shrinkage for the
  [`CCH()`](http://merliseclyde.github.io/BAS/dev/reference/CCH.md)
  priors in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md),
  including the default `CCH(0.5, n, 0)`,
  [`hyper.g()`](http://merliseclyde.github.io/BAS/dev/reference/hyper.g.md),
  [`Jeffreys()`](http://merliseclyde.github.io/BAS/dev/reference/Jeffreys.md)
  and
  [`beta.prime()`](http://merliseclyde.github.io/BAS/dev/reference/beta.prime.md),
  and the exported
  [`hypergeometric1F1()`](http://merliseclyde.github.io/BAS/dev/reference/hypergeometric1F1.md),
  now use the tCCH integral (with r =

0.  rather than the Cephes 1F1 function. Cephes overflowed for Wald
    statistics Q above about 1000 to 1400, returning a finite but wrong
    value (so that the fallback to the Laplace approximation was not
    used): log marginal likelihoods were wrong by 100 to 49,000 and the
    shrinkage could be outside \[0, 1\]; in a logistic regression with n
    = 20,000 the inclusion probabilities of noise variables under
    `hyper.g(3)` were three times too large (0.113 rather than 0.036).
    It was also inaccurate for some parameters with small Q (errors up
    to 0.15 in the log marginal likelihood for
    [`hyper.g()`](http://merliseclyde.github.io/BAS/dev/reference/hyper.g.md)).
    For moderate Q a positive-term series for Kummer’s transformation is
    used (about 0.5 microseconds), and the scaled numerical integration
    otherwise, so that
    [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
    is not slower; both agree with
    [`integrate()`](https://rdrr.io/r/stats/integrate.html) to about
    1e-10. GitHub issue
    [\#116](https://github.com/merliseclyde/BAS/issues/116)

- [`beta.prime()`](http://merliseclyde.github.io/BAS/dev/reference/beta.prime.md)
  gave `NaN` log marginal likelihoods for models with p \>= n - 1.5, for
  which its prior is improper; these models now have zero posterior
  probability.

- [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  gave the error “REAL() can only be applied to a ‘numeric’, not a
  ‘integer’” for integer hyperparameters, such as
  `CCH(0.5, nrow(data))`; they are now converted to double.

- The tCCH integral used by
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  for the
  [`hyper.g.n()`](http://merliseclyde.github.io/BAS/dev/reference/hyper.g.n.md),
  [`intrinsic()`](http://merliseclyde.github.io/BAS/dev/reference/intrinsic.md)
  and
  [`tCCH()`](http://merliseclyde.github.io/BAS/dev/reference/tCCH.md)
  priors, and by
  [`trCCH()`](http://merliseclyde.github.io/BAS/dev/reference/trCCH.md),
  was computed without scaling and with an absolute tolerance of 1.2e-4,
  which was met by the first, inaccurate, estimate whenever the integral
  was small (large numbers of predictors or large Wald statistics), with
  errors in the log marginal likelihood of 0.01 to 55 and in the
  shrinkage of up to 0.003. It is now integrated over the logit of u =
  1/(1

- g), centred at the mode and scaled by the curvature, with a relative
  tolerance; this removes the endpoint singularities (such as (1 - v
  u)^(-1/2) for the intrinsic prior) and agrees with
  [`integrate()`](https://rdrr.io/r/stats/integrate.html) to about 1e-8
  over p up to 200 and Wald statistics up to 1e5. The last few values
  are cached, as the prior’s normalizing constant and the numerator of
  the marginal likelihood are needed again for the shrinkage, so that
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  is not slower. Inclusion probabilities can change slightly (for
  example by 0.006 with
  [`tCCH()`](http://merliseclyde.github.io/BAS/dev/reference/tCCH.md) in
  a logistic regression with n = 20,000). GitHub issue
  [\#116](https://github.com/merliseclyde/BAS/issues/116)

- `resizeVector()` in `src/resizeVectors.c`, used by the samplers to
  grow and shrink their output, did not set the new elements of a double
  vector to `NA` (the loop bounds were reversed), and did not protect
  the new names vector from garbage collection; new elements now have
  empty names, as for `length<-`, rather than `NA`. Neither bug affected
  results: the samplers write every new element before it is used, and
  their vectors have no names. An internal wrapper,
  `BAS:::.resize_vector()`, now lets the function be tested from R; the
  tests compare it with `length<-` for logical, integer, double,
  complex, character, list, raw and pairlist vectors.

- [`diagnostics()`](http://merliseclyde.github.io/BAS/dev/reference/diagnostics.md)
  gave the error “argument is of length zero” unless `method` was given
  explicitly in the call (for example with the default `method = "MCMC"`
  of
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)),
  and refused `method = "AMCMC"`, which also stores the MCMC estimates.
  It now checks for the MCMC estimates in the object.

- Tests now cover every reachable line of `R/bas_lm.R`, including
  missing data (results are the same as with
  [`na.omit()`](https://rdrr.io/r/stats/na.fail.html)), an unknown
  sampling method, `initprobs = "eplogp"` when p \>= n, and
  `initprobs = "uniform"`; lines that cannot be reached are marked
  `# nocov` with a note.

- [`update()`](http://merliseclyde.github.io/BAS/dev/reference/update.md)
  for
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  objects (tests now cover every prior, with and without weights):

  - `"ZS-full"` ignored the weights in the R2 of the full model, giving
    the wrong marginal likelihoods for weighted fits, and the sum of
    squares of the response was not weighted.
  - `newprior = "EB-global"` did not change `object$prior`.
  - The default `alpha` is now the same as in
    [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md):
    n for `"g-prior"`, `"BIC"` and `"ZS-full"`, 3 for the hyper-g
    priors, 2 for the EB priors and 1 for `"JZS"`. Previously `alpha`
    had to be given for the g-prior and the hyper-g priors, and was 0
    for the others.
  - An unknown `newprior` now gives an error listing the available
    priors, rather than “missing value where TRUE/FALSE needed”, and
    updating an object with non-finite log marginal likelihoods
    (e.g. BIC for a perfect fit) no longer gives an error from
    [`.C()`](https://rdrr.io/r/base/Foreign.html).

- Marginal likelihoods and shrinkage for the hyper-g priors in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  (GitHub issue
  [\#115](https://github.com/merliseclyde/BAS/issues/115)):

  - `"hyper-g"` set the log marginal likelihood to 0 for models with n -
    d \<= `alpha` residual degrees of freedom (d is the rank including
    the intercept), although the Gauss hypergeometric function is valid
    there; for `bodyfat[1:14, ]` this was wrong by up to 9.6 on the log
    scale. When the hypergeometric function overflows (e.g. n = 5000 and
    R2 \> 0.25) `"hyper-g"` now uses numerical integration rather than
    the Laplace approximation.
  - `"hyper-g-n"` gave shrinkage greater than 1 (up to several thousand)
    for models with n - d \<= 2, and for near-perfect fits (e.g. R2 =
    1 - 1e-10) set the log marginal likelihood to 0 with infinite
    shrinkage.
  - `"JZS"`, `"hyper-g"` and `"hyper-g-n"` now share one numerical
    integration over log(g), centred and scaled at the mode, which
    agrees with [`integrate()`](https://rdrr.io/r/stats/integrate.html)
    to about 1e-9 for n from 5 to 1e6 and R2 up to 1 - 1e-10, and is
    faster for `"JZS"`. Models with one residual degree of freedom are
    now integrated rather than given a Bayes factor of 1 under `"JZS"`.
  - Saturated models (rank n, when p \>= n) fit the data exactly and
    their likelihood does not depend on g, so their Bayes factor is 1
    and their shrinkage is now the prior mean of g/(1 + g) (2/alpha for
    `"hyper-g"`; by numerical integration for `"JZS"` and `"hyper-g-n"`)
    rather than 1 (or 2/(2 + alpha) for `"hyper-g-laplace"`).
  - Perfect fits with residual degrees of freedom (R2 = 1 with rank less
    than n) have infinite Bayes factors under these priors (this is how
    they resolve the information paradox), but were given a Bayes factor
    of 1. R2 is now capped at 1 - `.Machine$double.eps`, so that exact
    fits (for which 1 - R2 is rounding error) have very large Bayes
    factors and dominate the posterior, and
    [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
    and
    [`update()`](http://merliseclyde.github.io/BAS/dev/reference/update.md)
    give a warning, detecting exact fits with a tolerance for rounding
    error that scales with the mean of the response relative to its
    standard deviation. Values of R2 slightly greater than 1 from
    rounding error are set to 1 rather than giving `NA`.
  - The help page for
    [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
    has a new section, “Saturated models, perfect fits and p \> n”, on
    these cases, the rank restriction suggested by Liang et al (2008),
    which is not needed for the Bayes factors or shrinkage to be finite,
    and when truncated priors on the model space such as
    [`tr.beta.binomial()`](http://merliseclyde.github.io/BAS/dev/reference/tr.beta.binomial.md)
    are useful.
  - A regression test reproduces the marginal inclusion probabilities
    for the US crime data in Table 2 of Liang et al

  2008. to within 0.01 (the paper reports two decimal places).

  - The help page for
    [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
    now gives the hyper-g prior as g/(1 + g) ~ Beta(1, alpha/2 - 1)
    (Liang et al, 2008), as implemented, rather than Beta(1, alpha/2).

- The numerical integration for `prior = "JZS"` is rewritten (GitHub
  issue [\#114](https://github.com/merliseclyde/BAS/issues/114)). The
  posterior mean of the shrinkage factor g/(1 + g) was integrated over g
  without rescaling, so that for large n it overflowed and was set to 1
  (e.g. for n = 20000), it was `NaN` for some models when n \< p, and
  for saturated models it was not 1. The log marginal likelihood and the
  shrinkage are now obtained together by integrating over log(g), scaled
  at the mode, which also makes `"JZS"` faster (up to about twice as
  fast; it is still about 10 times slower than the `"ZS-null"`
  approximation).

- `update(object, newprior = "JZS")` without `alpha` used `alpha = 0`
  rather than the default `alpha = 1` used by
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md),
  giving marginal likelihoods of `-Inf`.
  [`update()`](http://merliseclyde.github.io/BAS/dev/reference/update.md)
  also returned `probne0` as a one-column matrix rather than a vector as
  in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md).
  GitHub issue [\#114](https://github.com/merliseclyde/BAS/issues/114)

- The `lifecycle` badge for the deprecated `bestmodel` argument now
  renders in the help pages for
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md).

- [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  with `family = Gamma(link = "log")` used the Poisson information
  `weights * mu` for the linear predictor instead of the Gamma
  information `weights / dispersion`, and its log-likelihood used
  `1/(mu * dispersion)` as the scale of the Gamma distribution instead
  of `mu * dispersion` (the third argument of
  [`dgamma()`](https://rdrr.io/r/stats/GammaDist.html) in R’s C API is
  the scale). Both enter the marginal likelihoods, so posterior
  probabilities for Gamma models were incorrect; the coefficients and
  standard errors were not affected. The dispersion is estimated by
  `deviance / sum(weights)`, as in the `aic` function of
  [`Gamma()`](https://rdrr.io/r/stats/family.html). GitHub issue
  [\#113](https://github.com/merliseclyde/BAS/issues/113)

- In
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  the null model, used for `R2` and for `loglik_null` (used by
  [`testBF.prior()`](http://merliseclyde.github.io/BAS/dev/reference/testBF.prior.md)),
  is now fit with the prior weights. Previously the weights were
  omitted, so that `R2` compared a weighted deviance with an unweighted
  null deviance. `loglik_null` is now the log-likelihood of the null
  model on the same scale as the log-likelihoods of the other models;
  previously it was `-0.5` times the null deviance, which is the
  log-likelihood only for a binary response, so that
  [`testBF.prior()`](http://merliseclyde.github.io/BAS/dev/reference/testBF.prior.md)
  was incorrect for Poisson responses and binomial responses with more
  than one trial. The null model also no longer evaluates `family` from
  the call, which failed when `family` was a variable inside a function.
  GitHub issue [\#112](https://github.com/merliseclyde/BAS/issues/112)

- Observations with zero weight are now dropped for fitting in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md),
  so that the residual degrees of freedom and the sample size used by
  priors that depend on n (e.g. BIC, `g = n`,
  [`robust()`](http://merliseclyde.github.io/BAS/dev/reference/robust.md)
  and
  [`hyper.g.n()`](http://merliseclyde.github.io/BAS/dev/reference/hyper.g.n.md))
  count only the observations with positive weights, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html). Previously they were
  counted, giving standard errors, marginal likelihoods and posterior
  probabilities that differed from fitting only the observations with
  positive weights. All observations are still kept in the object, so
  fitted values are available for every observation. Negative or missing
  weights are now an error. GitHub issue
  [\#111](https://github.com/merliseclyde/BAS/issues/111)

- [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  with `importance.sampling = TRUE` dropped models for methods other
  than `"AMCMC"`, as models with a sampling probability of zero were
  removed after sampling: `method = "BAS"` dropped the initial model
  (one model fewer than requested, and none with `n.models = 1`) and
  `method = "MCMC"` dropped every model. Importance sampling is only
  implemented for `method = "AMCMC"`, so for other methods
  `importance.sampling = TRUE` is now ignored with a warning and the
  results are the same as without it. GitHub issue
  [\#110](https://github.com/merliseclyde/BAS/issues/110)

- [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
  with `estimator = "BPM"` now returns the coefficients of the best
  predictive model instead of an error. GitHub issue
  [\#49](https://github.com/merliseclyde/BAS/issues/49)

- [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
  and
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  with `estimator = "MPM"` now refit the median probability model with
  [`extract_model()`](http://merliseclyde.github.io/BAS/dev/reference/extract_model.md),
  using all of the arguments of the original call. Previously the model
  was refit with
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  using only some of them, so that
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  failed for
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  objects,
  [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
  returned results from a linear model for
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  objects, and results ignored the value of `alpha` for the g-prior and
  arguments such as `include.always`. When the median probability model
  was the null model,
  [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
  returned the coefficients of the highest probability model. GitHub
  issue [\#49](https://github.com/merliseclyde/BAS/issues/49)

- [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  and
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  with `method = "MCMC"` (and
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  with `method = "AMCMC"`) failed with `n.models = 1` and `bestmodel`,
  used to fit a single model, with errors such as
  `attempt to set index 1/1 in SET_VECTOR_ELT`. The growable samplers
  wrote past the end of their output when `n.models` was small, as the
  initial size did not leave room beyond `bestmodel` and
  `(int) (expand * n.models)` did not increase small sizes
  (e.g. `1.05 * 2`). The samplers with `GROW = FALSE` stopped before any
  iterations, giving `NaN` for the MCMC estimates of the inclusion
  probabilities. A single model (`n.models = 1`) is now fit with
  `method = "BAS"` for `method = "MCMC"`, `"MCMC+BAS"` and `"AMCMC"`, as
  repeated MCMC sampling at one model adds no information, and
  `object$call$method` is set to `"BAS"`. The growable samplers now
  always have room for new models, so results for other values of
  `n.models` are unchanged. GitHub issue
  [\#107](https://github.com/merliseclyde/BAS/issues/107) reported by
  [@vandenman](https://github.com/vandenman); added the example as a
  unit test in `test-single-model.R`.

- The default `expand` in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  is now 1.25, as documented and as in
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  (previously 1.05), so that the output of the MCMC samplers grows in
  fewer steps. Each expansion is also capped at the number of unique
  models that can still be added in the remaining iterations, so the
  output is not expanded past what can be used.

## BAS 2.1.0

CRAN release: 2026-11-23

### Bug Fixes

- [`predict.bas()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  and
  [`predict.basglm()`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md)
  with `se.fit = TRUE` did not account for weights in the covariance
  matrix of the coefficients, so that `se.fit`, `se.pred`, `se.bma.fit`,
  `se.bma.pred` and intervals from
  [`confint()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md)
  were incorrect in weighted regression and in GLMs. The standard errors
  now use `(X^T W X)^{-1}` where `W` contains the prior weights for
  linear models and the prior weights times the IRLS weights at the MLE
  for GLMs, the residual variance uses the weighted total sum of
  squares, and the intercept variance uses `1/sum(W)` rather than `1/n`.
  Added unit tests in `test-weights-se.R` that compare to
  [`lm()`](https://rdrr.io/r/stats/lm.html),
  [`glm()`](https://rdrr.io/r/stats/glm.html),
  [`predict.lm()`](https://rdrr.io/r/stats/predict.lm.html) and
  [`predict.glm()`](https://rdrr.io/r/stats/predict.glm.html). GitHub
  issue [\#52](https://github.com/merliseclyde/BAS/issues/52)

- [`predict.basglm()`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md)
  with `se.fit = TRUE` and `estimator = "BMA"` failed with the error
  `'data' must be of a vector type, was 'NULL'`. GitHub issue
  [\#95](https://github.com/merliseclyde/BAS/issues/95) reported by
  [@vandenman](https://github.com/vandenman); added the example as a
  unit test in `test-predict.R`.

- [`predict.bas()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  with `se.fit = TRUE` and `estimator = "BMA"` failed with the error
  `'a' must be square` if any of the models were not full rank, as when
  `n < p` with `method = "BAS"` or `method = "deterministic"`. Standard
  errors of fitted values now use a pivoted Cholesky decomposition of
  `X^T W X` (as in the `C` code used for fitting) and drop aliased
  columns. GitHub issue
  [\#70](https://github.com/merliseclyde/BAS/issues/70) reported by
  [@petersen-f](https://github.com/petersen-f); added the example as a
  unit test in `test-predict.R`.

- [`confint()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md)
  for predictions from
  [`predict.basglm()`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md)
  with `type = "response"` mixed means on the scale of the linear
  predictor with standard errors on the response scale. Intervals are
  now constructed on the scale of the linear predictor and transformed
  with the inverse link function, so that intervals for probabilities
  are in (0, 1).

- [`predict.basglm()`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md)
  with `se.fit = TRUE` no longer fails for `estimator = "HPM"`, `"MPM"`
  or `"BPM"`, and standard errors with `type = "response"` are now
  computed with the derivative of the inverse link evaluated at the
  linear predictor (and for `estimator = "BMA"` for `se.bma.fit` and
  `se.bma.pred` as well).

- [`predict.bas()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  and
  [`coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)
  with `estimator = "MPM"` failed if `weights` was a variable in `data`.

- [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  now returns the `weights` and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  the `offset` used in fitting.

## BAS 2.0.2

CRAN release: 2025-12-23

### Bug Fixes

- minor patch to address rchk warnings about unprotected variables when
  calling allocating functions. Added `PROTECT samplemarg` in
  `model_probabilities.c`

## BAS 2.0.1

### Bug Fixes

- minor patch to initialize variables flagged using `valgrind`

## BAS 2.0.0

CRAN release: 2025-12-16

### Features

- in function
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and
  [`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
  replace use of non-API call to `SETLENGTH` for MCMC sampling with new
  C function `resizeVectors` to truncate when overallocated (closes
  issue [\#82](https://github.com/merliseclyde/BAS/issues/82)). This
  should reduce memory allocation for large problems when `n.models` was
  much larger than needed, as the longer vectors are available for
  garbage collection, although there may be a slight increase in memory
  usage while copying the to the new vector. This uses the `C` function
  `resizeVectors` based on the `R` internal function `xlenghtgets`, but
  uses `memcpy` to copy the data to the new vector for efficiency in the
  case of real and integer SEXP vectors.

- in
  [`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  and `bas.glm`, added logical option `GROW"` for
  `method = "MCMC", to allow output vectors to grow as needed (closes issue `[`#91`](https://github.com/merliseclyde/BAS/issues/91)`) rather than over-allocating based on`n.models`and truncating. This should reduce memory usage when the number of unique models visited is much smaller than the default for`n.models`. Additional options`expand`and`n.models.init`control the growth rate and initial size of the output vectors. By default,`GROW
  = TRUE`,`expand = 1.25`and`n.models.init = 2500\`. See documentation
  for more details.

- in `bas.lm` and `bas.glm`, MCMC sampling now stops after
  `MCMC.iterations`, even if `n.models` is reached, improving estimation
  based on MCMC frequencies.

### Bug Fixes

- `R2` is calculated correctly in models where the number of columns in
  the design matrix was greater than `n`, but the model was full rank.
  Closes issue [\#96](https://github.com/merliseclyde/BAS/issues/96)
  reported by A. Womack.

- Fixes issues [\#97](https://github.com/merliseclyde/BAS/issues/97)
  reported by A. Womack where the truncated Poisson and truncated power
  prior probabilities did not account for the number of models of a
  given size.

## BAS 1.7.5

CRAN release: 2024-11-28

### Features

Version 1.7.5 of the `BAS` package adds an internal function to count
the number of models that satisfy “hereditary” constraints. This is used
in the `force.heredity` option in `bas.lm` to reduce the number of
models considered in the sampling process and should reduce the memory
requirements and speed up the sampling process. This currently works
only for factors included in the model formula, but not with factors
always included in the model orwith other hereditaty constraints such as
with polynomials. (the`force.heredity` option does work with these other
constraints). This is a first step in reducing the number of models
aallocated in the sampling process. Future updates will include other
hereditary constraints.

- added hexagon sticker

- add copyright to source files to satisfy OpenSSF Best Practice

### Bug Fixes

- fixed (issue [\#89](https://github.com/merliseclyde/BAS/issues/89))
  reported as Error on CRAN Check page for compiling BAS under R-devel
  with clang19. Removed legacy definitions of `MACHEPS` and `MAXNUM`
  from Cephes and replaced with `DLB_EPSILON` and `DBL_MAX` in `R`.
  Files in `src/` `mconf.h` and `const.c` are no longer used and will be
  removed from in the future.

- fixed (issue [\#87](https://github.com/merliseclyde/BAS/issues/87))
  prior inclusion probabilities using a Bernoulli prior other than 0.5
  were incorrect if `include.always` was used to include some variables
  always.  
  Added unit test in `test-priorprobs.R`

## BAS 1.7.3

CRAN release: 2024-09-17

- reverted back to code using `SETLENGTH` (issue
  [\#82](https://github.com/merliseclyde/BAS/issues/82)) to address
  stack imbalance issues seen in interactive checks and not flagged in
  `R CMD check`.

## BAS 1.7.2

CRAN release: 2024-09-16

- added `method="AMCMC"` for `bas.lm` to use adaptive independent
  Metropolis Hastings for sampling models. With option
  `importance.sampling = TRUE` the adaptive independent proposal and be
  used for importance sampling with improved estimation of model
  probabilities and inclusion probabilities based on the
  Horivitz-Thompsom / Hajek estimator.

- added unit tests for link functions implemented in `family.c`

- fixed (issue [\#81](https://github.com/merliseclyde/BAS/issues/81))
  Removed legacy definitions of ‘PI’ and ‘Free’ and replaced with‘M_PI’
  and ‘R_Free’ to comply with ‘STRICT_R_HEADERS’ prevent package removal
  on 9/23/2024

- fixed (issue [\#82](https://github.com/merliseclyde/BAS/issues/82))
  avoid SETLENGTH as non-API function when truncating vectors

## BAS 1.7.1

CRAN release: 2023-12-06

### Minor Improvements and Fixes

- Initialized vector `se` via `memset` and `disp = 1.0` in `fit_glm.c`
  (issue [\#72](https://github.com/merliseclyde/BAS/issues/72))

- Initialized variables in `hyp1f1.c` from `testthat` (issue
  [\#75](https://github.com/merliseclyde/BAS/issues/75))

- Removed models that have zero prior probability in `bas.lm` and
  `bas.glm` (issue
  [\#74](https://github.com/merliseclyde/BAS/issues/74))

- Fixed error in `bayesglm.fit` to check arguments `x` or `y` for
  correct type before calling C and added unit test (issue
  [\#67](https://github.com/merliseclyde/BAS/issues/67))

## BAS 1.6.6

CRAN release: 2023-11-28

### New Features

- Added support for `Gamma` regression for `bas.glm`, with unit tests
  and example (Code contributed by
  [@betsyberrson](https://github.com/betsyberrson))

- added error if supplied initial model for the `bas.lm` sampling
  methods “MCMC” and “MCMC+BAS” had prior probability zero.

- fixed printing problems as identified via
  [checks](https://cran.r-project.org/web/checks/check_results_BAS.html)

- fixed indexing error for `bas.lm` and `method = "MCMC+BAS"` as
  `bas.lm` using `method = "MCMC+BAS"` crashed with a segmentation fault
  if `bestmodel` is not NULL or the null model. GitHub issue
  [\#69](https://github.com/merliseclyde/BAS/issues/69)

- fixed error in `predict.bas` with `se.fit=TRUE` if there is only one
  predictor. GitHub issue
  [\#68](https://github.com/merliseclyde/BAS/issues/68) reported by
  [@AleCarminati](https://github.com/AleCarminati) added unit test to
  `test-predict.R`

- Fixed error in `coef` for `bas.glm` objects when using a `betaprior`
  of class IC, including AIC and BIC Github issue
  [\#65](https://github.com/merliseclyde/BAS/issues/65)

- Fixed error when using `Jeffreys` prior in `bas.glm` with the
  `include.always` option and added unit test in `test-bas-glm.R`.  
  Github issue [\#61](https://github.com/merliseclyde/BAS/issues/61)

- Fixed error for extracting coefficients from the median probability
  model when a formula is passed as an object rather than a literal, and
  added a unit test to `test-coefficients.R` Github issues
  [\#39](https://github.com/merliseclyde/BAS/issues/39) and
  [\#56](https://github.com/merliseclyde/BAS/issues/56)

## BAS 1.6.4

CRAN release: 2022-11-02

### Changes

- skipped test on CRAN that fails to show a warning in the non full rank
  case when `pivot=FALSE` for `bas.lm` as default uses pivoting and
  documentation indicates that `pivot=FALSE` should only be used in the
  full rank case so that users should not encounter this issue in
  practice. Users will continue to see a warning of NA’s are returned,
  but should be aware that not all platforms may produce a warning (such
  as M1mac). Github issue
  [\#62](https://github.com/merliseclyde/BAS/issues/62)

## BAS 1.6.3

CRAN release: 2022-10-19

### Changes

- Added checks and unit-tests to see if modelprior is of class ‘prior’
  resolving Github Issue
  [\#57](https://github.com/merliseclyde/BAS/issues/57)

- Removed `polevl.c`, `psi.c` and `gamma.c` from Cephes as no longer
  used after switching to `R`’s internal functions

## BAS 1.6.2

CRAN release: 2022-04-26

- replaced deprecated `DOUBLE_EPS` with `DBL_EPSILON` for R 4.2.0
  release (in two places) so restore on CRAN

## BAS 1.6.1

### Changes

- replaced deprecated `DOUBLE_EPS` with `DBL_EPSILON` for R 4.2.0
  release

- fixed warnings from CRAN checks for under R devel (use of \| and `if`
  with `class`)

- added a function `trCCH` that uses integration to compute the
  normalizing constant in the Truncated Compound Confluent
  Hypergeometric distribution that provides the correct normalizing
  constant for Gordy (1998) and is more stable for large values compared
  to the current `phi1` function. This is now used in the `TCCH` prior
  for `bas.glm`.

- Rewrote `phi1` function to use direct numerical integration
  (`phi1_int`) when Wald statistic is large so that marginal likelihoods
  are not NA as suggested by Daniel Heeman and Alexander Ly (see below).
  This should improve stability of estimates of Bayes Factors and model
  probabilities from `bas.glm` that used the `HyperTwo` function,
  including coefficient priors for
  [`hyper.g.n()`](http://merliseclyde.github.io/BAS/dev/reference/hyper.g.n.md),
  [`robust()`](http://merliseclyde.github.io/BAS/dev/reference/robust.md),
  and
  [`intrinsic()`](http://merliseclyde.github.io/BAS/dev/reference/intrinsic.md).
  Added additional unit tests.

- Added `thin` as an option for `bas.glm`

- added unit tests and examples to show the connections between the
  special functions `trCCH`, `phi1`, `1F1` and `2F1`

### Bug Fixes

- added internal function for `phi1_int` when the original `HyperTwo`
  function returns NA
  [Issue](https://github.com/merliseclyde/BAS/issues/55)
  [\#55](https://github.com/merliseclyde/BAS/issues/55) See more details
  above.

- corrected the shrinkage estimate under the `CCH` prior that did not
  include terms involving the `beta` function.

## BAS 1.6.0

CRAN release: 2021-11-12

### Changes

- update FORTRAN code to be compliant with `USE_FC_LEN_T` for character
  strings

### Bug Fixes

- fixed warning in src code for `log_laplace_F21` which had an
  uninitialized variable leading to NaN being returned from `R` function
  `hypergeometric2F1`

## BAS 1.5.5

CRAN release: 2020-01-24

### Changes

- Fixed WARNING under fedora-clang-devel. Added climate.dat file to
  package for building vignette so that package does not violate CRAN’s
  policy for accessing internet resources and is more permanent if file
  location/url changes locally.

- Fixed testthat errors under Solaris. Default settings for
  `force.heredity` is set back to FALSE in `bas.lm` and `bas.glm` so
  that methods work on all platforms. For Solaris, users who wish to
  impose the `force.heredity` constraint may use the post-processing
  function.

## BAS 1.5.4

CRAN release: 2020-01-19

### Features

- Modified prior probabilities to adjust for the number of variables
  always included when using include.always. [Pull
  request](https://github.com/merliseclyde/BAS/pull/41)
  [\#41](https://github.com/merliseclyde/BAS/issues/41) by Don van de
  Bergh. [Issue](https://github.com/merliseclyde/BAS/issues/40)
  [\#40](https://github.com/merliseclyde/BAS/issues/40)

### Bug Fixes

- Fixed valgrind error in src/ZS_approx_null_np.c for invalid write
  noted in CRAN checks

- fixed function declaration type-mismatch and argument errors
  identified by LTO noted in CRAN checks

- Added `contrast=NULL` argument to `bas.lm` and `bas.glm` so that
  non-NULL contrasts do not trigger warning in `model.matrix` as of R
  3.6.0. [Bug](https://github.com/merliseclyde/BAS/issues/44)
  [\#44](https://github.com/merliseclyde/BAS/issues/44)

- Added check for sample size equal to zero due to subsetting or missing
  data [Bug](https://github.com/merliseclyde/BAS/issues/37)
  [\#37](https://github.com/merliseclyde/BAS/issues/37)

### Other

- Put ORCID in quotes in author list (per R-dev changes)

## BAS 1.5.3

CRAN release: 2018-10-30

### Bug Fixes

Fixed errors identified on cran checks
<https://cran.r-project.org/web/checks/check_results_BAS.html>

- initialize R2_m = 0.0 in lm_mcmcbas.c (lead to NA’s with clang on
  debian and fedora )

- switch to default of `pivot = TRUE` in `bas.lm`, adding `tol` as an
  argument to control tolerance in `cholregpovot` for improved stability
  across platforms with singular or nearly singular designs.

- valgrind messages: Conditional jump or move depends on uninitialized
  value(s). Initialize vectors allocated via R_alloc in
  lm_deterministic.c and glm_deterministic.c.

## BAS 1.5.2

CRAN release: 2018-10-25

### Features

- Included an option `pivot=TRUE` in `bas.lm` to fit the models using a
  pivoted Cholesky decomposition to allow models that are
  rank-deficient.
  [Enhancement](https://github.com/merliseclyde/BAS/issues/24)
  [\#24](https://github.com/merliseclyde/BAS/issues/24) and
  [Bug](https://github.com/merliseclyde/BAS/issues/21)
  [\#21](https://github.com/merliseclyde/BAS/issues/21). Currently
  coefficients that are not-estimable are set to zero so that `predict`
  and other methods will work as before. The vector `rank` is added to
  the output (see documentation for `bas.lm`) and the degrees of freedom
  methods that assume a uniform prior for obtaining estimates (AIC and
  BIC) are adjusted to use `rank` rather than `size`.

- Added option `force.heredity=TRUE`to force lower order terms to be
  included if higher order terms are present (hierarchical constraint)
  for `method='MCMC'` and `method='BAS'` with `bas.lm` and `bas.glm`.
  Updated Vignette to illustrate.
  [enhancement](https://github.com/merliseclyde/BAS/issues/19)
  [\#19](https://github.com/merliseclyde/BAS/issues/19). Checks to see
  if *parents* are included using `include.always` pass
  [issue](https://github.com/merliseclyde/BAS/issues/26)
  [\#26](https://github.com/merliseclyde/BAS/issues/26).

- Added option `drop.always.included` to `image.bas` so that variables
  that are always included may be excluded from the image. By default
  all are shown
  [enhancement](https://github.com/merliseclyde/BAS/issues/23)
  [\#23](https://github.com/merliseclyde/BAS/issues/23)

- Added option `drop.always.included` and `subset` to `plot.bas` so that
  variables that are always included may be excluded from the plot
  showing the marginal posterior inclusion probabilities (`which=4`). By
  default all are shown
  [enhancement](https://github.com/merliseclyde/BAS/issues/23)
  [\#23](https://github.com/merliseclyde/BAS/issues/23)

- update `fitted.bas` to use predict so that code covers both GLM and LM
  cases with `type='link'` or `type='response'`

- Updates to package for [CII Best Practices
  Badge](https://bestpractices.coreinfrastructure.org/projects/2055)
  certification

- Added [Code Coverage](https://app.codecov.io/gh/merliseclyde/BAS)
  support and more extensive tests using `test_that`.

### Bugs

- fixed [issue](https://github.com/merliseclyde/BAS/issues/36)
  [\#36](https://github.com/merliseclyde/BAS/issues/36) Errors in prior
  = “ZS-null” when R2 is not finite or out of range due to model being
  not full rank. Change in `gexpectations` function in file `bayesreg.c`

- fixed [issue](https://github.com/merliseclyde/BAS/issues/35)
  [\#35](https://github.com/merliseclyde/BAS/issues/35) for
  `method="MCMC+BAS"` in `bas.glm` in `glm_mcmcbas.c` when no values are
  provided for `MCMC.iterations` or `n.models` and defaults are used.
  Added unit test in `test-bas-glm.R`

- fixed [issue](https://github.com/merliseclyde/BAS/issues/34)
  [\#34](https://github.com/merliseclyde/BAS/issues/34) for `bas.glm`
  where variables in `include.always` had marginal inclusion
  probabilities that were incorrect. Added unit test in `test-bas-glm.R`

- fixed [issue](https://github.com/merliseclyde/BAS/issues/33)
  [\#33](https://github.com/merliseclyde/BAS/issues/33) for Jeffreys
  prior where marginal inclusion probabilities were not renormalized
  after dropping intercept model

- fixed [issue](https://github.com/merliseclyde/BAS/issues/32)
  [\#32](https://github.com/merliseclyde/BAS/issues/32) to allow
  vectorization for `phi1` function in R/cch.R and added unit test to
  “tests/testthat/test-special-functions.R”

- fixed [issue](https://github.com/merliseclyde/BAS/issues/30)
  [\#31](https://github.com/merliseclyde/BAS/issues/31) to coerce `g` to
  be a REAL for `g.prior` prior and `IC.prior` in `bas.glm`; added
  unit-test “tests/testthat/test-bas-glm.R”

- fixed [issue](https://github.com/merliseclyde/BAS/issues/30)
  [\#30](https://github.com/merliseclyde/BAS/issues/30) added n as
  hyper-parameter if NULL and coerced to be a REAL for `intrinsic` prior
  in `bas.glm`; added unit-test

- fixed [issue](https://github.com/merliseclyde/BAS/issues/29)
  [\#29](https://github.com/merliseclyde/BAS/issues/29) added n as
  hyper-parameter if NULL and coerced to be a REAL for `beta.prime`
  prior in `bas.glm`; added unit-test

- fixed [issue](https://github.com/merliseclyde/BAS/issues/28)
  [\#28](https://github.com/merliseclyde/BAS/issues/28) fixed length of
  MCMC estimates of marginal inclusion probabilities; added unit-test

- fixed [issue](https://github.com/merliseclyde/BAS/issues/27)
  [\#27](https://github.com/merliseclyde/BAS/issues/27) where expected
  shrinkage with the JZS prior was greater than 1. Added unit test.

- fixed output `include.always` to include the intercept
  [issue](https://github.com/merliseclyde/BAS/issues/26)
  [\#26](https://github.com/merliseclyde/BAS/issues/26) always so that
  `drop.always.included = TRUE` drops the intercept and any other
  variables that are forced in. `include.always` and
  `force.heredity=TRUE` can now be used together with `method="BAS"`.

- added warning if marginal likelihoods/posterior probabilities are NA
  with default model fitting method with suggestion that models be rerun
  with `pivot = TRUE`. This uses a modified Cholesky decomposition with
  pivoting so that if the model is rank deficient or nearly singular the
  dimensionality is reduced.
  [Bug](https://github.com/merliseclyde/BAS/issues/21)
  [\#21](https://github.com/merliseclyde/BAS/issues/21).

- corrected count for first model with `method='MCMC'` which lead to
  potential model with 0 probability and errors in `image`.

- coerced predicted values to be a vector under BMA (was a matrix)

- fixed `size` with using `method=deterministic` in `bas.glm` (was not
  updated)

- fixed problem in `confint` with `horizontal=TRUE` when intervals are
  point mass at zero.

### Other

- suppress `warning` when sampling probabilities are 1 or 0 and the
  number of models is decremented  
  [Issue](https://github.com/merliseclyde/BAS/issues/25)
  [\#25](https://github.com/merliseclyde/BAS/issues/25)

- changed `force.heredity.bas` to re-normalize the prior probabilities
  rather than to use a new prior probability based on heredity
  constraints. For future, add new priors for models based on heredity.
  See comment on [issue](https://github.com/merliseclyde/BAS/issues/26)
  [\#26](https://github.com/merliseclyde/BAS/issues/26).

- Changed License to GPL 3.0

## BAS 1.5.1 June 6, 2018

CRAN release: 2018-06-07

### Features

- added S3 method `variable.names` to extract variable names in the
  highest probability model, median probability model, and best
  probability model for objects created by `predict`.

### Bugs

- Fixed incorrect documentation in `predict.basglm` which had that
  `type = "link"` was the default for prediction
  [issue](https://github.com/merliseclyde/BAS/issues/18)
  [\#18](https://github.com/merliseclyde/BAS/issues/18)

## BAS 1.5.0 May 2, 2018

CRAN release: 2018-05-03

### Features

- add na.action for handling NA’s for predict methods
  [issue](https://github.com/merliseclyde/BAS/issues/10)
  [\#10](https://github.com/merliseclyde/BAS/issues/10)

- added `include.always` as new argument to `bas.lm`. This allows a
  formula to specify which terms should always be included in all
  models. By default the intercept is always included.

- added a section to the vignette to illustrate weighted regression and
  the `force.heredity.bas` function to group levels of a factor so that
  they enter or leave the model together.

### Bugs

- fixed problem if there is only one model for `image` function;  
  github [issue](https://github.com/merliseclyde/BAS/issues/11)
  [\#11](https://github.com/merliseclyde/BAS/issues/11)

- fixed error in `bas.lm` with non-equal weights where R2 was incorrect.
  [issue](https://github.com/merliseclyde/BAS/issues/17)
  [\#17](https://github.com/merliseclyde/BAS/issues/17) \## Deprecated

- deprecate the `predict` argument in `predict.bas`, `predict.basglm`
  and internal functions as it is not utilized

## BAS 1.4.9 March 24, 2018

CRAN release: 2018-03-25

### Bugs

- fixed bug in `confint.coef.bas` when parm is a character string
- added parentheses in betafamily.c line 382 as indicated in CRAN check
  for R devel

### Features

- added option to determine k for `Bayes.outlier` if prior probability
  of no outliers is provided

## BAS 1.4.8 March 10, 2018

CRAN release: 2018-03-12

### Bugs

- fixed issue with scoping in eval of data in `predict.bas` if dataname
  is defined in local env.

- fixed issue 10 in github (predict for estimator=‘BPM’ failed if there
  were NA’s in the X data. Delete NA’s before finding the closest model.

- fixed bug in ‘JZS’ prior - merged pull request
  [\#12](https://github.com/merliseclyde/BAS/issues/12) from
  vandenman/master

- fixed bug in bas.glm when default betaprior (CCH) is used and inputs
  were INTEGER instead of REAL

- removed warning with use of ‘ZS-null’ for backwards compatibility

### Features added

- updated print.bas to reflect changes in print.lm

- Added Bayes.outlier function to calculate posterior probabilities of
  outliers using the method from Chaloner & Brant for linear models.

## BAS 1.4.7 October 22, 2017

CRAN release: 2017-10-22

### Updates

- Added new method for `bas.lm` to obtain marginal likelihoods with the
  Zellner-Siow Priors for “prior= ‘JZS’ using QUADPATH routines for
  numerical integration. The optional hyper parameter alpha may now be
  used to adjust the scaling of the ZS prior where g ~ G(1/2,
  alpha\*n/2) as in the `BayesFactor` package of Morey, with a default
  of alpha=1 corresponding to the ZS prior used in Liang et al (2008).
  This also uses more stable evaluations of log(1 + x) to prevent
  underflow/overflow.

- Priors `ZS-full` for bas.lm is planned to be deprecated.

- replaced math functions to use portable C code from Rmath and
  consolidated header files

## BAS 1.4.6 May 24, 2017

CRAN release: 2017-05-26

### Updates

- Added force.heredity.interaction function to allow higher order
  interactions to be included only if their “parents” or lower order
  interactions or main effects were included. Currently tested with two
  way interactions. This is implemented post-sampling; future updates
  will add this at the sampling stage which will reduce memory usage and
  sampling times by reducing the number of models under consideration.

### Bugs

- Fixed unprotected ANS in C code in glm_sampleworep.c and sampleworep.c
  after call to PutRNGstate and possible stack imbalance in glm_mcmc.

- Fixed problem with predict for estimator=BPM when newdata was one row

## BAS 1.4.5 March 28, 2017

CRAN release: 2017-03-31

### Bugs

- Fixed non-conformable error with `predict` when new data was from a
  dataframe with one row.

- Fixed problem with missing weights for prediction using the median
  probability model with no new data.

## BAS 1.4.4 March 14, 2017

CRAN release: 2017-03-14

### Updates

- Extract coefficient summaries, credible intervals and plots for the
  `HPM` and `MPM` in addition to the default `BMA` by adding a new
  `estimator` argument to the `coef` function. The new `n.models`
  argument to `coef` provides summaries based on the top `n.models`
  highest probability models to reduce computation time. ‘n.models = 1’
  is equivalent to the highest probability model.

- use of newdata that is a vector is now deprecated for predict.bas;
  newdata must be a dataframe or missing, in which case fitted values
  based on the dataframe used in fitting is used

- factor levels are handled as in `lm` or `glm` for prediction when
  there may be only level of a factor in the newdata

### Bugs

- fixed issue for prediction when newdata has just one row

- fixed missing id in plot.bas for which=3

## BAS 1.4.3 February 18, 2017

CRAN release: 2017-02-21

### Updates

- Register symbols for foreign function calls
- bin2int is now deprecated
- fixed default MCMC.iteration in `bas.lm` to agree with documentation
- updated vignette to include more examples, outlier detection, and
  finding the best predictive probability model
- set a flag for MCMC sampling `renormalize` that selects whether the
  Monte Carlo frequencies are used to estimate posterior model and
  marginal inclusion probabilities (default `renormalize = FALSE`) or
  that marginal likelihoods time prior probabilities that are
  renormalized to sum to 1 are used. (the latter is the only option for
  the other methods); new slots for probne0.MCMC, probne0.RN,
  postprobs.RN and postprobs.MCMC.

### Bug fixes

- fixed problem with prior.bic, robust, and hyper.g.n where default had
  missing n that was not set in hyperparameters
- fixed error in predict and plot for GLMs when family is provided as a
  function

## BAS 1.4.2 October 12, 2016

CRAN release: 2016-10-13

### Updates

- added df to the object returned by bas.glm to simplify `coefficients`
  function.

### Bug Fixes

- corrected expected value of shrinkage for intrinsic, hyper-g/n and
  TCCH priors for glms

## BAS 1.4.1 September 17, 2016

CRAN release: 2016-09-20

### Bug Fixes

- the modification in 1.4.0 to automatically handle NA’s led to errors
  if the response was transformed as part of the formula; this is fixed

### Features

- added subset argument to `bas.lm` and `bas.glm`

## BAS 1.4.0 August 25, 2016

CRAN release: 2016-08-27

### New features

- added `na.action` for `bas.lm` and `bas.glm` to omit missing data.
- new function to plot credible intervals created by `confint.pred.bas`
  or `confint.coef.bas`. See the help files for an example or the
  vignette.
- added `se.fit` option in `predict.basglm`.
- Added `testBF` as a `betaprior` option for `bas.glm` to implement
  Bayes Factors based on the likelihood ratio statistic’s distribution
  for GLMs.
- DOI for this version is <http://dx.doi.org/10.5281/zenodo.60948>

## BAS 1.3.0 July 15, 2016

CRAN release: 2016-07-16

### New Features

A vignette has been added at long last! This illustrates several of the
new features in `BAS` such as

- new functions for computing credible intervals for fitted and
  predicted values
  [`confint.pred.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.pred.md)
- new function for adding credible intervals for coefficients
  [`confint.coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md)
- added posterior standard deviations for fitted values and predicted
  values in
  [`predict.bas()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)

### Deprecation

- deprecated use of `type` to specify estimator in fitted.bas and
  replaced with `estimator` so that
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)
  and
  [`fitted()`](http://merliseclyde.github.io/BAS/dev/reference/fitted.md)
  are compatible with other S3 methods.
- updated functions to be of class `bas` to avoid NAMESPACE conflicts
  with other libraries

## BAS 1.2.2 June 29, 2016

CRAN release: 2016-07-01

### New Features

- added option to find “Best Predictive Model” or “BPM” for `fitted.bas`
  or `predict.bas`
- added local Empirical Bayes prior and fixed g-prior for `bas.glm`
- added `diagnostic()` function for checking convergence of `bas`
  objects created with `method = "MCMC"`”
- added truncated power prior as in Yang, Wainwright & Jordan (2016)

### Minor Changes

- bug fix in `plot.bas` that appears with Sweave
- bug fix in `coef.bma` when there is just one predictor

## BAS 1.2.1 April 16, 2016

CRAN release: 2016-04-16

- bug fix for method=“MCMC” with truncated prior distributions where MH
  ratio was incorrect allowing models with 0 probability to be sampled.
- fixed error in Zellner-Siow prior (ZS-null) when n=p+1 or saturated
  model where log marginal likelihood should be 0

## BAS 1.2.0 April 11, 2016

CRAN release: 2016-04-12

- removed unsafe code where Rbestmarg (input) was being overwritten in
  .Call which would end up in corruption of the constant pool of the
  byte-code (Thanks to Tomas Kalibera for catching this!)
- fixed issue with dimensions for use with Simple Linear Regression

## BAS 1.1.0 March 31, 2016

CRAN release: 2016-03-31

### New Features

- added truncated Beta-Binomial prior and truncated Poisson (works only
  with MCMC currently)
- improved code for finding fitted values under the Median
- deprecated method = “AMCMC” and issue warning message

### Minor Changes

- Changed S3 method for plot and image to use class `bas` rather than
  `bma` to avoid name conflicts with other packages

## BAS 1.09

``` R
- added weights for linear models
- switched LINPACK calls in bayesreg to LAPACK finally should be
faster
- fixed bug in intercept calculation for glms
- fixed inclusion probabilities to be a vector in the global EB
methods for linear models
```

## BAS 1.08

``` R
- added intrinsic prior for GLMs
- fixed problems for linear models for p > n and R2 not correct
```

## BAS 1.07

``` R
- added phi1 function from Gordy (1998)  confluent hypergeometric
function of two variables  also known as one of the Horn
hypergeometric functions or Humbert's phi1
- added Jeffrey's prior on g
- added the general tCCH prior and special cases of the hyper-g/n.
- TODO check shrinkage functions for all    
```

## BAS 1.06

``` R
- new improved Laplace approximation for hypergeometric1F1
- added class basglm for predict
- predict function now handles glm output
- added dataframe option for newdata in predict.bas and predict.basglm
- renamed coefficients in output to be 'mle' in bas.lm to be consistent across
lm and glm versions so that predict methods can handle both
cases.  (This may lead to errors in other external code that
expects object$ols or object$coefficients)
- fixed bug with initprobs that did not include an intercept for bas.lm
```

## BAS 1.05

``` R
- added thinning option for MCMC method for bas.lm
- returned posterior expected shrinkage for bas.glm
- added option for initprobs = "marg-eplogp" for using marginal
SLR models to create starting probabilities or order variables
especially for p > n case
- added standalone function for hypergeometric1F1 using Cephes
library and a Laplace approximation
-Added class "BAS" so that predict and fitted functions (S3
methods) are not masked by functions in the BVS package: to do
modify the rest of the S3 methods.
```

## BAS 1.04

``` R
- added bas.glm for model averaging/section using mixture of g-priors for
GLMs.  Currently limited to Logistic Regression
- added Poisson family for glm.fit
```

## BAS 1.0

CRAN release: 2012-06-01

``` R
- cleaned up  MCMC method code
```

## BAS 0.93

``` R
- removed internal print statements in bayesglm.c
- Bug fixes in AMCMC algorithm
```

## BAS 0.92

CRAN release: 2010-10-01

``` R
- fixed glm-fit.R  so that hyper parameter for BIC is numeric
```

## BAS 0.91

CRAN release: 2010-09-09

``` R
- added new AMCMC algorithm
```

## BAS 0.91

CRAN release: 2010-09-09

``` R
- bug fix in bayes.glm
```

## BAS 0.90

CRAN release: 2010-07-24

``` R
- added C routines for fitting glms
```

## BAS 0.85

CRAN release: 2010-04-29

``` R
- fixed problem with duplicate models if n.models was > 2^(p-1) by
```

restricting n.models

``` R
- save original X as part of object so that fitted.bma gives the
```

correct fitted values (broken in version 0.80)

## BAS 0.80

CRAN release: 2010-04-06

``` R
- Added `hypergeometric2F1` function that is callable by R
- centered X's in bas.lm so that the intercept has the correct
```

shrinkage - changed `predict.bma` to center newdata using the mean(X) -
Added new Adaptive MCMC option (method = “AMCMC”) (this is not stable at
this point)

## BAS 0.7

``` R
-Allowed pruning of model tree to eliminate rejected models
```

## BAS 0.6

``` R
- Added MCMC option to create starting values for BAS (`method = "MCMC+BAS"`)
```

## BAS 0.5

``` R
-Cleaned up all .Call routines so that all objects are duplicated or
```

allocated within code

## BAS 0.45

CRAN release: 2009-12-30

``` R
- fixed ch2inv that prevented building on Windows in bayes glm_fit
```

## BAS 0.4

CRAN release: 2009-12-28

``` R
- fixed FORTRAN calls to use F77_NAME macro 
- changed  allocation of objects for .Call to prevent some objects from being overwritten.  
```

## BAS 0.3

CRAN release: 2009-05-29

``` R
- fixed EB.global function to include prior probabilities on models
- fixed update function 
```

## BAS 0.2

``` R
- fixed predict.bma to allow newdata to be a matrix or vector with the
```

column of ones for the intercept optionally included. - fixed help file
for predict - added modelprior argument to bas.lm so that users may now
use the beta-binomial prior distribution on model size in addition to
the default uniform distribution - added functions uniform(),
beta-binomial() and Bernoulli() to create model prior objects - added a
vector of user specified initial probabilities as an option for argument
initprobs in bas.lm and removed the separate argument user.prob
