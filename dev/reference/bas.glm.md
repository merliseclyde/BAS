# Bayesian Adaptive Sampling Without Replacement for Variable Selection in Generalized Linear Models

Sample with or without replacement from a posterior distribution on GLMs

## Usage

``` r
bas.glm(
  formula,
  family = binomial(link = "logit"),
  data,
  weights,
  subset,
  contrasts = NULL,
  offset,
  na.action = "na.omit",
  n.models = NULL,
  betaprior = CCH(alpha = 0.5, beta = as.numeric(nrow(data)), s = 0),
  modelprior = beta.binomial(1, 1),
  initprobs = "Uniform",
  include.always = ~1,
  method = "MCMC",
  update = NULL,
  bestmodel = deprecated(),
  initial_model = NULL,
  prob.rw = 0.5,
  burnin.iterations = NULL,
  MCMC.iterations = NULL,
  thin = 1,
  control = glm.control(),
  laplace = deprecated(),
  renormalize = FALSE,
  force.heredity = FALSE,
  GROW = TRUE,
  expand = 1.25,
  n.models.init = 2500,
  bigmem = FALSE,
  MCMC.cache = 100,
  coefficients = TRUE
)
```

## Arguments

- formula:

  generalized linear model formula for the full model with all
  predictors, Y ~ X. All code assumes that an intercept will be included
  in each model.

- family:

  a description of the error distribution and link function for
  exponential family; currently only \`binomial()\` with the logistic
  link, \`poisson()\`, \`quasipoisson()\` and \`Gamma()\` with the log
  link, and \`gaussian()\` with the identity link are available, as is
  the negative binomial with the log link,
  [`negbin()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md)
  (or \`MASS::negative.binomial(theta)\`).

  The unknown dispersion \\\phi\\ of the \`Gamma()\`, \`quasipoisson()\`
  and \`gaussian()\` families is integrated out under the reference
  prior \\p(\phi) \propto 1/\phi\\, with the g-prior \\\beta \| g, \phi
  \sim N(0, g \phi I^{-1})\\ for the information \\I\\ at unit
  dispersion. With the saddlepoint (extended quasi-likelihood) form of
  the likelihood, which is exact for the Gaussian family and the
  definition of the likelihood for the quasi-Poisson family, this gives
  the marginal likelihood \$\$p(Y \| M, g) \propto I\_\alpha^{-1/2} (1 +
  g)^{-p/2} (D + Q/(1 + g))^{-(n-1)/2},\$\$ where \\D\\ is the deviance
  and \\Q\\ the Wald statistic at unit dispersion; for the Gaussian
  family this is the marginal likelihood of Liang et al. (2008) used by
  [`bas.lm`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md).
  For the Gamma family the exact likelihood is used: the saddlepoint
  form drops the term \\-\sum_i \phi/(12 w_i)\\ (and higher-order terms)
  of Stirling's series for \\\log\Gamma(w_i/\phi)\\, which understates
  the log Bayes factors by about \\n(\phi_0 - \phi_M)/12\\ (1 to 1.5 for
  n = 60 and shape 4). The exact correction \\c(A) = \log
  E(e^{R(\phi)})\\, with \\A = D + Q/(1 + g)\\ and \\\phi\\ from its
  posterior under the saddlepoint form, is computed by adaptive
  Gauss-Hermite quadrature; it is exact for the g-prior and local EB,
  and expanded to second order in \\A\\ for the mixtures of g-priors,
  with errors in the log marginal likelihood of about \\10^{-6}\\ for n
  = 60 and \\5 \times 10^{-4}\\ or less for n = 15. This adds about 5 to
  50 percent to the time of a Gamma fit with the mixtures of g-priors,
  for which fitting the GLM for each model dominates; the empirical
  Bayes families, which maximize over \\\phi\\ for each model, can take
  up to three times as long for the tCCH priors (hyper-g/n, robust,
  intrinsic) that require numerical integration. With the families
  \`Gamma_EB()\`, \`quasipoisson_EB()\` and \`gaussian_EB()\`, \\\phi\\
  is the empirical Bayes (marginal maximum likelihood) estimate for each
  model, maximizing the marginal likelihood with g integrated out and
  the exact log-likelihood at \\\phi\\. The AIC, BIC and test-based
  Bayes factor priors use the log-likelihood at the plug-in estimate
  \\D/\sum w\\ of the dispersion with either choice. Previously the
  dispersion of the \`Gamma()\` family was always the plug-in estimate
  (GitHub issue \#106). See
  [`overdispersion_families`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md)
  for the families \`Gamma_EB()\` etc., and the negative binomial. For
  the \`Gamma()\`, \`quasipoisson()\` and \`gaussian()\` families the
  dispersion is unknown (see below). \`quasipoisson()\` uses the Poisson
  fit with the extended quasi-likelihood of Nelder and Pregibon (1987)
  as the likelihood, which is also that of the negative binomial model
  with variance \\\phi\mu\\, for over-dispersed counts (GitHub issue
  \#15). The \`gaussian()\` family gives the same marginal likelihoods
  as
  [`bas.lm`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md)
  with the corresponding priors.

- data:

  data frame

- weights:

  optional vector of weights to be used in the fitting process. May be
  missing in which case weights are 1. Weights must be non-negative;
  observations with zero weight are not used in fitting (so they do not
  count in the sample size used by priors such as `bic.prior`), as in
  `glm`, but are kept in the object for fitted values.

- subset:

  subset of data used in fitting

- contrasts:

  an optional list. See the contrasts.arg of \`model.matrix.default()\`.

- offset:

  a priori known component to be included in the linear predictor; by
  default 0.

- na.action:

  a function which indicates what should happen when the data contain
  NAs. The default is "na.omit".

- n.models:

  number of unique models to keep. If NULL, BAS will attempt to
  enumerate unless p \> 35 or method="MCMC". For any of methods using
  MCMC algorithms that sample with replacement, sampling will stop when
  the number of iterations exceeds 'MCMC.iterations'. With
  method="MCMC", the output is increased as needed to store all of the
  unique models sampled. With 'n.models = 1' the single model
  ('bestmodel' if given) is fit with method="BAS", as repeated MCMC
  sampling at one model adds no information. On exit 'n.models' is
  updated to reflect the unique number of models that have been sampled.

- betaprior:

  Prior on coefficients for model coefficients (except intercept).
  Options include
  [`g.prior`](http://merliseclyde.github.io/BAS/dev/reference/g.prior.md),
  [`CCH`](http://merliseclyde.github.io/BAS/dev/reference/CCH.md),
  [`robust`](http://merliseclyde.github.io/BAS/dev/reference/robust.md),
  [`intrinsic`](http://merliseclyde.github.io/BAS/dev/reference/intrinsic.md),
  [`beta.prime`](http://merliseclyde.github.io/BAS/dev/reference/beta.prime.md),
  [`EB.local`](http://merliseclyde.github.io/BAS/dev/reference/EB.local.md),
  [`AIC`](https://rdrr.io/r/stats/AIC.html), and
  [`BIC`](https://rdrr.io/r/stats/AIC.html).

- modelprior:

  Family of prior distribution on the models. Choices include
  [`uniform`](http://merliseclyde.github.io/BAS/dev/reference/uniform.md),
  [`Bernoulli`](http://merliseclyde.github.io/BAS/dev/reference/Bernoulli.md),
  [`beta.binomial`](http://merliseclyde.github.io/BAS/dev/reference/beta.binomial.md),
  truncated Beta-Binomial,
  [`tr.beta.binomial`](http://merliseclyde.github.io/BAS/dev/reference/tr.beta.binomial.md),
  and truncated power family
  [`tr.power.prior`](http://merliseclyde.github.io/BAS/dev/reference/tr.power.prior.md).

- initprobs:

  vector of length p with the initial inclusion probabilities used for
  sampling without replacement (the intercept will be included with
  probability one and does not need to be added here) or a character
  string giving the method used to construct the sampling probabilities
  if "Uniform" each predictor variable is equally likely to be sampled
  (equivalent to random sampling without replacement). If "eplogp", use
  the
  [`eplogprob`](http://merliseclyde.github.io/BAS/dev/reference/eplogprob.md)
  function to approximate the Bayes factor using p-values to find
  initial marginal inclusion probabilities and sample without
  replacement using these inclusion probabilities, which may be updated
  using estimates of the marginal inclusion probabilities. "eplogp"
  assumes that MLEs from the full model exist; for problems where that
  is not the case or 'p' is large, initial sampling probabilities may be
  obtained using
  [`eplogprob.marg`](http://merliseclyde.github.io/BAS/dev/reference/eplogprob.marg.md)
  which fits a model to each predictor separately. To run a Markov Chain
  to provide initial estimates of marginal inclusion probabilities, use
  method="MCMC+BAS" below. While the initprobs are not used in sampling
  for method="MCMC", this determines the order of the variables in the
  lookup table and affects memory allocation in large problems where
  enumeration is not feasible. For variables that should always be
  included set the corresponding initprobs to 1, to override the
  \`modelprior\` or use \`include.always\` to force these variables to
  always be included in the model.

- include.always:

  A formula with terms that should always be included in the model with
  probability one. By default this is \`~ 1\` meaning that the intercept
  is always included. This will also override any of the values in
  \`initprobs\` above by setting them to 1. With
  `force.heredity = TRUE`, the terms that these terms require (the main
  effects and lower order interactions in an interaction) are always
  included too.

- method:

  A character variable indicating which sampling method to use:
  method="BAS" uses Bayesian Adaptive Sampling (without replacement)
  using the sampling probabilities given in initprobs and updates using
  the marginal inclusion probabilities to direct the search/sample;
  method="MCMC" combines a random walk Metropolis Hastings (as in MC3 of
  Raftery et al 1997) with a random swap of a variable included with a
  variable that is currently excluded (see Clyde, Ghosh, and
  Littman (2010) for details); method="MCMC+BAS" runs an initial MCMC as
  above to calculate marginal inclusion probabilities and then samples
  without replacement as in BAS; method = "deterministic" runs a
  deterministic sampler using the initial probabilities (no updating);
  this is recommended for fast enumeration or if a model of independence
  is a good approximation to the joint posterior distribution of the
  model indicators. For BAS, the sampling probabilities can be updated
  as more models are sampled. (see 'update' below). We recommend
  "MCMC+BAS" or "MCMC" for high dimensional problems.

- update:

  number of iterations between potential updates of the sampling
  probabilities in the "BAS" method. If NULL do not update, otherwise
  the algorithm will update using the marginal inclusion probabilities
  as they change while sampling takes place. For large model spaces,
  updating is recommended. If the model space will be enumerated, leave
  at the default.

- bestmodel:

  \`r lifecycle::badge("deprecated")\` Use `initial_model` instead;
  `bestmodel` is the old name of that argument.

- initial_model:

  optional binary (0/1) vector giving the model used to start sampling,
  with one entry for each column of the design matrix (the intercept
  first, in the order of `object$namesx`). If NULL, sampling starts with
  the null model (the intercept and any variables in `include.always`);
  variables in `include.always` are always added. With `method = "BAS"`
  the initial model is the first model sampled, so `n.models = 1` fits
  just that model, and with the MCMC methods it is the starting state of
  the Markov chain, e.g. to restart sampling at the highest probability
  model from an earlier run. With `n.models = 1` the MCMC methods fit
  just the initial model using `method = "BAS"`). It is never used with
  `method = "deterministic"`, which enumerates models in order of their
  probability under `initprobs`: the first model includes the variables
  with `initprobs` greater than 0.5, and a warning is given if
  `initial_model` is supplied. With `force.heredity = TRUE` an initial
  model that violates the heredity constraints is replaced by the null
  model. See
  [`extract_model`](http://merliseclyde.github.io/BAS/dev/reference/extract_model.md)
  to fit a single model such as the median probability model.

- prob.rw:

  For any of the MCMC methods, probability of using the random-walk
  proposal; otherwise use a random "flip" move to propose a new model.

- burnin.iterations:

  Number of iterations to discard as part of burnin when using any of
  the MCMC options; should be greater than 'n.models'. By default 10\*p.
  The burnin is not counted in the frequencies of the models; the models
  visited are kept, and are used with `renormalize = TRUE`. For
  "MCMC+BAS" it is the number of iterations of the MCMC stage.

- MCMC.iterations:

  Number of MCMC iterations for sampling using any of the MCMC options;
  should be greater than 'n.models'. By default 1000\*p. With
  `MCMC.iterations = 0` the probabilities are from the marginal
  likelihoods of the models visited, as with `renormalize = TRUE`.

- thin:

  For "MCMC", thin the MCMC chain every "thin" iterations; default is no
  thinning. For large p, thinning can be used to significantly reduce
  memory requirements as models and associated summaries are saved only
  every thin iterations. For thin = p, the model and associated output
  are recorded every p iterations,similar to the Gibbs sampler in SSVS.

- control:

  a list of parameters that control convergence in the fitting process.
  See the documentation for
  [`glm.control()`](https://rdrr.io/r/stats/glm.control.html)

- laplace:

  \`r lifecycle::badge("deprecated")\` no longer used. The Laplace
  approximation to the integral over g could be inaccurate (errors of up
  to 136 in the log marginal likelihood) and was not faster; the
  integrals are now computed accurately by a series or numerical
  integration.

- renormalize:

  logical variable for whether posterior probabilities should be based
  on renormalizing marginal likelihoods times prior probabilities or use
  Monte Carlo frequencies. Applies only to MCMC sampling.

- force.heredity:

  Logical variable to include higher order interactions only if the
  lower order terms they contain are included, with the columns of a
  term included together (all levels of a factor), and to include the
  columns of `poly(x, degree)` by degree: degree 2 only with degree 1,
  also in interactions such as `poly(x, 2):z` (a multivariate polynomial
  `poly(x, z, degree = 2)` is included as a whole, and a term such as
  `I(x^2)` is a separate term with no constraint). Terms in
  `include.always` are included with the terms they require (with a
  warning if these were not in `include.always`). Supported with
  `method = "BAS"`, `"MCMC"` and `"MCMC+BAS"`, but not `"deterministic"`
  (or `"AMCMC"` in `bas.lm`), where it is ignored with a warning. The
  MCMC proposals add, drop or swap whole terms (a factor, or one degree
  of [`poly()`](https://rdrr.io/r/stats/poly.html)). The number of
  models allocated is the number that satisfy the constraints and
  include the terms in `include.always`, at most `n.models`; it is
  counted from the same constraints that the samplers use. Without the
  constraints, `k` predictors with all their interactions have
  `2^(2^k - 1)` models; with them there are far fewer (the Dedekind
  numbers, 7,828,353 for `y ~ x1*x2*x3*x4*x5*x6`, rather than `2^63`).
  Default is FALSE.

- GROW:

  Logical variable to indicate that the output vectors in MCMC are
  growable. Rather than allocate space based on \`n.models\`, the
  vectors will grow as needed if the number of unique models sampled
  exceeds the initial size of the allocated output vectors controlled by
  \`n.models.init\`. This is useful when \`n.models\` is unknown before
  reaching 'MCMC.iterations'. Default is TRUE.

- expand:

  variable to control how much to grow vectors with GROW = TRUE if
  number of unique models exceeds the current size of the vectors. The
  default is 1.25 times, which allows vectors to grow by 25 percent.

- n.models.init:

  Initial size of output vectors if GROW = TRUE. The default is
  \`n.models = 2500\`.

- bigmem:

  Logical variable to indicate that there is access to large amounts of
  memory (physical or virtual) for enumeration with large model spaces,
  e.g. \> 2^25.

- MCMC.cache:

  Memory limit in megabytes (default 100) for keeping the log marginal
  likelihoods of models that the `"MCMC"` and `"MCMC+BAS"` samplers fit
  but do not store (proposals that are rejected, or accepted but not
  kept because of thinning), so that a model proposed again is not
  refit. Such a model that is later accepted is refit to obtain its
  coefficients and standard errors. The models are kept in a hash table
  as a bit set with the log marginal likelihood,
  `8 * ceiling(p/64) + 12` bytes in a table that is at most half full,
  so the default holds about 370,000 models when `p = 1000` and 2.6
  million when `p <= 64`; after that, models that are not stored are
  refit when proposed again. The `"MCMC"` sampler also uses the table to
  find the models that are stored (in addition to the limit), in place
  of the tree used by `method = "BAS"`, which took up to `p` nodes of
  about 56 bytes per model. The results do not depend on the cache;
  `MCMC.cache = 0` turns it off.

- coefficients:

  Logical (default TRUE): store the MLEs and their standard errors
  (`mle` and `mle.se`) of every model. With `FALSE` only the summaries
  of each model are stored (log marginal likelihood, shrinkage,
  deviance, rank and size, prior and posterior probabilities), which
  reduces the memory for large model spaces by about two thirds (GitHub
  issue \#20);
  [`coef()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md),
  [`predict()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md),
  [`fitted()`](http://merliseclyde.github.io/BAS/dev/reference/fitted.md)
  and
  [`confint()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md)
  then compute the coefficients of the models they use, by default the
  top models with posterior probability 0.999 (at most 10000), unless
  `n.models` or `top` is given.

## Value

`bas.glm` returns an object of class `basglm`

An object of class `basglm` is a list containing at least the following
components:

- postprobs:

  the posterior probabilities of the models selected

- priorprobs:

  the prior probabilities of the models selected, which underflow to 0
  for large p (use `logprior`)

- logprior:

  the log of the prior probabilities of the models selected

- logmarg:

  values of the log of the marginal likelihood for the models

- n.vars:

  total number of independent variables in the full model, including the
  intercept

- size:

  the number of independent variables in each of the models, includes
  the intercept

- which:

  a list of lists with one list per model with variables that are
  included in the model

- probne0:

  the posterior probability that each variable is non-zero

- mle:

  list of lists with one list per model giving the GLM estimate of each
  (nonzero) coefficient for each model; `NULL` with
  `coefficients = FALSE`.

- mle.se:

  list of lists with one list per model giving the GLM standard error of
  each coefficient for each model; `NULL` with `coefficients = FALSE`.

- deviance:

  the GLM deviance for each model

- dispersion:

  for the \`Gamma()\`, \`quasipoisson()\` and \`gaussian()\` families,
  the estimate of the dispersion for each model: with the fully Bayes
  families, the scale \\E(D + Q u \| Y, M)/(n - 1)\\ of its posterior
  distribution, with \\u = 1/(1 + g)\\, which is used with \\n - 1\\
  degrees of freedom for predictions (for the Gaussian family this is
  the estimate used by
  [`bas.lm`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md);
  the posterior mean is \\(n - 1)/(n - 3)\\ times this); with the
  \`\_EB\` families, the empirical Bayes estimate; `NA` for the AIC, BIC
  and test-based priors. `NULL` for the binomial and Poisson families.

- theta:

  for the negative binomial family, \\\theta\\ for each model (fixed,
  estimated or the posterior mode; see
  [`overdispersion_families`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md))

- modelprior:

  the prior distribution on models that created the BMA object

- Q:

  the Q statistic for each model used in the marginal likelihood
  approximation

- Y:

  response

- X:

  matrix of predictors

- family:

  family object from the original call

- betaprior:

  family object for prior on coefficients, including hyperparameters

- modelprior:

  family object for prior on the models

- include.always:

  indices of variables that are forced into the model

## Details

BAS provides several search algorithms to find high probability models
for use in Bayesian Model Averaging or Bayesian model selection. For p
less than 20-25, BAS can enumerate all models depending on memory
availability, for larger p, BAS samples without replacement using random
or deterministic sampling. The Bayesian Adaptive Sampling algorithm of
Clyde, Ghosh, Littman (2010) samples models without replacement using
the initial sampling probabilities, and will optionally update the
sampling probabilities every "update" models using the estimated
marginal inclusion probabilities. BAS uses different methods to obtain
the `initprobs`, which may impact the results in high-dimensional
problems. The deterministic sampler provides a list of the top models in
order of an approximation of independence using the provided
`initprobs`. This may be effective after running the other algorithms to
identify high probability models and works well if the correlations of
variables are small to modest. The priors on coefficients are mixtures
of g-priors that provide approximations to the power prior.

## References

Li, Y. and Clyde, M. (2018) Mixtures of g-priors in Generalized Linear
Models. Journal of the American Statistical Association. 113:1828-1845  
[doi:10.1080/01621459.2018.1469992](https://doi.org/10.1080/01621459.2018.1469992)  
Clyde, M. Ghosh, J. and Littman, M. (2010) Bayesian Adaptive Sampling
for Variable Selection and Model Averaging. Journal of Computational
Graphics and Statistics. 20:80-101  
[doi:10.1198/jcgs.2010.09049](https://doi.org/10.1198/jcgs.2010.09049)  
Raftery, A.E, Madigan, D. and Hoeting, J.A. (1997) Bayesian Model
Averaging for Linear Regression Models. Journal of the American
Statistical Association.

## See also

Other BMA functions:
[`overdispersion_families`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md)

## Author

Merlise Clyde (<clyde@duke.edu>), Quanli Wang and Yingbo Li

## Examples

``` r

library(MASS)
data(Pima.tr)


# enumeration  with default method="BAS"
pima.cch = bas.glm(type ~ ., data=Pima.tr, n.models= 2^7,
              method="BAS",
              betaprior=CCH(a=1, b=532/2, s=0), family=binomial(),
              modelprior=beta.binomial(1,1))

summary(pima.cch)
#>           P(B != 0 | Y)   model 1      model 2      model 3      model 4
#> Intercept     1.0000000    1.0000    1.0000000    1.0000000    1.0000000
#> npreg         0.5684414    0.0000    1.0000000    1.0000000    0.0000000
#> glu           0.9999949    1.0000    1.0000000    1.0000000    1.0000000
#> bp            0.2198720    0.0000    0.0000000    0.0000000    0.0000000
#> skin          0.2653924    0.0000    0.0000000    0.0000000    0.0000000
#> bmi           0.7425039    1.0000    1.0000000    1.0000000    0.0000000
#> ped           0.8860972    1.0000    1.0000000    1.0000000    1.0000000
#> age           0.7459954    1.0000    1.0000000    0.0000000    1.0000000
#> BF                   NA    1.0000    0.4406494    0.6209086    0.4628319
#> PostProbs            NA    0.1596    0.1172000    0.0991000    0.0739000
#> R2                   NA    0.2938    0.3040000    0.2901000    0.2703000
#> dim                  NA    5.0000    6.0000000    5.0000000    4.0000000
#> logmarg              NA -101.7878 -102.6072611 -102.2643268 -102.5581467
#>                 model 5
#> Intercept  1.000000e+00
#> npreg      1.000000e+00
#> glu        1.000000e+00
#> bp         1.000000e+00
#> skin       1.000000e+00
#> bmi        1.000000e+00
#> ped        1.000000e+00
#> age        1.000000e+00
#> BF         8.659168e-03
#> PostProbs  4.840000e-02
#> R2         3.043000e-01
#> dim        8.000000e+00
#> logmarg   -1.065369e+02
image(pima.cch)


# Note MCMC.iterations are set to 2500 for illustration purposes due to time
# limitations for running examples on CRAN servers.
# Please check convergence diagnostics and run longer in practice

pima.robust = bas.glm(type ~ ., data=Pima.tr, n.models= 2^7,
              method="MCMC", MCMC.iterations=2500,
              betaprior=robust(), family=binomial(),
              modelprior=beta.binomial(1,1))

pima.BIC = bas.glm(type ~ ., data=Pima.tr, n.models= 2^7,
              method="MCMC+BAS", MCMC.iterations=2500,
              betaprior=bic.prior(), family=binomial(),
              modelprior=uniform())
# start the MCMC sampler at a given model with initial_model, a 0/1 vector
# with an entry for each column of the design matrix (the intercept first)
pima.start = bas.glm(type ~ ., data=Pima.tr, method="MCMC",
              MCMC.iterations=2500, betaprior=bic.prior(), family=binomial(),
              modelprior=uniform(),
              initial_model=c(1, 1, 1, 0, 0, 1, 1, 1))
# Poisson example
if(requireNamespace("glmbb", quietly=TRUE)) {
  data(crabs, package='glmbb')
  #short run for illustration
  crabs.bas = bas.glm(satell ~ color*spine*width + weight, data=crabs,
                      family=poisson(),
                      betaprior=EB.local(), modelprior=uniform(),
                      method="MCMC", n.models=2^10, MCMC.iterations=2500,
                      prob.rw=.95)
  
 # Gamma example
 if(requireNamespace("faraway", quietly=TRUE)) {
    data(wafer, package='faraway')
                      
    wafer_bas = bas.glm(resist~ ., data=wafer,  include.always = ~ .,
                        betaprior = bic.prior() ,
                        family = Gamma(link = "log"))
  }
}
```
