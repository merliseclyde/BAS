# Families with overdispersion for bas.glm

Family objects for
[`bas.glm`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
that determine how the parameters the allow for overdisperion in the
sample model is handled: fully Bayes ( `_FB`) where the parameter is
integrated out of the marginal likelihood of each model or replaced by
its empirical Bayes estimate, which maximizes the marginal likelihood of
each model with \\g\\ integrated out (`_EB`; for the AIC and BIC priors
this is the maximum likelihood estimate). The families with an unknown
dispersion, [`gaussian()`](https://rdrr.io/r/stats/family.html),
[`Gamma()`](https://rdrr.io/r/stats/family.html) and
[`quasipoisson()`](https://rdrr.io/r/stats/family.html) use the fully
Bayes versions (GitHub issues \#15 and \#106) by default.

## Usage

``` r
negbin_EB(link = "log", variance = c("NB2", "NB1"))

negbin(link = "log", variance = c("NB2", "NB1"))

negbin_FB(link = "log", variance = c("NB2", "NB1"))

Gamma_EB(link = "log")

Gamma_FB(link = "log")

gaussian_EB(link = "identity")

gaussian_FB(link = "identity")

quasipoisson_EB(link = "log")

quasipoisson_FB(link = "log")
```

## Arguments

- link:

  the link function: `"identity"` for `gaussian_EB`, `"log"` for the
  others (the only links implemented in `bas.glm`).

- variance:

  for the negative binomial, `"NB2"` (or `"mu + mu^2/theta"`) or `"NB1"`
  (or `"phi * mu"`).

## Value

a family object of class `"family"`, with the component
`bas.dispersion`, `"EB"` or `"FB"`. For the negative binomial (NB2) the
family name is `"negbin"`; the `bas.glm` object has a component `theta`
with the value of \\\theta\\ for each model, and for the other families
a component `dispersion`.

## Details

For the overdispersion families the fully Bayes version uses the prior
\\p(\phi) \propto 1/\phi\\ with the g-prior \\\beta \| g, \phi \sim N(0,
g \phi I^{-1})\\; the integral over \\\phi\\ is in closed form (exact
for the Gaussian family, for which the results are those of
[`bas.lm`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md),
and with an exact correction for the Gamma family; see
[`bas.glm`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)),
and is usually faster than the empirical Bayes estimate, which requires
a one-dimensional optmization for each model.

`negbin_EB` and `negbin_FB` are the negative binomial model. With
`variance = "NB2"` (or `"mu + mu^2/theta"`), the default, it is the
model with variance \\\mu + \mu^2/\theta\\ of
[`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html), from a
Poisson model with a Gamma random effect with shape \\\theta\\, which
for fixed \\\theta\\ is a GLM with dispersion 1. The empirical Bayes
version, `negbin_EB`, also available as `negbin`, is the default as it
is faster: each model is refit by IRLS at each value of \\\theta\\
visited by a one-dimensional search, about 20 to 30 fits. The fully
Bayes version, `negbin_FB`, integrates over \\\theta\\ with a
half-Cauchy(0, 1) prior on the overdispersion \\1/\theta\\, which is
proper (the likelihood does not vanish as \\\theta \to \infty\\, the
Poisson model) and has positive density at the Poisson model; the
integral over \\\log\theta\\ is computed by Gauss-Hermite quadrature
centred at the posterior mode, with about 35 further fits for each
model, so that it takes two to three times as long (the error in the log
marginal likelihood is about \\10^{-8}\\ when the data are clearly
over-dispersed and \\10^{-3}\\ or less when they are close to Poisson,
for which the posterior of \\\log\theta\\ is skewed). The coefficients,
standard errors and \\\theta\\ reported for each model are at the
posterior mode of \\\theta\\, and the marginal likelihood and shrinkage
are averaged over \\\theta\\. For a known \\\theta\\ use
`MASS::negative.binomial(theta)` as the family.

With `variance = "NB1"` (or `"phi * mu"`) it is the negative binomial
model with variance \\\phi\mu\\, \\\phi \> 1\\, from a Poisson model
with a Gamma random effect with scale proportional to the mean. This is
not a GLM, as the shape \\\mu/(\phi - 1)\\ depends on the mean, and is
approximated by the quasi-Poisson family, which has the same mean and
variance and so the same extended quasi-likelihood:
`negbin_EB(variance = "NB1")` is `quasipoisson_EB()` and
`negbin_FB(variance = "NB1")` is
[`quasipoisson()`](https://rdrr.io/r/stats/family.html).

## See also

[`bas.glm`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)

Other BMA functions:
[`bas.glm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)

## Examples

``` r
data(Pima.tr, package = "MASS")
pima.nb <- bas.glm(npreg ~ age + bmi + glu, data = Pima.tr,
                   family = negbin(), betaprior = g.prior(nrow(Pima.tr)),
                   modelprior = uniform(), method = "BAS")
pima.nb$theta
#> [1] 1.499732 2.981775 1.570137 2.974102 2.976073 2.980274 1.568522 1.508269
pima.fb <- bas.glm(npreg ~ age + bmi + glu, data = Pima.tr,
                   family = negbin_FB(), betaprior = g.prior(nrow(Pima.tr)),
                   modelprior = uniform(), method = "BAS")
cbind(EB = pima.nb$probne0, FB = pima.fb$probne0)
#>              EB         FB
#> [1,] 1.00000000 1.00000000
#> [2,] 1.00000000 1.00000000
#> [3,] 0.06626797 0.06629377
#> [4,] 0.06781298 0.06785732
```
