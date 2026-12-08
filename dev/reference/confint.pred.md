# Compute Credible (Bayesian Confidence) Intervals for a BAS predict object

Compute credible intervals for in-sample or out of sample prediction or
for the regression function

## Usage

``` r
# S3 method for class 'pred.bas'
confint(object, parm, level = 0.95, nsim = 10000, ...)
```

## Arguments

- object:

  an object created by
  [`predict.bas`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md)

- parm:

  character variable, "mean" or "pred". If missing parm='pred'.

- level:

  the nominal level of the (point-wise) credible interval

- nsim:

  number of Monte Carlo simulations for sampling methods with BMA and
  for GLMs

- ...:

  optional arguments to pass on to next function call; none at this
  time.

## Value

a matrix with lower and upper level \* 100 percent credible intervals
for either the mean of the regression function or predicted values.

## Details

For linear models, if the estimator is based on model selection, the
intervals use a Student t distribution using the estimate of g, and are
HPD intervals. If the estimator is based on BMA, then nsim draws from
the mixture of Student t distributions are obtained with the HPD
interval obtained from the Monte Carlo draws.

For GLMs fit with
[`bas.glm`](http://merliseclyde.github.io/BAS/dev/reference/bas.glm.md)
and predictions on the response scale (`type = "response"` in
[`predict.basglm`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md)),
the intervals are obtained by simulation for all estimators, as an
approximation to the posterior distribution that a full MCMC analysis
would give: a model is drawn with its posterior probability (the
selected model for HPM, MPM and BPM), the linear predictor is drawn from
that model's approximate posterior distribution (normal for the binomial
and Poisson families, and Student t when the dispersion is estimated),
and the inverse link is applied. For `parm = "mean"` the interval is the
HPD interval of these draws of the mean. For `parm = "pred"` a new
observation is drawn from the family given the mean (binomial with the
number of trials given by the `weights` argument of
[`predict.basglm`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md),
as a proportion; Poisson; for quasi-Poisson, negative binomial with
variance dispersion \* mu / weight if the dispersion exceeds 1 and
Poisson otherwise; negative binomial with the shape theta of the model
for
[`negbin()`](http://merliseclyde.github.io/BAS/dev/reference/overdispersion_families.md);
Gamma with shape weight/dispersion; normal with variance
dispersion/weight), and the interval is the HPD set of these draws; for
the binomial and Poisson families this is computed from the estimated
probability mass function, and because of the discreteness its coverage
is at least the nominal level (for a single Bernoulli observation it is
{0}, {1} or {0, 1}). For predictions on the scale of the linear
predictor (`type = "link"`) only `parm = "mean"` is available.

## See also

[`predict.bas`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md),
[`predict.basglm`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md)

Other bas methods:
[`BAS`](http://merliseclyde.github.io/BAS/dev/reference/BAS.md),
[`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md),
[`coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md),
[`confint.coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md),
[`diagnostics()`](http://merliseclyde.github.io/BAS/dev/reference/diagnostics.md),
[`extract_model()`](http://merliseclyde.github.io/BAS/dev/reference/extract_model.md),
[`fitted.bas()`](http://merliseclyde.github.io/BAS/dev/reference/fitted.md),
[`force.heredity.bas()`](http://merliseclyde.github.io/BAS/dev/reference/force.heredity.bas.md),
[`image.bas()`](http://merliseclyde.github.io/BAS/dev/reference/image.bas.md),
[`plot.confint.bas()`](http://merliseclyde.github.io/BAS/dev/reference/plot.confint.md),
[`predict.bas()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md),
[`predict.basglm()`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md),
[`summary.bas()`](http://merliseclyde.github.io/BAS/dev/reference/summary.md),
[`update.bas()`](http://merliseclyde.github.io/BAS/dev/reference/update.md),
[`variable.names.pred.bas()`](http://merliseclyde.github.io/BAS/dev/reference/variable.names.pred.bas.md)

Other CI methods:
[`confint.coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md),
[`plot.confint.bas()`](http://merliseclyde.github.io/BAS/dev/reference/plot.confint.md)

## Author

Merlise A Clyde

## Examples

``` r

data("Hald")
hald.gprior =  bas.lm(Y~ ., data=Hald, alpha=13, prior="g-prior")
hald.pred = predict(hald.gprior, estimator="BPM", predict=FALSE, se.fit=TRUE)
confint(hald.pred, parm="mean")
#>            2.5%     97.5%      mean
#>  [1,]  72.85939  86.44363  79.65151
#>  [2,]  69.50215  79.45478  74.47846
#>  [3,] 101.93102 108.91264 105.42183
#>  [4,]  85.14928  94.51420  89.83174
#>  [5,]  89.98634 101.26964  95.62799
#>  [6,] 101.30948 107.88283 104.59616
#>  [7,]  97.81813 109.19556 103.50684
#>  [8,]  71.46153  82.55525  77.00839
#>  [9,]  87.73810  96.41333  92.07571
#> [10,] 106.51357 121.70394 114.10876
#> [11,]  77.32978  88.03488  82.68233
#> [12,] 106.79101 115.29472 111.04286
#> [13,] 105.64736 115.28746 110.46741
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"
confint(hald.pred)  #default
#>            2.5%     97.5%      pred
#>  [1,]  67.79843  91.50459  79.65151
#>  [2,]  63.56396  85.39296  74.47846
#>  [3,]  95.09960 115.74406 105.42183
#>  [4,]  79.04805 100.61543  89.83174
#>  [5,]  84.39452 106.86146  95.62799
#>  [6,]  94.34116 114.85115 104.59616
#>  [7,]  92.24966 114.76402 103.50684
#>  [8,]  65.82223  88.19456  77.00839
#>  [9,]  81.43722 102.71421  92.07571
#> [10,] 101.77792 126.43959 114.10876
#> [11,]  71.59123  93.77342  82.68233
#> [12,] 100.43905 121.64668 111.04286
#> [13,]  99.62326 121.31156 110.46741
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"
hald.pred = predict(hald.gprior, estimator="BMA", predict=FALSE, se.fit=TRUE)
confint(hald.pred)
#>            2.5%     97.5%      pred
#>  [1,]  67.43744  91.37829  79.68307
#>  [2,]  63.33660  86.00773  74.69127
#>  [3,]  94.75185 116.45401 105.63258
#>  [4,]  78.33401 100.58856  89.91648
#>  [5,]  84.82574 107.58635  95.67480
#>  [6,]  93.90250 115.02316 104.57616
#>  [7,]  92.34408 115.05403 103.47945
#>  [8,]  65.25555  88.02252  76.96808
#>  [9,]  81.19303 102.72293  92.22184
#> [10,] 101.18500 126.17469 113.84918
#> [11,]  70.75906  93.72307  82.59035
#> [12,] 100.08451 121.68742 110.87673
#> [13,]  99.08775 121.25305 110.34001
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"

data(Pima.tr, package = "MASS")
data(Pima.te, package = "MASS")
pima.bas <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                    betaprior = bic.prior(), modelprior = uniform())
pima.pred <- predict(pima.bas, newdata = Pima.te[1:5, ], se.fit = TRUE)
confint(pima.pred, parm = "mean")  # probabilities
#>             2.5%      97.5%       mean
#> [1,] 0.548473166 0.87993181 0.72442463
#> [2,] 0.013577436 0.12387607 0.05813929
#> [3,] 0.009935982 0.08716171 0.03840686
#> [4,] 0.014321166 0.09737674 0.04626008
#> [5,] 0.563038894 0.97790299 0.82467405
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"
confint(pima.pred, parm = "pred")  # a new binary observation
#>      2.5% 97.5%       pred
#> [1,]    0     1 0.72442463
#> [2,]    0     1 0.05813929
#> [3,]    0     0 0.03840686
#> [4,]    0     0 0.04626008
#> [5,]    0     1 0.82467405
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"
```
