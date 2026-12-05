# Extract a single model from a BAS object

Returns a `bas` or `basglm` object for a single model, such as the
highest probability model (HPM), the median probability model (MPM) or
the best predictive model (BPM), or a model given by a formula, variable
names or a vector of indicators. The object may be used with `coef`,
`confint`, `predict`, `summary` and other methods for BAS objects for
inference conditional on that model.

## Usage

``` r
extract_model(object, model = "HPM", ...)
```

## Arguments

- object:

  an object of class `"bas"` or `"basglm"`

- model:

  the model to extract: one of `"HPM"`, `"MPM"` or `"BPM"`; a one-sided
  formula with the terms in the model, such as `~ x1 + x2`; a character
  vector of names of columns of the design matrix (as in
  `object$namesx`); or a logical or 0/1 vector of length `object$n.vars`
  indicating which columns of the design matrix (with the intercept
  first) are in the model. The intercept is always included.

- ...:

  further arguments passed to `predict` when `model = "BPM"`

## Value

an object of class `"bas"` or `"basglm"` with the single model, refit
with `method = "BAS"` and `n.models = 1` using the same prior
distributions and other arguments as `object`. Its `probne0` are 1 for
the variables in the model and 0 otherwise; the marginal inclusion
probabilities from `object` are returned as `probne0.bma`. For `model`
one of `"HPM"`, `"MPM"` or `"BPM"`, the name is returned as `estimator`.

## Details

The model is refit by evaluating the call that created `object`, with
`n.models = 1`, `method = "BAS"` and `bestmodel` set to the model, so
the data used to fit `object` must be available in the environment where
`extract_model` is called. The median probability model includes the
variables with marginal posterior inclusion probability greater than
0.5; it may not have been sampled, which is one reason to refit rather
than search the sampled models. The best predictive model is the model
whose fitted values are closest to the fitted values under BMA, as in
`predict` with `estimator = "BPM"`. Variables in `include.always` must
be in the model.

## See also

[`predict.bas`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md),
[`coef.bas`](http://merliseclyde.github.io/BAS/dev/reference/coef.md)

Other bas methods:
[`BAS`](http://merliseclyde.github.io/BAS/dev/reference/BAS.md),
[`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md),
[`coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/coef.md),
[`confint.coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md),
[`confint.pred.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.pred.md),
[`diagnostics()`](http://merliseclyde.github.io/BAS/dev/reference/diagnostics.md),
[`fitted.bas()`](http://merliseclyde.github.io/BAS/dev/reference/fitted.md),
[`force.heredity.bas()`](http://merliseclyde.github.io/BAS/dev/reference/force.heredity.bas.md),
[`image.bas()`](http://merliseclyde.github.io/BAS/dev/reference/image.bas.md),
[`plot.confint.bas()`](http://merliseclyde.github.io/BAS/dev/reference/plot.confint.md),
[`predict.bas()`](http://merliseclyde.github.io/BAS/dev/reference/predict.bas.md),
[`predict.basglm()`](http://merliseclyde.github.io/BAS/dev/reference/predict.basglm.md),
[`summary.bas()`](http://merliseclyde.github.io/BAS/dev/reference/summary.md),
[`update.bas()`](http://merliseclyde.github.io/BAS/dev/reference/update.md),
[`variable.names.pred.bas()`](http://merliseclyde.github.io/BAS/dev/reference/variable.names.pred.bas.md)

## Examples

``` r
data(Hald)
hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                   modelprior = uniform())
hald_mpm <- extract_model(hald_bic, "MPM")
coef(hald_mpm)
#> 
#>  Marginal Posterior Summaries of Coefficients: 
#> 
#>  Using  BMA 
#> 
#>  Based on the top  1 models 
#>            post mean  post SD  post p(B != 0)
#> Intercept  95.4231     0.6403   1.0000       
#> X1          1.4519     0.1170   1.0000       
#> X2          0.4161     0.1856   1.0000       
#> X3          0.0000     0.0000   0.0000       
#> X4         -0.2365     0.1733   1.0000       
confint(coef(hald_mpm))
#>                   2.5%      97.5%       beta
#> Intercept 93.974548380 96.8716055 95.4230769
#> X1         1.187271016  1.7166049  1.4519380
#> X2        -0.003770331  0.8359899  0.4161098
#> X3         0.000000000  0.0000000  0.0000000
#> X4        -0.628544442  0.1554640 -0.2365402
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"

# the same model given by a formula, names or indicators
extract_model(hald_bic, ~ X1 + X2 + X4)$which
#> [[1]]
#> [1] 0 1 2 4
#> 
extract_model(hald_bic, c("X1", "X2", "X4"))$which
#> [[1]]
#> [1] 0 1 2 4
#> 
extract_model(hald_bic, c(1, 1, 1, 0, 1))$which
#> [[1]]
#> [1] 0 1 2 4
#> 

data(Pima.tr, package = "MASS")
pima_bas <- bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                    betaprior = bic.prior(), family = binomial(),
                    modelprior = uniform())
pima_bpm <- extract_model(pima_bas, "BPM")
coef(pima_bpm)
#> 
#>  Marginal Posterior Summaries of Coefficients: 
#> 
#>  Using  BMA 
#> 
#>  Based on the top  1 models 
#>            post mean  post SD    post p(B != 0)
#> Intercept  -9.938059   1.541572   1.000000     
#> npreg       0.103142   0.064517   1.000000     
#> glu         0.031809   0.006667   1.000000     
#> bp          0.000000   0.000000   0.000000     
#> skin        0.000000   0.000000   0.000000     
#> bmi         0.079672   0.032649   1.000000     
#> ped         1.811417   0.661048   1.000000     
#> age         0.039286   0.020967   1.000000     
```
