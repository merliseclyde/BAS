# Coefficients of a Bayesian Model Average object

Extract conditional posterior means and standard deviations, marginal
posterior means and standard deviations, posterior probabilities, and
marginal inclusions probabilities under Bayesian Model Averaging from an
object of class 'bas'

## Usage

``` r
# S3 method for class 'bas'
coef(object, n.models, estimator = "BMA", ...)

# S3 method for class 'coef.bas'
print(x, digits = max(3, getOption("digits") - 3), ...)
```

## Arguments

- object:

  object of class 'bas' created by BAS

- n.models:

  Number of top models to report in the printed summary, for coef the
  default is to use all models. To extract summaries for the Highest
  Probability Model, use n.models=1 or estimator="HPM".

- estimator:

  return summaries for a selected model, rather than using BMA. Options
  are 'HPM' (highest posterior probability model), 'MPM' (median
  probability model), 'BPM' (best predictive model, whose fitted values
  are closest to the BMA fitted values for the data used in fitting),
  and 'BMA'. The MPM and BPM are refit with
  [`extract_model`](http://merliseclyde.github.io/BAS/dev/reference/extract_model.md),
  as they may not have been sampled.

- ...:

  other optional arguments

- x:

  object of class 'coef.bas' to print

- digits:

  number of significant digits to print

## Value

`coefficients` returns an object of class coef.bas with the following:

- conditionalmeans:

  a matrix with conditional posterior means for each model

- conditionalsd:

  standard deviations for each model

- postmean:

  marginal posterior means of each regression coefficient using BMA

- postsd:

  marginal posterior standard deviations using BMA

- postne0:

  vector of posterior inclusion probabilities, marginal probability that
  a coefficient is non-zero

## Details

Calculates posterior means and (approximate) standard deviations of the
regression coefficients under Bayesian Model averaging using g-priors
and mixtures of g-priors. Print returns overall summaries. For fully
Bayesian methods that place a prior on g, the posterior standard
deviations do not take into account full uncertainty regarding g. Will
be updated in future releases.

## Note

With highly correlated variables, marginal summaries may not be
representative of the joint distribution. Use
[`plot.coef.bas`](http://merliseclyde.github.io/BAS/dev/reference/plot.coef.md)
to view distributions. The value reported for the intercept is under the
centered parameterization. Under the Gaussian error model it will be
centered at the sample mean of Y.

## References

Liang, F., Paulo, R., Molina, G., Clyde, M. and Berger, J.O. (2005)
Mixtures of g-priors for Bayesian Variable Selection. Journal of the
American Statistical Association. 103:410-423.  
[doi:10.1198/016214507000001337](https://doi.org/10.1198/016214507000001337)

## See also

[`bas`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md),
[`confint.coef.bas`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md)

Other bas methods:
[`BAS`](http://merliseclyde.github.io/BAS/dev/reference/BAS.md),
[`bas.lm()`](http://merliseclyde.github.io/BAS/dev/reference/bas.lm.md),
[`confint.coef.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.coef.md),
[`confint.pred.bas()`](http://merliseclyde.github.io/BAS/dev/reference/confint.pred.md),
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

## Author

Merlise Clyde <clyde@duke.edu>

## Examples

``` r

data("Hald")
hald.gprior =  bas.lm(Y~ ., data=Hald, n.models=2^4, alpha=13,
                      prior = "JZS", initprobs="Uniform", update=10)
coef.hald.gprior = coefficients(hald.gprior)
coef.hald.gprior
#> 
#>  Marginal Posterior Summaries of Coefficients: 
#> 
#>  Using  BMA 
#> 
#>  Based on the top  16 models 
#>            post mean  post SD   post p(B != 0)
#> Intercept  95.42308    0.67788   1.00000      
#> X1          1.42008    0.31152   0.98244      
#> X2          0.44887    0.35584   0.77136      
#> X3         -0.02905    0.28953   0.25506      
#> X4         -0.19872    0.34076   0.39483      
plot(coef.hald.gprior)





confint(coef.hald.gprior)
#>                 2.5%       97.5%        beta
#> Intercept 93.9612930 96.88900839 95.42307692
#> X1         0.7575763  2.01732157  1.42007763
#> X2         0.0000000  0.77468928  0.44886595
#> X3        -0.6629581  0.54670842 -0.02904702
#> X4        -0.7443251  0.00946233 -0.19871930
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"

#Estimation under Median Probability Model
coef.hald.gprior = coefficients(hald.gprior, estimator="MPM")
coef.hald.gprior
#> 
#>  Marginal Posterior Summaries of Coefficients: 
#> 
#>  Using  MPM 
#> 
#>  Based on the top  1 models 
#>            post mean  post SD   post p(B != 0)
#> Intercept  95.42308    0.66740   1.00000      
#> X1          1.46053    0.12098   1.00000      
#> X2          0.65874    0.04573   1.00000      
#> X3          0.00000    0.00000   0.00000      
#> X4          0.00000    0.00000   0.00000      
plot(coef.hald.gprior)





plot(confint(coef.hald.gprior))

#> NULL


coef.hald.gprior = coefficients(hald.gprior, estimator="HPM")
coef.hald.gprior
#> 
#>  Marginal Posterior Summaries of Coefficients: 
#> 
#>  Using  HPM 
#> 
#>  Based on the top  1 models 
#>            post mean  post SD   post p(B != 0)
#> Intercept  95.42308    0.66740   1.00000      
#> X1          1.46053    0.12098   0.98244      
#> X2          0.65874    0.04573   0.77136      
#> X3          0.00000    0.00000   0.25506      
#> X4          0.00000    0.00000   0.39483      
plot(coef.hald.gprior)





confint(coef.hald.gprior)
#>                 2.5%      97.5%       beta
#> Intercept 93.9689432 96.8772106 95.4230769
#> X1         1.1969385  1.7241210  1.4605298
#> X2         0.5590993  0.7583872  0.6587433
#> X3         0.0000000  0.0000000  0.0000000
#> X4         0.0000000  0.0000000  0.0000000
#> attr(,"Probability")
#> [1] 0.95
#> attr(,"class")
#> [1] "confint.bas"

# To add estimation under Best Predictive Model

```
