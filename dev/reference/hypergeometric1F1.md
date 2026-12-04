# Confluent hypergeometric1F1 function

Compute the Confluent Hypergeometric function: 1F1(a,b,c,t) =
Gamma(b)/(Gamma(b-a)Gamma(a)) Int_0^1 t^(a-1) (1 - t)^(b-a-1) exp(c t)
dt

## Usage

``` r
hypergeometric1F1(a, b, c, laplace = deprecated(), log = TRUE)
```

## Arguments

- a:

  arbitrary

- b:

  Must be greater 0

- c:

  arbitrary

- laplace:

  \`r lifecycle::badge("deprecated")\` no longer used. For b \> a \> 0
  the function is computed from its integral representation by a series
  or numerical integration, which is accurate for large \|c\| (where the
  Cephes library overflowed) and as fast as the Laplace approximation,
  which could be inaccurate; otherwise the Cephes library is used.

- log:

  if TRUE, return log(1F1)

## References

Cephes library hyp1f1.c; GitHub issue \#116

## See also

Other special functions:
[`hypergeometric2F1()`](http://merliseclyde.github.io/BAS/dev/reference/hypergeometric2F1.md),
[`phi1()`](http://merliseclyde.github.io/BAS/dev/reference/phi1.md),
[`trCCH()`](http://merliseclyde.github.io/BAS/dev/reference/trCCH.md)

## Author

Merlise Clyde (<clyde@stat.duke.edu>)

## Examples

``` r
hypergeometric1F1(11.14756, 0.5, 0.00175097)
#> [1] 0.03856253

```
