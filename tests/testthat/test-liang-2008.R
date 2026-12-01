# Regression test against Table 2 of Liang, Paulo, Molina, Clyde and Berger
# (2008), Mixtures of g priors for Bayesian variable selection, JASA 103:410-423:
# marginal inclusion probabilities for the US crime data under 10 priors,
# enumerating all 2^15 models with a uniform prior on the model space
# (GitHub issue #115).  The paper reports two decimal places; EB-global
# depends on the convergence of the EM algorithm.

test_that("UScrime inclusion probabilities agree with Liang et al (2008) Table 2", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])

  # rows in the order of the columns of UScrime (M, So, Ed, Po1, Po2, LF,
  # M.F, Pop, NW, U1, U2, GDP, Ineq, Prob, Time)
  table2 <- matrix(c(
    .75, .85, .84, .84, .85, .86, .85, .88, .91, .98,
    .15, .27, .29, .31, .29, .29, .27, .36, .23, .36,
    .95, .97, .97, .96, .97, .97, .97, .97, .99, 1.00,
    .66, .66, .66, .66, .67, .67, .67, .68, .69, .74,
    .39, .45, .47, .47, .46, .46, .45, .50, .40, .47,
    .08, .20, .23, .24, .22, .21, .20, .30, .16, .34,
    .09, .20, .23, .24, .22, .22, .20, .30, .17, .39,
    .23, .37, .39, .39, .39, .38, .37, .46, .36, .57,
    .51, .69, .69, .68, .70, .70, .69, .75, .78, .92,
    .11, .25, .27, .28, .27, .27, .25, .35, .23, .41,
    .45, .61, .61, .61, .62, .62, .61, .68, .70, .86,
    .18, .35, .38, .39, .38, .38, .36, .47, .36, .64,
    .99, 1.00, .99, .99, 1.00, 1.00, 1.00, .99, 1.00, 1.00,
    .78, .89, .89, .89, .90, .90, .90, .92, .95, .99,
    .19, .37, .38, .39, .39, .38, .37, .47, .41, .65),
    nrow = 15, byrow = TRUE,
    dimnames = list(names(UScrime)[-16],
                    c("BRIC", "HG-n", "HG3", "HG4", "EB-L", "EB-G", "ZS-N",
                      "ZS-F", "BIC", "AIC")))

  priors <- list(
    "BRIC" = list("g-prior", 15^2), "HG-n" = list("hyper-g-n", 3),
    "HG3" = list("hyper-g", 3), "HG4" = list("hyper-g", 4),
    "EB-L" = list("EB-local", NULL), "EB-G" = list("EB-global", NULL),
    "ZS-N" = list("ZS-null", NULL), "ZS-F" = list("ZS-full", NULL),
    "BIC" = list("BIC", NULL), "AIC" = list("AIC", NULL))
  op <- options(lifecycle_verbosity = "quiet")
  on.exit(options(op))
  for (col in names(priors)) {
    fit <- bas.lm(y ~ ., data = UScrime, prior = priors[[col]][[1]],
                  alpha = priors[[col]][[2]], modelprior = uniform())
    expect_lte(max(abs(fit$probne0[-1] - table2[, col])), 0.01,
               label = col)
  }

  # JZS (numerical integration) agrees with the Laplace approximation used
  # for ZS-null in the paper to within rounding
  fit <- bas.lm(y ~ ., data = UScrime, prior = "JZS", modelprior = uniform())
  expect_lte(max(abs(fit$probne0[-1] - table2[, "ZS-N"])), 0.01)
})
