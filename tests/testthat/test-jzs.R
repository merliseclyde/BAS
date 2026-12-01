# JZS prior: marginal likelihoods and shrinkage by numerical integration,
# and deprecation of the "ZS-null" Laplace approximation (GitHub issue #114)

jzs_check <- function(fit, rscale = 1, tol = 1e-6) {
  gmix_check(fit, alpha = rscale, prior = "JZS", tol = tol)
}

test_that("JZS is the default prior for bas.lm", {
  data(Hald)
  expect_identical(formals(bas.lm)$prior, "JZS")
  hald <- bas.lm(Y ~ ., data = Hald)
  expect_identical(hald$prior, "JZS")
  expect_equal(hald$alpha, 1)
})

test_that("JZS marginal likelihoods and shrinkage agree with integrate()", {
  data(Hald)
  jzs_check(bas.lm(Y ~ ., data = Hald, prior = "JZS", modelprior = uniform()))
  jzs_check(bas.lm(Y ~ ., data = Hald, prior = "JZS", alpha = 0.5,
                   modelprior = uniform()), rscale = 0.5)

  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  crime <- bas.lm(y ~ ., data = UScrime, prior = "JZS", n.models = 2^10,
                  initprobs = "eplogp")
  jzs_check(crime)
})

test_that("JZS shrinkage is in (0, 1] when n < p (GitHub issue #114)", {
  data(bodyfat)
  fit <- bas.lm(Bodyfat ~ ., data = bodyfat[1:14, ], prior = "JZS")
  expect_true(all(is.finite(fit$logmarg)))
  expect_true(all(fit$shrinkage > 0 & fit$shrinkage <= 1))
  # saturated models (no residual degrees of freedom) and the null model
  sat <- fit$rank >= fit$n
  expect_true(any(sat))
  expect_equal(fit$shrinkage[fit$rank == 1], 1)
  expect_equal(fit$shrinkage[sat],
               rep(gmix_prior_mean(fit$n, 1, "JZS"), sum(sat)),
               tolerance = 1e-6)
  expect_equal(fit$logmarg[sat | fit$rank == 1],
               rep(0, sum(sat | fit$rank == 1)))
  jzs_check(fit, tol = 1e-5)
})

test_that("JZS shrinkage is accurate for large n", {
  # the shrinkage integral previously overflowed for large n and was set to 1
  set.seed(42)
  n <- 20000
  X <- matrix(rnorm(n * 3), n)
  y <- 0.3 * X[, 1] + 0.02 * X[, 2] + rnorm(n)
  fit <- bas.lm(y ~ X, data = data.frame(y = y, X), prior = "JZS")
  expect_true(all(fit$shrinkage[fit$rank > 1] < 1))
  jzs_check(fit)
})

test_that("update.bas with JZS agrees with bas.lm", {
  # update() previously used alpha = 0 for "JZS" when alpha was not given
  data(Hald)
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  hald_jzs <- bas.lm(Y ~ ., data = Hald, prior = "JZS", modelprior = uniform())
  upd <- update(hald_bic, newprior = "JZS")
  o <- match_models(upd, hald_jzs)
  expect_equal(upd$logmarg[o], hald_jzs$logmarg)
  expect_equal(upd$shrinkage[o], hald_jzs$shrinkage)
  expect_equal(upd$postprobs[o], hald_jzs$postprobs)
  expect_equal(upd$probne0, hald_jzs$probne0)
})

test_that("prior = 'ZS-null' is deprecated", {
  data(Hald)
  lifecycle::expect_deprecated(
    hald_zs <- bas.lm(Y ~ ., data = Hald, prior = "ZS-null",
                      modelprior = uniform())
  )
  expect_identical(hald_zs$prior, "ZS-null")
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  lifecycle::expect_deprecated(upd <- update(hald_bic, newprior = "ZS-null"))
  expect_equal(upd$logmarg[match_models(upd, hald_zs)], hald_zs$logmarg)

  # the Laplace approximation is close to JZS for these data
  hald_jzs <- bas.lm(Y ~ ., data = Hald, prior = "JZS", modelprior = uniform())
  expect_equal(hald_zs$probne0, hald_jzs$probne0, tolerance = 0.05)
})
