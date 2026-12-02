# hyper-g and hyper-g/n priors in bas.lm(): marginal likelihoods and
# shrinkage against numerical integration, and deprecation of the
# "hyper-g-laplace" approximation (GitHub issue #115)

test_that("hyper-g and hyper-g-n agree with integrate()", {
  data(Hald)
  for (prior in c("hyper-g", "hyper-g-n")) {
    for (alpha in c(2.5, 3, 4)) {
      fit <- bas.lm(Y ~ ., data = Hald, prior = prior, alpha = alpha,
                    modelprior = uniform())
      gmix_check(fit)
    }
  }
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  for (prior in c("hyper-g", "hyper-g-n")) {
    fit <- bas.lm(y ~ ., data = UScrime, prior = prior, n.models = 2^10,
                  initprobs = "eplogp")
    gmix_check(fit)
  }
})

test_that("hyper-g priors are exact for models with few residual df", {
  # hyper-g previously set the Bayes factor to 1 when n - d <= alpha, and
  # hyper-g-n gave shrinkage greater than 1 when n - d <= 2
  data(bodyfat)
  for (prior in c("hyper-g", "hyper-g-n")) {
    fit <- suppressWarnings(
      bas.lm(Bodyfat ~ ., data = bodyfat[1:14, ], prior = prior,
             modelprior = uniform())
    )
    expect_true(all(is.finite(fit$logmarg)))
    expect_true(all(fit$shrinkage > 0 & fit$shrinkage <= 1))
    resid_df <- fit$n - fit$rank
    expect_true(all(fit$logmarg[resid_df %in% 1:3] != 0))
    # saturated models: the shrinkage is the prior mean of g/(1 + g)
    expect_equal(fit$shrinkage[resid_df == 0],
                 rep(gmix_prior_mean(fit$n, fit$alpha, prior), sum(resid_df == 0)),
                 tolerance = 1e-6)
    gmix_check(fit, tol = 1e-5)
  }
})

test_that("hyper-g priors are accurate for large n and near-perfect fits", {
  # 2F1 overflows for large n and R2 (hyper-g then uses numerical
  # integration rather than the Laplace approximation), and hyper-g-n failed
  # to find the mode for near-perfect fits
  cases <- expand.grid(n = c(20, 5000, 1e6), d = c(2, 5),
                       R2 = c(0, 0.3, 0.999, 1 - 1e-10))
  for (prior in c("hyper-g", "hyper-g-n", "JZS")) {
    alpha <- if (prior == "JZS") 1 else 3
    for (i in seq_len(nrow(cases))) {
      with(cases[i, ], {
        val <- gmix_C(R2, n, d, alpha, prior)
        ref <- gmix_reference(R2, n, d, alpha, prior)
        expect_true(val[["shrinkage"]] > 0 && val[["shrinkage"]] <= 1)
        expect_equal(val, ref, tolerance = 1e-6)
      })
    }
  }
})

test_that("null, saturated and perfect-fit models", {
  for (prior in c("hyper-g", "hyper-g-n", "JZS")) {
    for (alpha in if (prior == "JZS") c(0.5, 1) else c(2.5, 3, 4)) {
      # the null model
      expect_equal(gmix_C(0.5, 20, 1, alpha, prior),
                   c(logmarg = 0, shrinkage = 1))
      # a saturated model: Bayes factor 1 and the prior mean of g/(1 + g),
      # which is 2/alpha for hyper-g
      prior_mean <- gmix_prior_mean(20, alpha, prior)
      if (prior == "hyper-g") expect_equal(prior_mean, 2 / alpha)
      expect_equal(gmix_C(1, 20, 20, alpha, prior),
                   c(logmarg = 0, shrinkage = prior_mean), tolerance = 1e-6)
      # R2 slightly above 1 from rounding error
      expect_equal(gmix_C(1 + 1e-12, 20, 20, alpha, prior),
                   gmix_C(1, 20, 20, alpha, prior))
      # a perfect fit with residual degrees of freedom: evaluated at
      # R2 = 1 - .Machine$double.eps, a very large Bayes factor
      perfect <- gmix_C(1, 20, 3, alpha, prior)
      expect_equal(perfect, gmix_C(1 - .Machine$double.eps, 20, 3, alpha, prior))
      expect_equal(perfect, gmix_reference(1, 20, 3, alpha, prior),
                   tolerance = 1e-6)
      expect_gt(perfect[["logmarg"]], 100)
      expect_gt(perfect[["shrinkage"]], 0.999)
    }
  }
})

test_that("bas.lm warns about perfect fits with residual degrees of freedom", {
  set.seed(115)
  d <- data.frame(x1 = rnorm(20), x2 = rnorm(20), x3 = rnorm(20))
  d$y <- 1 + 2 * d$x1 - d$x2
  for (prior in c("hyper-g", "hyper-g-n", "JZS")) {
    expect_warning(fit <- bas.lm(y ~ ., data = d, prior = prior),
                   "fit the data exactly")
    # the models that include x1 and x2 dominate
    expect_equal(fit$probne0[2:3], c(1, 1))
  }
  # 1 - R2 for an exact fit is rounding error, which grows with the mean of
  # the response and differs between platforms
  d$y <- d$y + 1000
  expect_warning(fit <- bas.lm(y ~ ., data = d, prior = "JZS"),
                 "fit the data exactly")
  expect_equal(fit$probne0[2:3], c(1, 1))
  expect_no_warning(bas.lm(y ~ ., data = transform(d, y = y + rnorm(20)),
                           prior = "JZS"))
  # models with NA R2 (e.g. rank deficient models with pivot = FALSE) are
  # skipped rather than giving an error
  fit <- bas.lm(y ~ ., data = transform(d, y = y + rnorm(20)), prior = "JZS")
  fit$R2[2] <- NA
  expect_no_warning(BAS:::.warn.perfect.fit(fit))
  fit$R2[3] <- 1
  expect_warning(BAS:::.warn.perfect.fit(fit), "fit the data exactly")
})

test_that("update.bas with hyper-g priors agrees with bas.lm", {
  data(Hald)
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  for (prior in c("hyper-g", "hyper-g-n")) {
    fit <- bas.lm(Y ~ ., data = Hald, prior = prior, alpha = 3,
                  modelprior = uniform())
    upd <- update(hald_bic, newprior = prior, alpha = 3)
    o <- match_models(upd, fit)
    expect_equal(upd$logmarg[o], fit$logmarg)
    expect_equal(upd$shrinkage[o], fit$shrinkage)
    expect_equal(upd$probne0, fit$probne0)
  }
})

test_that("alpha must be greater than 2 for hyper-g priors", {
  data(Hald)
  for (prior in c("hyper-g", "hyper-g-n")) {
    expect_error(bas.lm(Y ~ ., data = Hald, prior = prior, alpha = 2),
                 "greater than 2")
  }
  expect_error(bas.lm(Y ~ ., data = Hald, prior = "JZS", alpha = 0),
               "positive")
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC")
  expect_error(update(hald_bic, newprior = "hyper-g", alpha = 1.5),
               "greater than 2")
})

test_that("prior = 'hyper-g-laplace' is deprecated", {
  data(Hald)
  lifecycle::expect_deprecated(
    fit <- bas.lm(Y ~ ., data = Hald, prior = "hyper-g-laplace",
                  modelprior = uniform())
  )
  expect_identical(fit$prior, "hyper-g-laplace")
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  lifecycle::expect_deprecated(
    update(hald_bic, newprior = "hyper-g-laplace", alpha = 3)
  )
  # the Laplace approximation is close to hyper-g for these data
  exact <- bas.lm(Y ~ ., data = Hald, prior = "hyper-g", modelprior = uniform())
  expect_equal(fit$probne0, exact$probne0, tolerance = 0.05)
})
