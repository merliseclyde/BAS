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
    expect_equal(fit$shrinkage[resid_df == 0], rep(1, sum(resid_df == 0)))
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

test_that("null, saturated and perfect-fit models have Bayes factor 1", {
  for (prior in c("hyper-g", "hyper-g-n", "JZS")) {
    alpha <- if (prior == "JZS") 1 else 3
    expect_equal(gmix_C(0.5, 20, 1, alpha, prior), c(logmarg = 0, shrinkage = 1))
    expect_equal(gmix_C(0.5, 20, 20, alpha, prior), c(logmarg = 0, shrinkage = 1))
    expect_equal(gmix_C(1, 20, 3, alpha, prior), c(logmarg = 0, shrinkage = 1))
  }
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
