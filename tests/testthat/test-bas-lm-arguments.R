# Argument checks and data handling in bas.lm() that are not covered
# elsewhere

test_that("bas.lm checks the sampling method", {
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, method = "foo"),
               "No available sampling method: foo")
})

test_that("bas.lm drops rows with missing data, as na.omit does", {
  data(Hald)
  hald_na <- Hald
  hald_na$X1[c(2, 5)] <- NA
  hald_na$Y[7] <- NA
  expect_warning(
    fit <- bas.lm(Y ~ ., data = hald_na, modelprior = uniform()),
    "dropping  3 rows due to missing data"
  )
  ref <- bas.lm(Y ~ ., data = na.omit(hald_na), modelprior = uniform())
  expect_equal(fit$n, 10)
  expect_equal(nrow(fit$X), 10)
  expect_equal(length(fit$Y), 10)
  o <- match_models(fit, ref)
  expect_equal(fit$postprobs[o], ref$postprobs)
  expect_equal(fit$probne0, ref$probne0)

  # downstream methods use the complete cases
  expect_equal(fitted(fit, estimator = "BMA"), fitted(ref, estimator = "BMA"))
  expect_equal(predict(fit, estimator = "BMA", se.fit = TRUE)$se.bma.fit,
               predict(ref, estimator = "BMA", se.fit = TRUE)$se.bma.fit)
  expect_equal(coef(fit)$postmean, coef(ref)$postmean)
  # confint() for BMA simulates from the posterior
  set.seed(1)
  ci_fit <- confint(coef(fit))
  set.seed(1)
  expect_equal(ci_fit, confint(coef(ref)))
  expect_equal(update(fit, newprior = "BIC")$probne0,
               update(ref, newprior = "BIC")$probne0)
  # predictions for new data with complete predictors
  new <- na.omit(hald_na)[1:3, ]
  expect_equal(predict(fit, newdata = new, estimator = "BMA")$fit,
               predict(ref, newdata = new, estimator = "BMA")$fit)
})

test_that("initprobs = 'eplogp' is not available when p >= n", {
  data(bodyfat)
  expect_error(
    bas.lm(Bodyfat ~ ., data = bodyfat[1:10, ], initprobs = "eplogp",
           modelprior = beta.binomial()),
    "Full model is not full rank"
  )
  # marg-eplogp is
  expect_no_error(
    bas.lm(Bodyfat ~ ., data = bodyfat[1:10, ], initprobs = "marg-eplogp",
           modelprior = beta.binomial())
  )
})

test_that("initprobs = 'uniform' and 'Uniform' are the same", {
  data(Hald)
  # with sampling probabilities of 1/2 the order in which models are sampled
  # is random
  set.seed(42)
  lower <- bas.lm(Y ~ ., data = Hald, initprobs = "uniform")
  set.seed(42)
  upper <- bas.lm(Y ~ ., data = Hald, initprobs = "Uniform")
  expect_equal(lower$which, upper$which)
  expect_equal(lower$logmarg, upper$logmarg)
  expect_equal(lower$probne0, upper$probne0)
})
