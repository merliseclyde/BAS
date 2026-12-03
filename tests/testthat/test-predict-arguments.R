# Argument checks in predict.bas and the dispersion used for the standard
# errors of GLMs with an estimated dispersion (Gamma; bas.glm() does not
# implement the Gaussian family) (GitHub issue #117)

test_that("predict checks the estimator and newdata", {
  data(Hald)
  hald <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  expect_error(predict(hald, estimator = "median"),
               "Estimator must be one of")
  expect_error(predict(hald, newdata = as.matrix(Hald[, -5])),
               "please supply newdata as a data frame")
  expect_error(predict(hald, newdata = unlist(Hald[1, -5])),
               "please supply newdata as a data frame")
})

test_that("standard errors for Gamma GLMs use the Pearson dispersion", {
  data(Hald)
  # bas.glm() implements the Gamma family with the log link only
  for (family in list(Gamma(link = "log"))) {
    fit <- bas.glm(Y ~ ., data = Hald, family = family, betaprior = bic.prior(),
                   modelprior = uniform(), method = "BAS")
    pred <- predict(fit, newdata = Hald, estimator = "HPM", type = "link",
                    se.fit = TRUE)
    hpm <- fit$which[[which.max(fit$postprobs)]]
    vars <- names(Hald)[-5][hpm[-1]]
    ref <- glm(reformulate(vars, "Y"), data = Hald, family = family)
    ref_pred <- predict(ref, newdata = Hald, type = "link", se.fit = TRUE)
    expect_equal(as.vector(pred$fit), unname(ref_pred$fit), tolerance = 1e-6,
                 label = family$family)
    expect_equal(as.vector(pred$se.fit), unname(ref_pred$se.fit),
                 tolerance = 1e-6, label = family$family)
  }
})

test_that("a saturated model with estimated dispersion has NaN standard errors", {
  data(Hald)
  small <- Hald[1:5, ]
  fit <- bas.glm(Y ~ ., data = small, family = Gamma(link = "log"),
                 betaprior = bic.prior(), modelprior = uniform(),
                 method = "BAS")
  full <- which(vapply(fit$which, length, 0) == 5)
  expect_length(full, 1)
  # the full model has no residual degrees of freedom
  sf <- BAS:::.scale.fit(fit$which[[full]], full, cbind(1, as.matrix(small[, 1:4])),
                         BAS:::.Xold.centered(fit), fit)
  expect_true(is.nan(sf$dispersion))
})
