# Prediction intervals and standard errors for bas.glm() on the response
# scale, by simulation from the approximate posterior (GitHub issue #117)

pima_fit <- function() {
  data(Pima.tr, package = "MASS")
  bas.glm(type ~ ., data = Pima.tr, family = binomial(),
          betaprior = bic.prior(), modelprior = uniform(), method = "BAS")
}

test_that("binomial and Poisson use the normal; Gamma uses t", {
  data(Pima.te, package = "MASS")
  fit <- pima_fit()
  pred <- predict(fit, newdata = Pima.te[1:5, ], estimator = "HPM",
                  type = "link", se.fit = TRUE)
  expect_equal(pred$df, Inf)
  ci <- confint(pred, parm = "mean")
  expect_equal(unclass(ci)[, 1], as.vector(pred$fit) - qnorm(0.975) * pred$se.fit,
               check.attributes = FALSE)

  data(Hald)
  gfit <- bas.glm(Y ~ ., data = Hald, family = Gamma(link = "log"),
                  betaprior = bic.prior(), modelprior = uniform(),
                  method = "BAS")
  gpred <- predict(gfit, newdata = Hald[1:3, ], estimator = "HPM",
                   type = "link", se.fit = TRUE)
  expect_true(is.finite(gpred$df))
  ci <- confint(gpred, parm = "mean")
  expect_equal(unclass(ci)[, 1],
               as.vector(gpred$fit) - qt(0.975, gpred$df) * gpred$se.fit,
               check.attributes = FALSE)
})

test_that("new observations are only defined on the response scale", {
  data(Pima.te, package = "MASS")
  fit <- pima_fit()
  pred <- predict(fit, newdata = Pima.te[1:5, ], type = "link", se.fit = TRUE)
  expect_null(pred$se.pred)
  expect_null(pred$se.bma.pred)
  expect_error(confint(pred, parm = "pred"), "scale of the response")
  expect_error(confint(pred, parm = "median"), "parm must be")
  # no standard errors
  expect_warning(out <- confint(predict(fit, newdata = Pima.te[1:5, ])),
                 "does not have")
  expect_null(out)
})

test_that("BMA intervals for probabilities have the right posterior probability", {
  data(Pima.te, package = "MASS")
  fit <- pima_fit()
  pred <- predict(fit, newdata = Pima.te[1:5, ], se.fit = TRUE)
  set.seed(1)
  ci <- confint(pred, parm = "mean", nsim = 20000)
  lo <- unclass(ci)[, 1]
  hi <- unclass(ci)[, 2]
  # probability of the interval under the mixture of normal posteriors for
  # the linear predictor
  link <- predict(fit, newdata = Pima.te[1:5, ], type = "link", se.fit = TRUE)
  prob <- vapply(1:5, function(j) {
    sum(link$postprobs * (pnorm((qlogis(hi[j]) - link$Ypred[, j]) / link$se.fit[, j]) -
                            pnorm((qlogis(lo[j]) - link$Ypred[, j]) / link$se.fit[, j])))
  }, 0)
  expect_equal(prob, rep(0.95, 5), tolerance = 0.01)
  expect_true(all(lo < pred$fit & pred$fit < hi))
})

test_that("prediction intervals for binary and binomial observations", {
  data(Pima.te, package = "MASS")
  fit <- pima_fit()
  set.seed(2)
  for (estimator in c("BMA", "HPM")) {
    pred <- predict(fit, newdata = Pima.te[1:20, ], estimator = estimator,
                    se.fit = TRUE)
    ci <- confint(pred, parm = "pred")
    expect_true(all(unclass(ci)[, 1:2] %in% c(0, 1)))
    # {1} or {0} only when that outcome has probability above 0.95
    p <- as.vector(pred$fit)
    expect_true(all(ci[p > 0.96, 1] == 1))
    expect_true(all(ci[p < 0.04, 2] == 0))
    expect_true(all(ci[p > 0.06 & p < 0.94, 1] == 0 &
                      ci[p > 0.06 & p < 0.94, 2] == 1))
  }
  # 20 trials: proportions in multiples of 1/20 with probability >= 0.95
  pred <- predict(fit, newdata = Pima.te[1:5, ], estimator = "HPM",
                  se.fit = TRUE, weights = 20)
  ci <- confint(pred, parm = "pred", nsim = 20000)
  expect_equal(unclass(ci)[, 1:2] * 20, round(unclass(ci)[, 1:2] * 20),
               check.attributes = FALSE)
  # coverage under the approximate posterior predictive distribution
  link <- predict(fit, newdata = Pima.te[1:5, ], estimator = "HPM",
                  type = "link", se.fit = TRUE)
  z <- qnorm(ppoints(2000))
  cover <- vapply(1:5, function(j) {
    mu <- plogis(link$fit[j] + z * link$se.fit[j])
    mean(pbinom(ci[j, 2] * 20, 20, mu) - pbinom(ci[j, 1] * 20 - 1, 20, mu))
  }, 0)
  expect_true(all(cover >= 0.94))
  expect_error(predict(fit, newdata = Pima.te[1:5, ], weights = c(1, 2)),
               "one value for each prediction")
  # in-sample predictions use the weights from the fit
  expect_equal(predict(fit, se.fit = TRUE)$weights, fit$weights)
})

test_that("prediction intervals for Poisson and Gamma observations", {
  set.seed(3)
  d <- data.frame(x = rnorm(60), z = rnorm(60))
  d$y <- rpois(60, exp(1 + 0.5 * d$x))
  fit <- bas.glm(y ~ ., data = d, family = poisson(), betaprior = bic.prior(),
                 modelprior = uniform(), method = "BAS")
  pred <- predict(fit, newdata = d[1:5, ], se.fit = TRUE)
  ci <- confint(pred, parm = "pred", nsim = 20000)
  expect_true(all(unclass(ci)[, 1:2] == round(unclass(ci)[, 1:2])))
  expect_true(all(ci[, 1] <= pred$fit & pred$fit <= ci[, 2]))
  link <- predict(fit, newdata = d[1:5, ], type = "link", se.fit = TRUE)
  z <- qnorm(ppoints(2000))
  cover <- vapply(1:5, function(j) {
    sum(link$postprobs * vapply(seq_along(link$postprobs), function(m) {
      mu <- exp(link$Ypred[m, j] + z * link$se.fit[m, j])
      mean(ppois(ci[j, 2], mu) - ppois(ci[j, 1] - 1, mu))
    }, 0))
  }, 0)
  expect_true(all(cover >= 0.94))

  data(Hald)
  gfit <- bas.glm(Y ~ ., data = Hald, family = Gamma(link = "log"),
                  betaprior = bic.prior(), modelprior = uniform(),
                  method = "BAS")
  gpred <- predict(gfit, newdata = Hald[1:3, ], se.fit = TRUE,
                   estimator = "HPM")
  set.seed(4)
  ci <- confint(gpred, parm = "pred", nsim = 20000)
  ci_mean <- confint(gpred, parm = "mean")
  expect_true(all(ci[, 1] < ci_mean[, 1] & ci_mean[, 2] < ci[, 2]))
  # about +/- 1.96 predictive standard deviations
  expect_equal(unname(ci[, 2] - ci[, 1]) / (2 * qnorm(0.975) * gpred$se.pred),
               rep(1, 3), tolerance = 0.1)
})

test_that("se.pred summarizes the predictive distribution", {
  data(Pima.te, package = "MASS")
  fit <- pima_fit()
  pred <- predict(fit, newdata = Pima.te[1:5, ], estimator = "HPM",
                  se.fit = TRUE, weights = 4)
  mu <- as.vector(pred$fit)
  expect_equal(pred$se.pred^2, pred$se.fit^2 + mu * (1 - mu) / 4)
  bma <- predict(fit, newdata = Pima.te[1:5, ], se.fit = TRUE)
  probs <- plogis(bma$link$Ypred)
  var_pred <- as.vector(bma$postprobs %*% (bma$se.fit^2 + probs * (1 - probs))) +
    as.vector(bma$postprobs %*% sweep(probs, 2, bma$fit)^2)
  expect_equal(bma$se.bma.pred^2, var_pred)

  data(Hald)
  gfit <- bas.glm(Y ~ ., data = Hald, family = Gamma(link = "log"),
                  betaprior = bic.prior(), modelprior = uniform(),
                  method = "BAS")
  gpred <- predict(gfit, newdata = Hald[1:3, ], estimator = "HPM",
                   se.fit = TRUE)
  mu <- as.vector(gpred$fit)
  expect_equal(gpred$se.pred^2, gpred$se.fit^2 + gpred$dispersion * mu^2)
})

test_that("HPD sets for discrete draws", {
  x <- cbind(c(rep(0, 97), rep(1, 3)), c(rep(0, 50), rep(1, 50)),
             c(rep(2, 60), rep(3, 30), rep(9, 10)))
  hpd <- BAS:::.HPDdiscrete(x, prob = 0.95)
  expect_equal(unname(hpd), rbind(c(0, 0), c(0, 1), c(2, 9)))
  expect_equal(unname(BAS:::.HPDdiscrete(x, prob = 0.9)),
               rbind(c(0, 0), c(0, 1), c(2, 3)))
})
