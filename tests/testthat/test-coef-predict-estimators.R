context("coef and predict for the MPM and BPM")

# GitHub issue #49: coef.bas did not return coefficients for the best
# predictive model, and predict and coef refit the median probability model
# with bas.lm, which failed for bas.glm.  Both now refit the single model
# with extract_model() (GitHub issue #53).

test_that("BPM coefficients align with the BPM variables", {
  data(Hald, package = "BAS")
  hald <- bas.lm(Y ~ ., data = Hald, prior = "ZS-null",
                 modelprior = beta.binomial(1, 1))
  pred_bpm <- predict(hald, estimator = "BPM", se.fit = TRUE)
  coef_bpm <- coef(hald, estimator = "BPM")

  expect_equal(coef_bpm$estimator, "BPM")
  expect_equal(coef_bpm$n.models, 1)
  # nonzero coefficients are exactly the variables in the BPM
  expect_equal(which(coef_bpm$postmean != 0) - 1, pred_bpm$bestmodel)
  expect_equal(coef_bpm$probne0,
               as.numeric(0:(hald$n.vars - 1) %in% pred_bpm$bestmodel))
  # same as the coefficients of the extracted model
  coef_extract <- coef(extract_model(hald, "BPM"))
  expect_equal(coef_bpm$postmean, coef_extract$postmean)
  expect_equal(coef_bpm$postsd, coef_extract$postsd)
  # and the fitted values from the BPM (bas.lm centers the predictors, so
  # the intercept is the mean of Y)
  X <- scale(as.matrix(Hald[, -5]), center = TRUE, scale = FALSE)
  expect_equal(as.vector(pred_bpm$fit),
               as.vector(coef_bpm$postmean[1] + X %*% coef_bpm$postmean[-1]))
  expect_no_error(confint(coef_bpm))
  expect_no_error(print(coef_bpm))
})

test_that("MPM coefficients and predictions for linear models", {
  data(Hald, package = "BAS")
  hald <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                 modelprior = uniform())
  mpm <- which(hald$probne0 > 0.5) - 1
  coef_mpm <- coef(hald, estimator = "MPM")
  expect_equal(which(coef_mpm$postmean != 0) - 1, mpm)
  # BIC: posterior means of the slopes are the least squares estimates and
  # the intercept is the mean of Y, as the predictors are centered
  lm_mpm <- lm(reformulate(hald$namesx[mpm[-1] + 1], "Y"), data = Hald)
  expect_equal(coef_mpm$postmean[mpm + 1], c(mean(Hald$Y), unname(coef(lm_mpm))[-1]))

  pred_mpm <- predict(hald, newdata = Hald[1:5, ], estimator = "MPM",
                      se.fit = TRUE)
  pred_lm <- predict(lm_mpm, newdata = Hald[1:5, ], se.fit = TRUE)
  expect_equal(pred_mpm$estimator, "MPM")
  expect_equal(attr(pred_mpm$fit, "estimator"), "MPM")
  expect_equal(pred_mpm$bestmodel, mpm)
  expect_equal(as.vector(pred_mpm$fit), unname(pred_lm$fit))
  expect_equal(as.vector(pred_mpm$se.fit), unname(pred_lm$se.fit))
  expect_no_error(confint(pred_mpm))
  expect_equal(variable.names(pred_mpm), hald$namesx[mpm + 1])
})

test_that("MPM that is the null model", {
  # previously coef() returned the coefficients of the HPM in this case
  set.seed(53)
  n <- 50
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  d$y <- rnorm(n)
  fit <- bas.lm(y ~ ., data = d, prior = "BIC", modelprior = uniform())
  skip_if(any(fit$probne0[-1] > 0.5))
  coef_mpm <- coef(fit, estimator = "MPM")
  expect_equal(coef_mpm$postmean, c(mean(d$y), 0, 0, 0))
  pred_mpm <- predict(fit, estimator = "MPM", se.fit = TRUE)
  expect_equal(as.vector(pred_mpm$fit), rep(mean(d$y), n))
  expect_equal(as.vector(pred_mpm$se.fit), rep(sd(d$y) / sqrt(n), n))
})

test_that("MPM that was not sampled", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(1)
  crime <- bas.lm(y ~ ., data = UScrime, prior = "BIC",
                  modelprior = uniform(), method = "MCMC",
                  MCMC.iterations = 500)
  mpm <- which(crime$probne0 > 0.5) - 1
  sampled <- any(vapply(crime$which, function(m) identical(m, mpm),
                        logical(1)))
  skip_if(sampled)
  coef_mpm <- coef(crime, estimator = "MPM")
  expect_equal(which(coef_mpm$postmean != 0) - 1, mpm)
  lm_mpm <- lm(reformulate(crime$namesx[mpm[-1] + 1], "y"), data = UScrime)
  expect_equal(coef_mpm$postmean[mpm + 1],
               c(mean(UScrime$y), unname(coef(lm_mpm))[-1]))
  expect_equal(as.vector(predict(crime, estimator = "MPM")$fit),
               unname(fitted(lm_mpm)))
})

test_that("MPM and BPM for GLMs agree with glm", {
  data(Pima.tr, package = "MASS")
  pima <- bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                  betaprior = bic.prior(), family = binomial(),
                  modelprior = uniform())
  newdata <- Pima.tr[1:10, ]
  for (estimator in c("MPM", "BPM")) {
    coef_est <- coef(pima, estimator = estimator)
    bestmodel <- which(coef_est$probne0 == 1) - 1
    if (estimator == "MPM") {
      expect_equal(bestmodel, which(pima$probne0 > 0.5) - 1)
    } else {
      expect_equal(bestmodel, predict(pima, estimator = "BPM")$bestmodel)
    }
    glm_est <- glm(reformulate(pima$namesx[bestmodel[-1] + 1], "type"),
                   data = Pima.tr, family = binomial())
    expect_equal(coef_est$postmean[bestmodel + 1], unname(coef(glm_est)),
                 tolerance = 1e-6)
    expect_equal(coef_est$postsd[bestmodel + 1],
                 unname(sqrt(diag(vcov(glm_est)))), tolerance = 1e-4)

    for (type in c("link", "response")) {
      pred <- predict(pima, newdata = newdata, estimator = estimator,
                      type = type, se.fit = TRUE)
      # predict chooses the BPM using the fitted values at newdata, which
      # may differ from the BPM for the data used in fitting
      glm_pred_model <- glm(
        reformulate(pima$namesx[pred$bestmodel[-1] + 1], "type"),
        data = Pima.tr, family = binomial()
      )
      pred_glm <- predict(glm_pred_model, newdata = newdata, type = type,
                          se.fit = TRUE)
      expect_equal(as.vector(pred$fit), unname(pred_glm$fit),
                   tolerance = 1e-6)
      expect_equal(as.vector(pred$se.fit), unname(pred_glm$se.fit),
                   tolerance = 1e-4)
    }
    ci <- confint(predict(pima, newdata = newdata, estimator = estimator,
                          type = "response", se.fit = TRUE), parm = "mean")
    expect_true(all(ci[, 1:2] >= 0 & ci[, 1:2] <= 1))
  }
})

test_that("MPM when the model was fit inside a function", {
  # the data are found in the environment of the formula
  fit_local <- function() {
    hald_local <- local({
      data(Hald, package = "BAS", envir = environment())
      Hald
    })
    bas.lm(Y ~ ., data = hald_local, prior = "BIC", modelprior = uniform())
  }
  fit <- fit_local()
  expect_false(exists("hald_local"))
  coef_mpm <- coef(fit, estimator = "MPM")
  expect_equal(which(coef_mpm$postmean != 0) - 1,
               which(fit$probne0 > 0.5) - 1)
  expect_no_error(predict(fit, estimator = "MPM", se.fit = TRUE))
  expect_no_error(coef(fit, estimator = "BPM"))
})

test_that("unknown estimators give an error", {
  data(Hald, package = "BAS")
  hald <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  expect_error(coef(hald, estimator = "XYZ"), "Estimator must be one of")
})

test_that("BPM for newdata or for the data used in fitting (bpm argument)", {
  data(Pima.tr, package = "MASS")
  data(Pima.te, package = "MASS")
  pima <- bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                  betaprior = bic.prior(), family = binomial(),
                  modelprior = uniform())
  newdata <- Pima.tr[1:10, ]
  bpm_insample <- predict(pima, estimator = "BPM")$bestmodel

  for (type in c("link", "response")) {
    pred_new <- predict(pima, newdata = newdata, estimator = "BPM",
                        type = type, se.fit = TRUE)
    pred_default <- predict(pima, newdata = newdata, estimator = "BPM",
                            type = type, se.fit = TRUE, bpm = "newdata")
    expect_equal(pred_new$fit, pred_default$fit)

    pred_in <- predict(pima, newdata = newdata, estimator = "BPM",
                       type = type, se.fit = TRUE, bpm = "insample")
    expect_equal(pred_in$estimator, "BPM")
    expect_equal(attr(pred_in$fit, "estimator"), "BPM")
    expect_equal(pred_in$bestmodel, bpm_insample)
    # same model as coef() and extract_model()
    expect_equal(which(coef(pima, estimator = "BPM")$probne0 == 1) - 1,
                 pred_in$bestmodel)
    pred_extract <- predict(extract_model(pima, "BPM"), newdata = newdata,
                            type = type, se.fit = TRUE)
    expect_equal(as.vector(pred_in$fit), as.vector(pred_extract$fit))
    expect_equal(as.vector(pred_in$se.fit),
                 as.vector(pred_extract$se.bma.fit))
    # and glm for that model
    glm_bpm <- glm(reformulate(pima$namesx[bpm_insample[-1] + 1], "type"),
                   data = Pima.tr, family = binomial())
    pred_glm <- predict(glm_bpm, newdata = newdata, type = type,
                        se.fit = TRUE)
    expect_equal(as.vector(pred_in$fit), unname(pred_glm$fit),
                 tolerance = 1e-6)
    expect_equal(as.vector(pred_in$se.fit), unname(pred_glm$se.fit),
                 tolerance = 1e-4)
  }
  # for these data the BPM for newdata differs from the BPM in sample
  expect_false(identical(
    predict(pima, newdata = newdata, estimator = "BPM")$bestmodel,
    bpm_insample
  ))

  # without newdata the two are the same
  expect_equal(
    predict(pima, estimator = "BPM", bpm = "insample")$fit,
    predict(pima, estimator = "BPM", bpm = "newdata")$fit
  )

  # linear models and the top models
  data(Hald, package = "BAS")
  hald <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  pred_in <- predict(hald, newdata = Hald[1:3, ], estimator = "BPM",
                     bpm = "insample", se.fit = TRUE)
  expect_equal(pred_in$bestmodel, predict(hald, estimator = "BPM")$bestmodel)
  pred_top <- predict(hald, newdata = Hald[1:3, ], estimator = "BPM",
                      bpm = "insample", top = 3)
  expect_equal(pred_top$bestmodel,
               predict(hald, estimator = "BPM", top = 3)$bestmodel)
  expect_no_error(confint(pred_in))

  expect_error(predict(hald, newdata = Hald[1:3, ], estimator = "BPM",
                       bpm = "other"), "should be one of")
})
