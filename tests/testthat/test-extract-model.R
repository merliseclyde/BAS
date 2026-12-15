context("extract_model")

# GitHub issue #53: return a BAS object for a single model (HPM, MPM, BPM or
# a model given by a formula, names or a vector) for use with other methods

test_that("HPM, MPM and BPM for linear models", {
  data(Hald, package = "BAS")
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                     modelprior = uniform())

  for (estimator in c("HPM", "MPM", "BPM")) {
    pred <- predict(hald_bic, estimator = estimator, se.fit = TRUE)
    best <- extract_model(hald_bic, estimator)

    expect_is(best, "bas")
    expect_equal(best$estimator, estimator)
    expect_length(best$which, 1)
    expect_equal(best$which[[1]], pred$bestmodel)
    expect_equal(best$probne0,
                 as.numeric(0:(hald_bic$n.vars - 1) %in% pred$bestmodel))
    expect_equal(best$probne0.bma, hald_bic$probne0)

    # predictions from the single model agree with the estimator
    pred_best <- predict(best, se.fit = TRUE)
    expect_equal(as.vector(pred_best$fit), as.vector(pred$fit))
    # se.fit is the scale of the t (df), se.bma.fit the standard deviation
    df <- pred$df
    expect_equal(as.vector(pred_best$se.bma.fit),
                 as.vector(pred$se.fit) * sqrt(df / (df - 2)))
  }

  # coefficients agree with coef(..., estimator = )
  for (estimator in c("HPM", "MPM")) {
    coef_best <- coef(extract_model(hald_bic, estimator))
    coef_est <- coef(hald_bic, estimator = estimator)
    expect_equal(coef_best$postmean, coef_est$postmean)
    expect_equal(coef_best$postsd, coef_est$postsd)
    expect_no_error(confint(coef_best))
  }

  # same as refitting by hand
  mpm <- as.numeric(hald_bic$probne0 > 0.5)
  hald_mpm_manual <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                            modelprior = uniform(), n.models = 1,
                            initial_model = mpm)
  hald_mpm <- extract_model(hald_bic, "MPM")
  expect_equal(hald_mpm$mle, hald_mpm_manual$mle)
  expect_equal(hald_mpm$logmarg, hald_mpm_manual$logmarg)
  expect_equal(hald_mpm$call$n.models, 1L)
  expect_no_error(summary(hald_mpm))
})

test_that("models given by a formula, names or indicators", {
  data(Hald, package = "BAS")
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                     modelprior = uniform())
  ref <- extract_model(hald_bic, c(1, 1, 1, 0, 1))
  expect_equal(ref$which[[1]], c(0, 1, 2, 4))
  for (model in list(~ X1 + X2 + X4, Y ~ X1 + X2 + X4,
                     c("X1", "X2", "X4"), c("Intercept", "X1", "X2", "X4"),
                     c(TRUE, TRUE, TRUE, FALSE, TRUE),
                     c(0, 1, 1, 0, 1))) {
    best <- extract_model(hald_bic, model)
    expect_equal(best$which, ref$which)
    expect_equal(best$mle, ref$mle)
    expect_null(best$estimator)
  }

  # null model
  null_model <- extract_model(hald_bic, ~ 1)
  expect_equal(null_model$which[[1]], 0)
  expect_equal(null_model$mle[[1]], mean(Hald$Y))

  # errors
  expect_error(extract_model(hald_bic, ~ X1 + X5), "not found in the data")
  expect_error(extract_model(hald_bic, "X5"), "not columns")
  expect_error(extract_model(hald_bic, c(1, 1, 0)), "model must be")
  expect_error(extract_model(hald_bic, 2), "model must be")
  expect_error(extract_model(lm(Y ~ ., data = Hald)), "class 'bas'")
})

test_that("factors, interactions, weights and include.always", {
  data(bodyfat, package = "BAS")
  bodyfat$age_group <- cut(bodyfat$Age, c(0, 35, 50, 100))
  bodyfat$w <- seq(1, 2, length = nrow(bodyfat))
  fit <- bas.lm(Bodyfat ~ Abdomen * Weight + age_group,
                data = bodyfat, weights = w, prior = "BIC",
                modelprior = uniform(), include.always = ~ Abdomen)
  best <- extract_model(fit, ~ Abdomen + age_group)
  expect_equal(fit$namesx[best$which[[1]] + 1],
               c("Intercept", "Abdomen", "age_group(35,50]",
                 "age_group(50,100]"))
  lm_fit <- lm(Bodyfat ~ Abdomen + age_group, data = bodyfat, weights = w)
  expect_equal(best$mle[[1]][-1], unname(coef(lm_fit))[-1])
  expect_equal(best$mle.se[[1]][-1], unname(sqrt(diag(vcov(lm_fit))))[-1])

  expect_equal(extract_model(fit, ~ Abdomen * Weight)$which[[1]],
               match(c("Intercept", "Abdomen", "Weight", "Abdomen:Weight"),
                     fit$namesx) - 1)
  expect_error(extract_model(fit, ~ Weight), "include.always")

  # interactions with force.heredity
  fit_h <- bas.lm(Bodyfat ~ Abdomen * Weight, data = bodyfat,
                  prior = "BIC", modelprior = uniform(),
                  force.heredity = TRUE)
  expect_equal(length(extract_model(fit_h, ~ Abdomen * Weight)$which[[1]]), 4)
  # bas.lm warns and fits the null model instead
  expect_error(suppressWarnings(extract_model(fit_h, c("Abdomen:Weight"))),
               "did not return the requested model")
})

test_that("HPM, MPM and BPM for GLMs", {
  data(Pima.tr, package = "MASS")
  pima_bas <- bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                      betaprior = bic.prior(), family = binomial(),
                      modelprior = uniform())
  for (estimator in c("HPM", "MPM", "BPM")) {
    best <- extract_model(pima_bas, estimator)
    expect_is(best, "basglm")
    if (estimator == "MPM") {
      bestmodel <- which(pima_bas$probne0 > 0.5) - 1
    } else {
      pred <- predict(pima_bas, estimator = estimator, type = "response",
                      se.fit = TRUE)
      bestmodel <- pred$bestmodel
      pred_best <- predict(best, type = "response", se.fit = TRUE)
      expect_equal(as.vector(pred_best$fit), as.vector(pred$fit),
                   tolerance = 1e-6)
      expect_equal(as.vector(pred_best$se.bma.fit), as.vector(pred$se.fit),
                   tolerance = 1e-6)
    }
    expect_equal(best$which[[1]], bestmodel)

    # agrees with glm under the BIC prior
    vars <- pima_bas$namesx[bestmodel[-1] + 1]
    glm_fit <- glm(reformulate(vars, "type"), data = Pima.tr,
                   family = binomial())
    expect_equal(coef(best)$postmean[bestmodel + 1], unname(coef(glm_fit)),
                 tolerance = 1e-6)
    pred_glm <- predict(glm_fit, type = "response", se.fit = TRUE)
    pred_best <- predict(best, type = "response", se.fit = TRUE)
    expect_equal(as.vector(pred_best$fit), unname(pred_glm$fit),
                 tolerance = 1e-6)
    expect_equal(as.vector(pred_best$se.bma.fit), unname(pred_glm$se.fit),
                 tolerance = 1e-4)
  }
  # MCMC objects
  set.seed(1)
  pima_mcmc <- bas.glm(type ~ ., data = Pima.tr, method = "MCMC",
                       betaprior = bic.prior(), family = binomial(),
                       modelprior = uniform())
  best <- extract_model(pima_mcmc, "MPM")
  expect_equal(best$which[[1]], which(pima_mcmc$probne0 > 0.5) - 1)
  expect_equal(best$call$method, "BAS")
})
