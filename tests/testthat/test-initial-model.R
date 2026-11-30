context("initial_model and method = 'deterministic'")

# GitHub issue #42: the argument bestmodel is renamed initial_model, the model
# used to start sampling; method = "deterministic" does not use it, and its
# first model includes the variables with initprobs greater than 0.5

test_that("initial_model and bestmodel give the same results", {
  data(Hald, package = "BAS")
  start <- c(1, 1, 1, 0, 0)

  # a single model with method = "BAS"
  fit_new <- bas.lm(Y ~ ., data = Hald, prior = "BIC", n.models = 1,
                    initial_model = start)
  expect_equal(fit_new$which, list(c(0, 1, 2)))
  fit_old <- suppressWarnings(
    bas.lm(Y ~ ., data = Hald, prior = "BIC", n.models = 1,
           bestmodel = start)
  )
  expect_equal(fit_old$which, fit_new$which)
  expect_equal(fit_old$mle, fit_new$mle)

  # starting state of the MCMC sampler
  set.seed(42)
  mcmc_new <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "MCMC",
                     MCMC.iterations = 500, initial_model = start)
  set.seed(42)
  mcmc_old <- suppressWarnings(
    bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "MCMC",
           MCMC.iterations = 500, bestmodel = start)
  )
  expect_equal(mcmc_new$which[[1]], c(0, 1, 2))
  expect_equal(mcmc_old$which, mcmc_new$which)
  expect_equal(mcmc_old$probne0, mcmc_new$probne0)

  data(Pima.tr, package = "MASS")
  glm_start <- c(1, 1, 1, 0, 0, 1, 1, 1)
  set.seed(42)
  glm_new <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                     betaprior = bic.prior(), method = "MCMC",
                     MCMC.iterations = 500, initial_model = glm_start)
  set.seed(42)
  glm_old <- suppressWarnings(
    bas.glm(type ~ ., data = Pima.tr, family = binomial(),
            betaprior = bic.prior(), method = "MCMC",
            MCMC.iterations = 500, bestmodel = glm_start)
  )
  expect_equal(glm_new$which[[1]], which(glm_start == 1) - 1)
  expect_equal(glm_old$which, glm_new$which)
})

test_that("bestmodel is deprecated", {
  data(Hald, package = "BAS")
  lifecycle::expect_deprecated(
    bas.lm(Y ~ ., data = Hald, prior = "BIC", n.models = 1,
           bestmodel = c(1, 1, 0, 0, 0)),
    "initial_model"
  )
  data(Pima.tr, package = "MASS")
  lifecycle::expect_deprecated(
    bas.glm(type ~ ., data = Pima.tr, family = binomial(),
            betaprior = bic.prior(), n.models = 1, method = "BAS",
            bestmodel = rep(1, 8)),
    "initial_model"
  )
  # no deprecation warning without bestmodel
  expect_silent(
    bas.lm(Y ~ ., data = Hald, prior = "BIC", n.models = 1,
           initial_model = c(1, 1, 0, 0, 0))
  )
  expect_error(
    suppressWarnings(
      bas.lm(Y ~ ., data = Hald, prior = "BIC", n.models = 1,
             bestmodel = c(1, 1, 0, 0, 0), initial_model = c(1, 1, 0, 0, 0))
    ),
    "rather than both"
  )
  expect_error(
    suppressWarnings(
      bas.glm(type ~ ., data = Pima.tr, family = binomial(),
              bestmodel = rep(1, 8), initial_model = rep(1, 8))
    ),
    "rather than both"
  )
})

test_that("include.always and force.heredity with initial_model", {
  data(Hald, package = "BAS")
  fit <- bas.lm(Y ~ ., data = Hald, prior = "BIC", n.models = 1,
                initial_model = c(1, 1, 0, 0, 0), include.always = ~ X4)
  expect_equal(fit$which, list(c(0, 1, 4)))

  data(ToothGrowth)
  # columns: (Intercept), suppVC, dose, suppVC:dose
  expect_warning(
    fit_h <- bas.lm(len ~ supp * dose, data = ToothGrowth, n.models = 1,
                    initial_model = c(1, 0, 0, 1), force.heredity = TRUE),
    "initial_model violates heredity"
  )
  expect_equal(fit_h$which, list(0))
})

test_that("deterministic: first model has the variables with initprobs > 0.5", {
  data(Hald, package = "BAS")
  # Uniform initprobs (all 0.5): the null model, as with method = "BAS"
  det1 <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                 method = "deterministic", n.models = 1)
  expect_equal(det1$which, list(0))
  # eplogp is at least 0.5, and greater than 0.5 only for X1 in these data
  det1 <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                 method = "deterministic", n.models = 1, initprobs = "eplogp")
  expect_equal(det1$which, list(c(0, 1)))
  # given initprobs: the models in order of their probability
  det4 <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                 method = "deterministic", n.models = 4,
                 initprobs = c(1, 0.9, 0.2, 0.6, 0.4))
  expect_equal(det4$which,
               list(c(0, 1, 3), c(0, 1, 3, 4), c(0, 1), c(0, 1, 4)))

  data(Pima.tr, package = "MASS")
  det1 <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                  method = "deterministic", n.models = 1)
  expect_equal(det1$which, list(0))
  det1 <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                  method = "deterministic", n.models = 1,
                  initprobs = c(1, .9, .9, .1, .1, .7, .3, .6))
  expect_equal(det1$which, list(c(0, 1, 2, 5, 7)))
})

test_that("deterministic: initial_model is not used, with a warning", {
  data(Hald, package = "BAS")
  det <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                method = "deterministic", n.models = 1)
  expect_warning(
    det_init <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                       method = "deterministic", n.models = 1,
                       initial_model = c(1, 1, 1, 0, 0)),
    "not used with method = \"deterministic\""
  )
  expect_equal(det_init$which, det$which)
  # also when the old name is used (deprecation warning turned off)
  local({
    op <- options(lifecycle_verbosity = "quiet")
    on.exit(options(op))
    expect_warning(
      bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "deterministic",
             n.models = 1, bestmodel = c(1, 1, 1, 0, 0)),
      "not used with method = \"deterministic\""
    )
  })

  data(Pima.tr, package = "MASS")
  expect_warning(
    bas.glm(type ~ ., data = Pima.tr, family = binomial(),
            method = "deterministic", n.models = 1,
            initial_model = rep(1, 8)),
    "not used with method = \"deterministic\""
  )
})

test_that("deterministic enumeration of all models agrees with BAS", {
  data(Hald, package = "BAS")
  det <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
                method = "deterministic")
  bas <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "BAS")
  expect_equal(det$n.models, 16)
  expect_equal(det$probne0, bas$probne0)
  expect_equal(sort(det$logmarg), sort(bas$logmarg))
})

test_that("extract_model uses initial_model for objects fit with bestmodel", {
  data(Hald, package = "BAS")
  fit <- suppressWarnings(
    bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "MCMC",
           MCMC.iterations = 500, bestmodel = c(1, 1, 1, 0, 0))
  )
  mpm <- extract_model(fit, "MPM")
  expect_null(mpm$call$bestmodel)
  expect_equal(mpm$which[[1]], which(fit$probne0 > 0.5) - 1)
})
