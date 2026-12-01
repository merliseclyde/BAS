context("importance.sampling")

# GitHub issue #110: importance sampling is only implemented for
# method = "AMCMC".  With other methods, models with a sampling probability
# of zero were dropped after sampling (the initial model for "BAS", every
# model for "MCMC"); importance.sampling is now ignored with a warning.

test_that("importance.sampling is ignored for methods other than AMCMC", {
  data(Hald, package = "BAS")
  for (method in c("BAS", "MCMC", "MCMC+BAS", "deterministic")) {
    for (GROW in c(TRUE, FALSE)) {
      set.seed(1)
      expect_warning(
        fit_is <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = method,
                         GROW = GROW, importance.sampling = TRUE),
        "only used with method = \"AMCMC\""
      )
      set.seed(1)
      fit <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = method,
                    GROW = GROW)
      expect_equal(fit_is$which, fit$which)
      expect_equal(fit_is$postprobs, fit$postprobs)
      expect_equal(fit_is$probne0, fit$probne0)
    }
  }
})

test_that("BAS keeps the initial model with importance.sampling = TRUE", {
  data(Hald, package = "BAS")
  fit <- suppressWarnings(
    bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "BAS",
           importance.sampling = TRUE)
  )
  expect_equal(fit$n.models, 16)
  expect_true(list(0) %in% fit$which)
  for (k in c(1, 2, 4)) {
    fit <- suppressWarnings(
      bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "BAS",
             importance.sampling = TRUE, n.models = k,
             initial_model = c(1, 1, 0, 0, 0))
    )
    expect_length(fit$which, k)
    expect_equal(fit$which[[1]], c(0, 1))
  }
})

test_that("AMCMC with importance sampling", {
  # models that AMCMC did not sample by importance sampling (zero sampling
  # probability) are dropped; n.models and df were not updated, so that df
  # had the wrong length with a warning
  data(Hald, package = "BAS")
  for (GROW in c(TRUE, FALSE)) {
    set.seed(1)
    expect_silent(
      fit <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "AMCMC",
                    GROW = GROW, importance.sampling = TRUE,
                    MCMC.iterations = 500)
    )
    expect_true(all(fit$sampleprobs > 0))
    expect_equal(sum(fit$postprobs), 1)
    expect_equal(fit$n.models, length(fit$which))
    expect_length(fit$df, fit$n.models)
  }
})

test_that("MCMC with models of zero prior probability", {
  # n.models and df also stay consistent when models with prior
  # probability zero are dropped (GitHub issue #74)
  data(bodyfat, package = "BAS")
  set.seed(1)
  fit <- bas.lm(Bodyfat ~ ., data = bodyfat, method = "MCMC",
                modelprior = tr.poisson(2, 3), MCMC.iterations = 2000)
  expect_true(all(fit$priorprobs > 0))
  expect_equal(fit$n.models, length(fit$which))
  expect_length(fit$df, fit$n.models)
})
