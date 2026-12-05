context("cache of fitted models in bas.glm MCMC")

# the cache of log marginal likelihoods (src/model_cache.c) should change
# only the run time, not the chain or the results

pima <- MASS::Pima.tr

fit_cache <- function(method, cache, prior = bic.prior(), thin = 1) {
  set.seed(42)
  bas.glm(type ~ ., data = pima, family = binomial(), method = method,
          MCMC.iterations = 2000, betaprior = prior, thin = thin,
          MCMC.cache = cache)
}

same_fit <- function(a, b) {
  expect_identical(a$which, b$which)
  expect_identical(a$freq, b$freq)
  expect_equal(a$logmarg, b$logmarg, tolerance = 1e-6)
  expect_equal(a$probne0.MCMC, b$probne0.MCMC)
  expect_equal(a$mle, b$mle, tolerance = 1e-6)
}

test_that("MCMC gives the same chain with and without the cache", {
  same_fit(fit_cache("MCMC", 0), fit_cache("MCMC", 100))
  same_fit(fit_cache("MCMC", 0, CCH(1, 2, 0)),
           fit_cache("MCMC", 100, CCH(1, 2, 0)))
  # accepted models that are not stored because of thinning go in the cache
  same_fit(fit_cache("MCMC", 0, thin = 3), fit_cache("MCMC", 100, thin = 3))
  # a cache too small to hold all the models stops adding to it
  same_fit(fit_cache("MCMC", 0), fit_cache("MCMC", 0.0005))
})

test_that("MCMC+BAS gives the same results with and without the cache", {
  same_fit(fit_cache("MCMC+BAS", 0), fit_cache("MCMC+BAS", 100))
})

test_that("MCMC.cache must be a non-negative number", {
  expect_error(fit_cache("MCMC", -1), "MCMC.cache")
  expect_error(fit_cache("MCMC", NA), "MCMC.cache")
  expect_error(fit_cache("MCMC", "a"), "MCMC.cache")
})
