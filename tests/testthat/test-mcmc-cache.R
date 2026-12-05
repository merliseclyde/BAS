context("hash table of models in the MCMC samplers")

# the hash table (src/model_cache.c) that finds the stored models and keeps
# the log marginal likelihoods of models fit but not stored should change
# only the run time and memory, not the chain or the results

pima <- MASS::Pima.tr

fit_cache <- function(method, cache, prior = bic.prior(), thin = 1) {
  set.seed(42)
  bas.glm(type ~ ., data = pima, family = binomial(), method = method,
          MCMC.iterations = 2000, betaprior = prior, thin = thin,
          MCMC.cache = cache)
}

fit_lm <- function(cache, thin = 1, ...) {
  set.seed(42)
  bas.lm(log(y) ~ ., data = UScrime, method = "MCMC",
         MCMC.iterations = 5000, prior = "g-prior", alpha = 47,
         thin = thin, MCMC.cache = cache, ...)
}

same_fit <- function(a, b) {
  expect_identical(a$which, b$which)
  expect_identical(a$freq, b$freq)
  expect_equal(a$logmarg, b$logmarg, tolerance = 1e-6)
  expect_equal(a$probne0.MCMC, b$probne0.MCMC)
  expect_equal(a$mle, b$mle, tolerance = 1e-6)
}

# each stored model is found again rather than stored twice
no_duplicates <- function(f) {
  expect_equal(anyDuplicated(lapply(f$which, sort)), 0)
}

test_that("MCMC gives the same chain with and without the cache", {
  same_fit(fit_cache("MCMC", 0), fit_cache("MCMC", 100))
  same_fit(fit_cache("MCMC", 0, CCH(1, 2, 0)),
           fit_cache("MCMC", 100, CCH(1, 2, 0)))
  # accepted models that are not stored because of thinning go in the cache
  same_fit(fit_cache("MCMC", 0, thin = 3), fit_cache("MCMC", 100, thin = 3))
  # a cache too small to hold all the models stops adding to it
  same_fit(fit_cache("MCMC", 0), fit_cache("MCMC", 0.0001))
  no_duplicates(fit_cache("MCMC", 100))
  no_duplicates(fit_cache("MCMC", 0, thin = 3))
})

test_that("MCMC+BAS gives the same results with and without the cache", {
  same_fit(fit_cache("MCMC+BAS", 0), fit_cache("MCMC+BAS", 100))
})

test_that("bas.lm MCMC gives the same chain with and without the cache", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  same_fit(fit_lm(0), fit_lm(100))
  same_fit(fit_lm(0, thin = 3), fit_lm(100, thin = 3))
  same_fit(fit_lm(0), fit_lm(0.0001))
  no_duplicates(fit_lm(100))
  no_duplicates(fit_lm(0, thin = 3))
})

test_that("MCMC with every variable forced in has the one model", {
  set.seed(1)
  f <- bas.lm(Fertility ~ ., data = swiss, method = "MCMC",
              MCMC.iterations = 100, include.always = ~ .)
  expect_equal(f$n.models, 1)
  set.seed(1)
  g <- bas.glm(type ~ npreg + glu, data = pima, family = binomial(),
               method = "MCMC", MCMC.iterations = 100,
               include.always = ~ npreg + glu)
  expect_equal(g$n.models, 1)
})

test_that("MCMC.cache must be a non-negative number", {
  expect_error(fit_cache("MCMC", -1), "MCMC.cache")
  expect_error(fit_cache("MCMC", NA), "MCMC.cache")
  expect_error(fit_cache("MCMC", "a"), "MCMC.cache")
  expect_error(bas.lm(Fertility ~ ., data = swiss, MCMC.cache = -1),
               "MCMC.cache")
})
