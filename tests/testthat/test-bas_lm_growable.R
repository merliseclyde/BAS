context("bas.lm growable vectors")

# The output vectors of the samplers start at n.models (or n.models.init)
# and grow by the factor expand as new models are found (issue #91).  The
# samplers with vectors of a fixed size (GROW = FALSE) were removed after
# checks that they gave the same results; these tests check that how the
# vectors grow does not change the results.

same_fit <- function(a, b) {
  expect_equal(a$n.models, b$n.models)
  expect_equal(a$logmarg, b$logmarg)
  expect_equal(a$which, b$which)
  expect_equal(a$freq, b$freq)
  expect_equal(a$size, b$size)
  expect_equal(a$mle, b$mle)
  expect_equal(a$probne0, b$probne0)
  expect_equal(a$postprobs, b$postprobs)
  expect_equal(a$probne0.MCMC, b$probne0.MCMC)
}

test_that("growing the vectors does not change the MCMC samplers", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  fits <- list(
    MCMC = function(...) bas.lm(y ~ ., data = UScrime, prior = "BIC", method = "MCMC",
                                MCMC.iterations = 20000, burnin.iterations = 1000, ...),
    AMCMC = function(...) bas.lm(y ~ ., data = UScrime, prior = "BIC", method = "AMCMC",
                                 MCMC.iterations = 10000, burnin.iterations = 500,
                                 train.iterations = 2000, ...),
    AMCMC_IS = function(...) bas.lm(y ~ ., data = UScrime, prior = "BIC", method = "AMCMC",
                                    importance.sampling = TRUE, MCMC.iterations = 10000,
                                    burnin.iterations = 500, train.iterations = 2000, ...),
    ASI = function(...) bas.lm(y ~ ., data = UScrime, prior = "BIC", method = "ASI",
                               MCMC.iterations = 10000, burnin.iterations = 2000, ...))
  for (k in names(fits)) {
    set.seed(42)
    big <- fits[[k]](n.models = 2^15)
    # far fewer than the models visited: the vectors grow many times
    set.seed(42)
    small <- fits[[k]](n.models = 10)
    expect_gt(big$n.models, 100)
    same_fit(small, big)
    set.seed(42)
    small2 <- fits[[k]](n.models = 10, expand = 3)
    same_fit(small2, big)
  }
})

test_that("the local MCMC of AMCMC is the MCMC sampler", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(42)
  crime.mcmc <- bas.lm(y ~ ., data = UScrime, n.models = 2^16, prior = "BIC",
                       method = "MCMC", MCMC.iterations = 0,
                       burnin.iterations = 100000)
  for (nm in c(crime.mcmc$n.models, 100)) {
    set.seed(42)
    crime.amcmc <- bas.lm(y ~ ., data = UScrime, prior = "BIC", n.models = nm,
                          method = "AMCMC", importance.sampling = FALSE,
                          MCMC.iterations = 0, burnin.iterations = 0,
                          train.iterations = 100000)
    expect_equal(crime.amcmc$n.models, crime.mcmc$n.models)
    expect_equal(crime.amcmc$logmarg, crime.mcmc$logmarg)
    expect_equal(crime.amcmc$freq, crime.mcmc$freq)
    expect_equal(crime.amcmc$size, crime.mcmc$size)
    expect_equal(crime.amcmc$probne0, crime.mcmc$probne0)
  }
})

test_that("BAS samples all models, and GROW is deprecated", {
  data(Hald)
  set.seed(42)
  b <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "BAS",
              initprobs = c(1, 0.4, 0.3, 0.9, 0.8))
  d <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "deterministic",
              n.models = 16)
  expect_equal(b$n.models, 16)
  expect_equal(sort(b$logmarg), sort(d$logmarg))
  expect_equal(b$probne0, d$probne0)
  # GROW is ignored (lifecycle::deprecate_soft)
  set.seed(42)
  expect_warning(
    g <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "BAS",
                initprobs = c(1, 0.4, 0.3, 0.9, 0.8), GROW = FALSE),
    "deprecated")
  same_fit(g, b)
})
