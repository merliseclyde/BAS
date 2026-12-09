context("bas.glm growable vectors")

# The samplers with output vectors of a fixed size (GROW = FALSE) were
# removed after checks that they gave the same results; these tests check
# that how the vectors grow does not change the results.

test_that("growing the vectors does not change MCMC", {
  data(Pima.tr, package = "MASS")
  fit <- function(...) {
    set.seed(1)
    bas.glm(type ~ ., data = Pima.tr, method = "MCMC",
            MCMC.iterations = 10000, burnin.iterations = 1000,
            betaprior = bic.prior(), family = binomial(),
            modelprior = uniform(), ...)
  }
  big <- fit(n.models = 2^7)
  for (small in list(fit(n.models = 5), fit(n.models = 5, expand = 3))) {
    expect_equal(small$n.models, big$n.models)
    expect_equal(small$which, big$which)
    expect_equal(small$logmarg, big$logmarg)
    expect_equal(small$freq, big$freq)
    expect_equal(small$postprobs, big$postprobs)
    expect_equal(small$probne0, big$probne0)
  }
  # GROW is ignored (lifecycle::deprecate_soft)
  expect_warning(g <- fit(n.models = 2^7, GROW = FALSE), "deprecated")
  expect_equal(g$logmarg, big$logmarg)
  expect_equal(g$freq, big$freq)
})

test_that("BAS samples all models", {
  data(Pima.tr, package = "MASS")
  set.seed(1)
  b <- bas.glm(type ~ ., data = Pima.tr, method = "BAS",
               initprobs = c(1, rep(0.4, ncol(Pima.tr) - 1)),
               betaprior = bic.prior(), family = binomial(),
               modelprior = uniform())
  d <- bas.glm(type ~ ., data = Pima.tr, method = "deterministic",
               n.models = 2^7, betaprior = bic.prior(), family = binomial(),
               modelprior = uniform())
  expect_equal(b$n.models, 2^7)
  expect_equal(sort(b$logmarg), sort(d$logmarg))
  expect_equal(b$probne0, d$probne0)
})

test_that("poisson regression with growing vectors", {
  data(crabs, package = "glmbb")
  set.seed(1)
  crabs.MCMC <- bas.glm(satell ~ color * spine * width + weight,
                        data = crabs,
                        family = poisson(),
                        betaprior = EB.local(), modelprior = uniform(),
                        method = "MCMC",
                        burnin = 1000, MCMC.iterations = 10000,
                        prob.rw = .95
  )
  set.seed(1)
  crabs.MCMCbas <- bas.glm(satell ~ color * spine * width + weight,
                           data = crabs,
                           family = poisson(),
                           betaprior = EB.local(), modelprior = uniform(),
                           method = "MCMC+BAS",
                           n.models = crabs.MCMC$n.models, burnin.iterations = 1000,
                           train.iterations = 10000,
                           prob.rw = .95
  )
  set.seed(1)
  crabs.MCMCGrow <- bas.glm(satell ~ color * spine * width + weight,
                            data = crabs,
                            family = poisson(),
                            betaprior = EB.local(), modelprior = uniform(),
                            method = "MCMC",
                            n.models = 50, burnin = 1000, MCMC.iterations = 10000,
                            prob.rw = .95
  )

  expect_null(plot(crabs.MCMCGrow))
  expect_equal(0, sum(crabs.MCMC$shrinkage > 1))
  expect_equal(0, sum(crabs.MCMCGrow$shrinkage > 1))
  expect_equal(crabs.MCMC$freq, crabs.MCMCGrow$freq)
  expect_equal(crabs.MCMC$probne0, crabs.MCMCGrow$probne0)
  expect_equal(crabs.MCMC$postprobs.MCMC, crabs.MCMCGrow$postprobs.MCMC)
  expect_equal(crabs.MCMC$probne0.MCMC, crabs.MCMCGrow$probne0.MCMC)
  expect_equal(crabs.MCMCbas$logmarg, crabs.MCMCGrow$logmarg)
})
