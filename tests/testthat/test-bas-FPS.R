# Estimators of the posterior distribution from a sample of models
# (estimator in bas.lm()): checked against the R reference implementation
# (R/FPS-estimators.R) and against enumeration.

# kfixed: with MCMC+BAS, the models from the MCMC stage (n.Unique), which
# are not draws from q
ref <- function(f, est, n.draws, kfixed = 0) {
  BAS:::.fps.estimates(est, f$logmarg, f$logprior, log(f$sampleprobs),
                       f$freq, f$which, f$n.vars, n.draws, f$Pq, kfixed)
}

test_that("AMCMC importance sampling estimators agree with the R reference", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  fits <- list()
  for (est in c("HT", "HH", "Bayes_HT", "Bayes_Basu")) {
    set.seed(1)
    f <- bas.lm(y ~ ., data = UScrime, method = "AMCMC",
                importance.sampling = TRUE, estimator = est,
                modelprior = uniform(), burnin.iterations = 0, train.iterations = 1000,
                MCMC.iterations = 1500)
    r <- ref(f, est, 1500)
    expect_equal(f$estimator, est)
    expect_equal(f$postprobs, r$postprobs, tolerance = 1e-10)
    expect_equal(f$probne0, r$probne0, tolerance = 1e-10)
    expect_equal(f$logC, r$logC, tolerance = 1e-10)
    expect_equal(f$missing.mass, r$missing.mass, tolerance = 1e-10)
    expect_equal(f$postprobs.bma, r$postprobs.bma, tolerance = 1e-10)
    # the marginals of the proposal are averages of probabilities in
    # [delta, 1 - delta]; the intercept is always included
    expect_true(all(f$Pq[-1] >= 0.025 & f$Pq[-1] <= 0.975))
    expect_equal(f$Pq[1], 1)
    expect_true(f$missing.mass > 0 && f$missing.mass < 1)
    if (est %in% c("HT", "HH")) {
      expect_equal(sum(f$postprobs), 1)
      expect_null(f$postprobs.bma)
    } else {
      expect_equal(sum(f$postprobs), 1 - f$missing.mass)
      expect_equal(sum(f$postprobs.bma), 1)
    }
    fits[[est]] <- f
  }
  # Bayes_HT: the HT estimate of C, and the HT weights for BMA
  expect_equal(fits$Bayes_HT$postprobs.bma, fits$HT$postprobs)
  expect_equal(fits$Bayes_HT$probne0, fits$HT$probne0)
  expect_equal(fits$Bayes_HT$postprobs,
               exp(fits$HT$logmarg + fits$HT$logprior - fits$HT$logC))
  # the BMA estimates use postprobs.bma
  cf <- coef(fits$Bayes_Basu)
  w <- fits$Bayes_Basu$postprobs.bma
  expect_equal(sort(cf$postprobs, decreasing = TRUE), sort(w / sum(w), decreasing = TRUE))
})

test_that("estimators are close to the enumeration", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, method = "BAS", modelprior = uniform(),
               n.models = 2^15)
  logC <- BAS:::.log.sum.exp(ex$logmarg + ex$logprior)
  for (est in c("HT", "HH", "Bayes_HT", "Bayes_Basu")) {
    set.seed(2)
    f <- bas.lm(y ~ ., data = UScrime, method = "AMCMC",
                importance.sampling = TRUE, estimator = est,
                modelprior = uniform(), burnin.iterations = 0, train.iterations = 2000,
                MCMC.iterations = 4000)
    missing <- -expm1(BAS:::.log.sum.exp(f$logmarg + f$logprior) - logC)
    expect_lt(sqrt(mean((f$probne0 - ex$probne0)^2)), 0.03)
    expect_lt(abs(f$missing.mass - missing), 0.1)
    expect_lt(abs(f$logC - logC), 0.2)
  }
})

test_that("Bayes_Basu is exact, and HT close, when every model is sampled", {
  data(Hald)
  exact <- bas.lm(Y ~ ., data = Hald, modelprior = uniform())
  for (est in c("HT", "Bayes_HT", "Bayes_Basu")) {
    set.seed(3)
    # delta = 0.2: every model has q > 0.2^4, and is drawn in 20000 draws
    f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", importance.sampling = TRUE,
                estimator = est, delta = 0.2, modelprior = uniform(),
                burnin.iterations = 0, train.iterations = 500, MCMC.iterations = 20000)
    expect_equal(f$n.models, 16)
    # Basu is exact (sum_S q = 1); HT only as pi_i -> 1 for every model
    tol <- if (est == "Bayes_Basu") 1e-10 else 1e-3
    expect_equal(f$probne0, exact$probne0, tolerance = tol)
    expect_equal(f$missing.mass, 0, tolerance = tol)
  }
})

test_that("MCMC+BAS with BFPS", {
  data(Hald)
  exact <- bas.lm(Y ~ ., data = Hald, modelprior = uniform())
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  # all 16 models: sum_S q = 1, so that C, the model probabilities and
  # PIPs are exact (the FPS test that was skipped)
  set.seed(42)
  f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", estimator = "BFPS",
              burnin.iterations = 0, train.iterations = 100, n.models = 16, modelprior = uniform())
  expect_equal(f$estimator, "BFPS")
  expect_equal(f$missing.mass, 0, tolerance = 1e-12)
  k <- match(key(exact), key(f))
  expect_equal(f$postprobs[k], exact$postprobs, tolerance = 1e-10)
  expect_equal(f$probne0, exact$probne0, tolerance = 1e-10)
  expect_equal(f$Pq[1], 1)
  # fewer models: the R reference, with q from the sampling probabilities
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(4)
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", estimator = "BFPS",
              burnin.iterations = 0, train.iterations = 300, n.models = 500, modelprior = uniform())
  r <- ref(b, "Bayes_Basu", 1, b$n.Unique)
  expect_equal(b$postprobs, r$postprobs, tolerance = 1e-10)
  expect_equal(b$probne0, r$probne0, tolerance = 1e-10)
  expect_equal(b$postprobs.bma, r$postprobs.bma, tolerance = 1e-10)
  expect_equal(b$missing.mass, r$missing.mass, tolerance = 1e-10)
  # the default
  set.seed(4)
  d <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS",
              burnin.iterations = 0, train.iterations = 300, n.models = 500, modelprior = uniform())
  expect_equal(d$estimator, "renormalized")
  expect_null(d$missing.mass)
  expect_equal(sum(d$postprobs), 1)
})

test_that("FPS is deprecated, and estimator is checked", {
  data(Hald)
  set.seed(5)
  expect_warning(
    f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", FPS = "Bayes_HT",
                burnin.iterations = 0, train.iterations = 100, n.models = 16),
    "deprecated")
  expect_equal(f$estimator, "BFPS")
  expect_warning(bas.lm(Y ~ ., data = Hald, estimator = "HT"), "ignored")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      importance.sampling = TRUE, estimator = "BFPS"))
  expect_output(print(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                             importance.sampling = TRUE, estimator = "Bayes_HT",
                             MCMC.iterations = 500)),
                "Bayes_HT")
})

test_that("the models not filled when the sampler stops early are dropped", {
  # the log prior of the slots not filled was 0 (probability 1), as the
  # vectors were initialized with 0; they are -Inf
  data(Hald)
  for (meth in c("MCMC+BAS", "BAS")) {
    set.seed(6)
    f <- bas.lm(Y ~ ., data = Hald, method = meth, GROW = FALSE, n.models = 12,
                initprobs = c(1, 0.5, 0.5, 0.5, 0), modelprior = uniform())
    expect_equal(f$n.models, 8)
    expect_true(all(is.finite(f$logprior)))
    expect_equal(sum(f$postprobs), 1)
  }
})

test_that("MCMC+BAS with the dependent tree (tree.prob = \"dependent\")", {
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  data(Hald)
  exact <- bas.lm(Y ~ ., data = Hald, modelprior = uniform())
  for (est in c("renormalized", "BFPS")) {
    set.seed(7)
    f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", tree.prob = "dependent",
                estimator = est, burnin.iterations = 0, train.iterations = 100, n.models = 16,
                modelprior = uniform())
    expect_equal(f$tree.prob, "dependent")
    expect_false(any(duplicated(key(f))))
    expect_equal(f$n.models, 16)
    expect_equal(f$probne0, exact$probne0, tolerance = 1e-8)
  }
  # the R reference, with q of the dependent proposal
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(8)
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", estimator = "BFPS",
              tree.prob = "dependent", burnin.iterations = 0, train.iterations = 1000, n.models = 500,
              modelprior = uniform())
  expect_false(any(duplicated(key(b))))
  r <- ref(b, "Bayes_Basu", 1, b$n.Unique)
  expect_equal(b$probne0, r$probne0, tolerance = 1e-10)
  expect_equal(b$postprobs, r$postprobs, tolerance = 1e-10)
  expect_equal(b$missing.mass, r$missing.mass, tolerance = 1e-10)
  expect_true(all(b$Pq[-1] >= 0.025 & b$Pq[-1] <= 0.975))
  expect_lt(sum(b$sampleprobs), 1)
  # ignored with the other methods
  expect_warning(bas.lm(Y ~ ., data = Hald, tree.prob = "dependent"), "ignored")
})

test_that("the dependent tree improves BFPS", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, method = "BAS", modelprior = uniform(),
               n.models = 2^15)
  rmse <- function(tp, est) {
    set.seed(9)
    f <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", estimator = est,
                tree.prob = tp, burnin.iterations = 0, train.iterations = 2000, n.models = 1000,
                modelprior = uniform())
    sqrt(mean((f$probne0 - ex$probne0)^2))
  }
  dep <- rmse("dependent", "BFPS")
  expect_lt(dep, rmse("dependent", "renormalized"))
  expect_lt(dep, rmse("independent", "BFPS"))
  expect_lt(dep, 0.03)
})

test_that("the dependent tree with force.heredity", {
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  data(Hald)
  exact <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE,
                  modelprior = uniform())
  for (nm in c(40, exact$n.models)) {
    set.seed(10)
    f <- bas.lm(Y ~ .^2, data = Hald, method = "MCMC+BAS", force.heredity = TRUE,
                tree.prob = "dependent", estimator = "BFPS",
                burnin.iterations = 0, train.iterations = 200, n.models = nm, modelprior = uniform())
    expect_true(all(key(f) %in% key(exact)))
    expect_false(any(duplicated(key(f))))
    # q is a distribution over the models that satisfy the constraints
    expect_lte(sum(f$sampleprobs), 1 + 1e-10)
  }
  expect_equal(f$probne0, exact$probne0, tolerance = 1e-6)
  expect_equal(f$missing.mass, 0, tolerance = 1e-6)
})

test_that("BFPS does not use the models of the MCMC stage in the ratio", {
  # the models visited in the MCMC stage are selected for their large
  # marginal likelihoods, not drawn from q; with them in the mean of m / q,
  # BFPS overestimated the unsampled mass (log C +2 on tecator)
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(11)
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", estimator = "BFPS",
              tree.prob = "dependent", burnin.iterations = 0, train.iterations = 1000, n.models = 500,
              modelprior = uniform())
  expect_gt(b$n.Unique, 0)
  expect_lt(b$n.Unique, b$n.models)
  r0 <- ref(b, "Bayes_Basu", 1, 0)
  r <- ref(b, "Bayes_Basu", 1, b$n.Unique)
  expect_equal(b$logC, r$logC, tolerance = 1e-10)
  expect_false(isTRUE(all.equal(b$logC, r0$logC)))
  # all of the models in the certainty stratum: the mean of all of them
  rall <- ref(b, "Bayes_Basu", 1, b$n.models)
  expect_equal(rall$logC, r0$logC)
})
