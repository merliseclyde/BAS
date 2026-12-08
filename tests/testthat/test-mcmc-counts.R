# The frequencies of the models from the MCMC samplers agree with the chain:
# with thin > 1 a model accepted on an iteration that was thinned out was
# not stored, and its visits were counted in the next empty slot, which was
# then overwritten; the burnin was counted, and the initial model twice.

pip_from_freq <- function(f) {
  W <- t(vapply(f$which, function(w) (seq_len(f$n.vars) - 1) %in% w,
                logical(f$n.vars)))
  colSums(f$freq * W) / sum(f$freq)
}

kept_iterations <- function(burnin, iterations, thin) {
  m <- seq(burnin, burnin + iterations - 1)
  sum(m %% thin == 0)
}

test_that("bas.lm MCMC and AMCMC frequencies agree with the chain", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  for (thin in c(1, 3)) {
    for (GROW in c(TRUE, FALSE)) {
      set.seed(1)
      f <- bas.lm(y ~ ., data = UScrime, method = "MCMC", GROW = GROW,
                  burnin.iterations = 500, MCMC.iterations = 4000, thin = thin)
      expect_equal(pip_from_freq(f), f$probne0.MCMC, tolerance = 1e-12)
      expect_equal(sum(f$freq), kept_iterations(500, 4000, thin))
      expect_equal(sum(f$postprobs.MCMC), 1)

      set.seed(1)
      a <- bas.lm(y ~ ., data = UScrime, method = "AMCMC", GROW = GROW,
                  burnin.iterations = 1000, MCMC.iterations = 4000,
                  thin = thin)
      expect_equal(pip_from_freq(a), a$probne0.MCMC, tolerance = 1e-12)
      expect_equal(sum(a$freq), kept_iterations(1000, 4000, thin))
    }
  }
})

test_that("bas.lm MCMC+BAS with thin keeps the counts", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(2)
  f <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", thin = 3,
              burnin.iterations = 0, train.iterations = 3000, n.models = 2000)
  # the MCMC stage: iterations 0, 3, 6, ... are counted
  expect_equal(sum(f$freq), kept_iterations(0, 3000, 3))
  expect_equal(f$n.models, 2000)
  # the burnin is not counted: of the iterations 600, 603, ... of 3600
  set.seed(2)
  f <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", thin = 3,
              burnin.iterations = 600, train.iterations = 3000, n.models = 2000)
  expect_equal(sum(f$freq), 1000)
})

test_that("bas.glm MCMC frequencies agree with the chain", {
  data(Pima.tr, package = "MASS")
  for (thin in c(1, 3)) {
    for (GROW in c(TRUE, FALSE)) {
      set.seed(3)
      g <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                   betaprior = bic.prior(), method = "MCMC", GROW = GROW,
                   burnin.iterations = 200, MCMC.iterations = 2000,
                   thin = thin)
      expect_equal(pip_from_freq(g), g$probne0.MCMC, tolerance = 1e-12)
      expect_equal(sum(g$freq), kept_iterations(200, 2000, thin))
    }
  }
})

test_that("MCMC.iterations = 0 uses the renormalized probabilities", {
  data(Hald)
  set.seed(4)
  f <- bas.lm(Y ~ ., data = Hald, method = "MCMC",
              burnin.iterations = 200, MCMC.iterations = 0)
  expect_equal(sum(f$freq), 0)
  expect_equal(f$postprobs, f$postprobs.RN)
  expect_true(all(is.na(f$postprobs.MCMC)))
})

test_that("AMCMC importance sampling recovers the probabilities", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  exact <- bas.lm(y ~ ., data = UScrime, method = "BAS",
                  modelprior = uniform(), n.models = 2^15)
  set.seed(5)
  is <- bas.lm(y ~ ., data = UScrime, method = "AMCMC",
               importance.sampling = TRUE, modelprior = uniform(),
               burnin.iterations = 500, train.iterations = 3000,
               MCMC.iterations = 10000)
  expect_lt(max(abs(is$probne0 - exact$probne0)), 0.03)
  expect_equal(sum(is$postprobs), 1)
  # sampling probabilities of the models drawn from the proposal, which
  # are bounded away from 0 and 1 by delta for each variable
  expect_true(all(is$sampleprobs > 0 & is$sampleprobs <= 0.975^15))
  expect_true(all(is$freq > 0))
})

test_that("AMCMC stops when the estimated covariance is not positive definite", {
  data(Hald)
  set.seed(6)
  # lambda < n + 1 gives a negative prior scale for the inverse Wishart,
  # which with a short burnin (some indicators never change) is not
  # positive definite; this was not checked, and the proposal used the
  # values left by the failed Cholesky decomposition
  expect_error(
    bas.lm(Y ~ ., data = Hald, method = "AMCMC", lambda = 1,
           burnin.iterations = 5, MCMC.iterations = 50),
    "positive definite")
})

test_that("bas.glm keeps deviance and intercept with the models kept", {
  data(Pima.tr, package = "MASS")
  # all 2^7 models; the truncated prior gives the models with more than 2
  # variables prior probability 0, and they are dropped
  full <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                  betaprior = bic.prior(), method = "BAS",
                  modelprior = uniform(), n.models = 2^7)
  tr <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                betaprior = bic.prior(), method = "BAS",
                modelprior = tr.beta.binomial(1, 1, 2), n.models = 2^7)
  expect_lt(tr$n.models, full$n.models)
  for (comp in c("deviance", "intercept", "logmarg", "mle", "which",
                 "postprobs.RN", "size", "Q")) {
    expect_length(tr[[comp]], tr$n.models)
  }
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  k <- match(key(tr), key(full))
  expect_equal(tr$deviance, full$deviance[k])
  expect_equal(tr$intercept, full$intercept[k])
})

test_that("AMCMC proposals without heredity are not rejected", {
  # without constraints got_parents() is the initial probability of each
  # variable; their product, used to detect a missing parent, underflowed
  # to 0 (here with tiny initprobs, or with p of about 1000), and every
  # model proposed in the sampling stage was rejected
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(1)
  f <- bas.lm(y ~ ., data = UScrime, method = "AMCMC",
              importance.sampling = TRUE, initprobs = c(1, rep(1e-25, 15)),
              burnin.iterations = 500, MCMC.iterations = 2000)
  expect_gt(sum(f$freq > 0), 200)
})

test_that("log prior probabilities (they underflow for large p)", {
  data(Hald)
  f <- bas.lm(Y ~ ., data = Hald, modelprior = beta.binomial(1, 1))
  expect_equal(f$priorprobs, exp(f$logprior))
  # beta-binomial(1, 1): 1 / ((p + 1) choose(p, k))
  expect_equal(f$logprior, -log(5 * choose(4, f$size - 1)))
  g <- bas.glm(Y > 90 ~ ., data = Hald, family = binomial(),
               betaprior = bic.prior(), method = "BAS",
               modelprior = tr.beta.binomial(1, 1, 2))
  expect_true(all(is.finite(g$logprior)))
  expect_equal(g$priorprobs, exp(g$logprior))

  skip_on_cran()
  # p = 1100: the prior probability of every model, 2^-1100, is 0 in double
  # precision; MCMC stopped ("initial model has 0 prior probability") and
  # BAS returned no models
  set.seed(3)
  n <- 1150
  p <- 1100
  X <- matrix(rnorm(n * p), n)
  d <- data.frame(y = X[, 1] + 0.5 * X[, 2] + rnorm(n), X)
  set.seed(4)
  b <- bas.lm(y ~ ., data = d, method = "MCMC", prior = "BIC",
              modelprior = Bernoulli(rep(0.5, p)), MCMC.iterations = 500)
  expect_equal(unique(b$logprior), p * log(0.5))
  expect_equal(sum(b$postprobs), 1)
  # the same as the uniform prior
  set.seed(4)
  u <- bas.lm(y ~ ., data = d, method = "MCMC", prior = "BIC",
              modelprior = uniform(), MCMC.iterations = 500)
  expect_equal(b$postprobs, u$postprobs)
  expect_equal(b$probne0, u$probne0)
})

test_that("MCMC+BAS: the MCMC stage returns to its initial model", {
  # the tree did not record where the initial model was stored, so that
  # proposing it again read logmarg[-1] and priorprobs[-1] (a prior
  # probability of 0, and the chain never returned to it)
  data(Hald)
  exact <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  best <- exact$which[[which.max(exact$postprobs)]]
  init <- as.integer((0:4) %in% best)
  set.seed(7)
  f <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform(),
              method = "MCMC+BAS", initial_model = init,
              burnin.iterations = 0, train.iterations = 5000, n.models = 16)
  expect_equal(f$which[[1]], best)
  expect_equal(f$freq[1] / sum(f$freq), max(exact$postprobs),
               tolerance = 0.05)
  # and no model is stored twice
  key <- vapply(f$which, paste, "", collapse = ",")
  expect_false(any(duplicated(key)))
  for (s in 1:30) {
    set.seed(s)
    f <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "MCMC+BAS",
                burnin.iterations = sample(2:20, 1))
    key <- vapply(f$which, paste, "", collapse = ",")
    expect_false(any(duplicated(key)))
  }
})
