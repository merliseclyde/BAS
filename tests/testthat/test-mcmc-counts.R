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
              burnin.iterations = 3000, n.models = 2000)
  # the MCMC stage: iterations 0, 3, 6, ... are counted
  expect_equal(sum(f$freq), kept_iterations(0, 3000, 3))
  expect_equal(f$n.models, 2000)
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
               burnin.iterations = 3000, MCMC.iterations = 10000)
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
