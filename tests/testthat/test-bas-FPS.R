# Estimators of the posterior distribution from a sample of models
# (postprob.method in bas.lm() and bas.glm()): checked against the R
# reference implementation (R/FPS-estimators.R) and against enumeration.

ref <- function(f, est, n.draws) {
  BAS:::.fps.estimates(est, f$logmarg, f$logprior, log(f$sampleprobs),
                       f$freq, f$which, f$n.vars, n.draws, f$Pq)
}

test_that("AMCMC importance sampling estimators agree with the R reference", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  fits <- list()
  for (est in c("HT", "HH", "Bayes_HT", "BFPS_Basu")) {
    set.seed(1)
    f <- bas.lm(y ~ ., data = UScrime, method = "AMCMC",
                importance.sampling = TRUE, postprob.method = est,
                modelprior = uniform(), burnin.iterations = 0, train.iterations = 1000,
                MCMC.iterations = 1500)
    r <- ref(f, est, 1500)
    expect_equal(f$postprob.method, est)
    expect_false(f$keep.first.stage)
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
  cf <- coef(fits$BFPS_Basu)
  w <- fits$BFPS_Basu$postprobs.bma
  expect_equal(sort(cf$postprobs, decreasing = TRUE), sort(w / sum(w), decreasing = TRUE))
})

test_that("estimators are close to the enumeration", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, method = "BAS", modelprior = uniform(),
               n.models = 2^15)
  logC <- BAS:::.log.sum.exp(ex$logmarg + ex$logprior)
  for (est in c("HT", "HH", "Bayes_HT", "BFPS_Basu")) {
    set.seed(2)
    f <- bas.lm(y ~ ., data = UScrime, method = "AMCMC",
                importance.sampling = TRUE, postprob.method = est,
                modelprior = uniform(), burnin.iterations = 0, train.iterations = 2000,
                MCMC.iterations = 4000)
    missing <- -expm1(BAS:::.log.sum.exp(f$logmarg + f$logprior) - logC)
    expect_lt(sqrt(mean((f$probne0 - ex$probne0)^2)), 0.03)
    expect_lt(abs(f$missing.mass - missing), 0.1)
    expect_lt(abs(f$logC - logC), 0.2)
  }
})

test_that("BFPS_Basu is exact, and HT close, when every model is sampled", {
  data(Hald)
  exact <- bas.lm(Y ~ ., data = Hald, modelprior = uniform())
  for (est in c("HT", "Bayes_HT", "BFPS_Basu")) {
    set.seed(3)
    # delta = 0.2: every model has q > 0.2^4, and is drawn in 20000 draws
    f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", importance.sampling = TRUE,
                postprob.method = est, delta = 0.2, modelprior = uniform(),
                burnin.iterations = 0, train.iterations = 500, MCMC.iterations = 20000)
    expect_equal(f$n.models, 16)
    # Basu is exact (sum_S q = 1); HT only as pi_i -> 1 for every model
    tol <- if (est == "BFPS_Basu") 1e-10 else 1e-3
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
  f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", postprob.method = "BFPS_Basu",
              burnin.iterations = 0, train.iterations = 100, n.models = 16, modelprior = uniform())
  expect_equal(f$postprob.method, "BFPS_Basu")
  expect_false(f$keep.first.stage)
  expect_equal(f$n.models, 16)
  expect_equal(f$missing.mass, 0, tolerance = 1e-12)
  k <- match(key(exact), key(f))
  expect_equal(f$postprobs[k], exact$postprobs, tolerance = 1e-10)
  expect_equal(f$probne0, exact$probne0, tolerance = 1e-10)
  expect_equal(f$Pq[1], 1)
  # fewer models: the R reference, with q from the sampling probabilities
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(4)
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", postprob.method = "BFPS_Basu",
              burnin.iterations = 0, train.iterations = 300, n.models = 500, modelprior = uniform())
  r <- ref(b, "BFPS_Basu", 1)
  expect_equal(b$postprobs, r$postprobs, tolerance = 1e-10)
  expect_equal(b$probne0, r$probne0, tolerance = 1e-10)
  expect_equal(b$postprobs.bma, r$postprobs.bma, tolerance = 1e-10)
  expect_equal(b$missing.mass, r$missing.mass, tolerance = 1e-10)
  # the default
  set.seed(4)
  d <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS",
              burnin.iterations = 0, train.iterations = 300, n.models = 500, modelprior = uniform())
  expect_equal(d$postprob.method, "normalize.ML")
  expect_true(d$keep.first.stage)
  expect_null(d$missing.mass)
  expect_equal(sum(d$postprobs), 1)
})

test_that("FPS, estimator and renormalize are deprecated; postprob.method is checked", {
  data(Hald)
  set.seed(5)
  expect_warning(
    f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", FPS = "Bayes_HT",
                burnin.iterations = 0, train.iterations = 100, n.models = 16),
    "deprecated")
  expect_equal(f$postprob.method, "BFPS_Basu")
  suppressWarnings(expect_error(
    bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", FPS = "other"), "FPS must be"))
  # estimator: the old names
  for (old in c("renormalized", "BFPS", "Bayes_Basu")) {
    lifecycle::expect_deprecated(
      f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", estimator = old,
                  burnin.iterations = 0, train.iterations = 100, n.models = 16))
    expect_equal(f$postprob.method,
                 if (old == "renormalized") "normalize.ML" else "BFPS_Basu")
  }
  lifecycle::expect_deprecated(
    f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", estimator = "HH",
                MCMC.iterations = 500))
  expect_equal(f$postprob.method, "HH")
  suppressWarnings(expect_error(
    bas.lm(Y ~ ., data = Hald, estimator = "HT", postprob.method = "HT"),
    "not estimator"))
  # renormalize: TRUE is normalize.ML, FALSE the default (MC.freq)
  for (r in c(TRUE, FALSE)) {
    lifecycle::expect_deprecated(
      f <- bas.lm(Y ~ ., data = Hald, method = "MCMC", MCMC.iterations = 500,
                  renormalize = r))
    expect_equal(f$postprob.method, if (r) "normalize.ML" else "MC.freq")
  }
  suppressWarnings(expect_error(
    bas.lm(Y ~ ., data = Hald, method = "MCMC", renormalize = NA), "TRUE or FALSE"))
  # the estimators available with each method
  expect_error(bas.lm(Y ~ ., data = Hald, postprob.method = "HT"),
               "not available with method = \"BAS\"")
  expect_error(bas.lm(Y ~ ., data = Hald, postprob.method = "other"), "must be one of")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS",
                      postprob.method = "Bayes_HT"), "inclusion probabilities")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      importance.sampling = TRUE, postprob.method = "MC.freq"),
               "importance.sampling = TRUE")
  expect_output(print(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                             postprob.method = "Bayes_HT",
                             MCMC.iterations = 500)),
                "Bayes_HT")
  # the defaults
  expect_equal(bas.lm(Y ~ ., data = Hald)$postprob.method, "normalize.ML")
  f <- bas.lm(Y ~ ., data = Hald, method = "MCMC", MCMC.iterations = 500)
  expect_equal(f$postprob.method, "MC.freq")
  expect_null(f$keep.first.stage)
  f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", importance.sampling = TRUE,
              MCMC.iterations = 500)
  expect_equal(f$postprob.method, "HT")
  f <- bas.lm(Y ~ ., data = Hald, method = "MCMC", MCMC.iterations = 500,
              postprob.method = "normalize.ML")
  expect_equal(f$postprobs, f$postprobs.RN)
})

test_that("the models not filled when the sampler stops early are dropped", {
  # the log prior of the slots not filled was 0 (probability 1), as the
  # vectors were initialized with 0; they are -Inf
  data(Hald)
  for (meth in c("MCMC+BAS", "BAS")) {
    set.seed(6)
    f <- bas.lm(Y ~ ., data = Hald, method = meth, n.models = 12,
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
  for (est in c("normalize.ML", "BFPS_Basu")) {
    set.seed(7)
    f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", tree.prob = "dependent",
                postprob.method = est, burnin.iterations = 0, train.iterations = 100, n.models = 16,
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
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", postprob.method = "BFPS_Basu",
              tree.prob = "dependent", burnin.iterations = 0, train.iterations = 1000, n.models = 500,
              modelprior = uniform())
  expect_false(any(duplicated(key(b))))
  r <- ref(b, "BFPS_Basu", 1)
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
    f <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", postprob.method = est,
                tree.prob = tp, burnin.iterations = 0, train.iterations = 2000, n.models = 1000,
                modelprior = uniform())
    sqrt(mean((f$probne0 - ex$probne0)^2))
  }
  dep <- rmse("dependent", "BFPS_Basu")
  expect_lt(dep, rmse("dependent", "normalize.ML"))
  expect_lt(dep, rmse("independent", "BFPS_Basu"))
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
                tree.prob = "dependent", postprob.method = "BFPS_Basu",
                burnin.iterations = 0, train.iterations = 200, n.models = nm, modelprior = uniform())
    expect_true(all(key(f) %in% key(exact)))
    expect_false(any(duplicated(key(f))))
    # q is a distribution over the models that satisfy the constraints
    expect_lte(sum(f$sampleprobs), 1 + 1e-10)
  }
  expect_equal(f$probne0, exact$probne0, tolerance = 1e-6)
  expect_equal(f$missing.mass, 0, tolerance = 1e-6)
})

test_that("keep.first.stage: the models of the first stage", {
  # with keep.first.stage = FALSE (always with BFPS_Basu) the models of the
  # MCMC stage are dropped, and the BAS stage samples n.models models from a
  # new tree (so that it may draw them again)
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  for (pm in c("BFPS_Basu", "normalize.ML")) {
    set.seed(11)
    b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", postprob.method = pm,
                keep.first.stage = FALSE, tree.prob = "dependent",
                burnin.iterations = 50, train.iterations = 1000, n.models = 500,
                modelprior = uniform())
    expect_false(b$keep.first.stage)
    expect_gt(b$n.Unique, 0)               # the number dropped
    expect_equal(b$n.models, 500)
    expect_false(any(duplicated(key(b))))
    expect_true(all(is.finite(b$logprior)))
    expect_equal(sum(b$postprobs.RN), 1)
    if (pm == "BFPS_Basu") {
      r <- ref(b, "BFPS_Basu", 1)
      expect_equal(b$logC, r$logC, tolerance = 1e-10)
      expect_equal(b$probne0, r$probne0, tolerance = 1e-10)
    }
  }
  # the previous default keeps them: n.models in all
  set.seed(11)
  k <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", tree.prob = "dependent",
              burnin.iterations = 50, train.iterations = 1000, n.models = 500,
              modelprior = uniform())
  expect_true(k$keep.first.stage)
  expect_equal(k$n.models, 500)
  expect_error(bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS",
                      postprob.method = "BFPS_Basu", keep.first.stage = TRUE),
               "not drawn")
  expect_error(bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS",
                      keep.first.stage = NA), "TRUE, FALSE or NULL")
  expect_warning(bas.lm(y ~ ., data = UScrime, method = "MCMC",
                        MCMC.iterations = 500, keep.first.stage = TRUE), "ignored")
  # AMCMC: the models visited only in the first stage are dropped
  set.seed(12)
  a <- bas.lm(y ~ ., data = UScrime, method = "AMCMC", MCMC.iterations = 2000,
              modelprior = uniform())
  expect_false(a$keep.first.stage)
  expect_true(all(a$freq > 0))
  set.seed(12)
  a2 <- bas.lm(y ~ ., data = UScrime, method = "AMCMC", MCMC.iterations = 2000,
               modelprior = uniform(), keep.first.stage = TRUE)
  expect_true(any(a2$freq == 0))
  expect_gt(a2$n.models, a$n.models)
  expect_equal(a2$probne0, a$probne0)         # MC.freq: the same frequencies
  set.seed(12)
  a3 <- bas.lm(y ~ ., data = UScrime, method = "AMCMC", MCMC.iterations = 2000,
               modelprior = uniform(), keep.first.stage = TRUE,
               postprob.method = "normalize.ML")
  expect_equal(sum(a3$postprobs), 1)
  expect_error(bas.lm(y ~ ., data = UScrime, method = "AMCMC",
                      postprob.method = "HT", keep.first.stage = TRUE), "not drawn")
  # AMCMC with MCMC.iterations = 0 has no second stage
  f0 <- bas.lm(y ~ ., data = UScrime, method = "AMCMC", MCMC.iterations = 0,
               train.iterations = 300)
  expect_true(f0$keep.first.stage)
  expect_gt(f0$n.models, 1)
  expect_error(bas.lm(y ~ ., data = UScrime, method = "AMCMC", MCMC.iterations = 0,
                      keep.first.stage = FALSE), "no second stage")
})

test_that("bas.glm MCMC+BAS with BFPS and the dependent tree", {
  data(Pima.tr, package = "MASS")
  exact <- bas.glm(type ~ ., data = Pima.tr, method = "BAS", n.models = 2^7,
                   betaprior = bic.prior(), family = binomial(),
                   modelprior = uniform())
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  fit <- function(seed, ...) {
    set.seed(seed)
    bas.glm(type ~ ., data = Pima.tr, method = "MCMC+BAS",
            betaprior = bic.prior(), family = binomial(),
            modelprior = uniform(), ...)
  }
  for (tp in c("independent", "dependent")) {
    # all 128 models: the missing mass is 0 and the estimates are exact
    f <- fit(42, postprob.method = "BFPS_Basu", tree.prob = tp, n.models = 2^7,
             burnin.iterations = 10, train.iterations = 100)
    expect_equal(f$postprob.method, "BFPS_Basu")
    expect_false(f$keep.first.stage)
    expect_equal(f$n.models, 2^7)
    expect_equal(f$tree.prob, tp)
    expect_equal(f$missing.mass, 0, tolerance = 1e-10)
    k <- match(key(exact), key(f))
    expect_false(anyNA(k))
    expect_equal(f$postprobs[k], exact$postprobs, tolerance = 1e-8)
    expect_equal(f$probne0, exact$probne0, tolerance = 1e-8)
    # fewer models: the R reference, with the models of the BAS stage only
    b <- fit(4, postprob.method = "BFPS_Basu", tree.prob = tp, n.models = 40,
             burnin.iterations = 10, train.iterations = 80)
    expect_equal(b$n.models, 40)
    r <- ref(b, "BFPS_Basu", 1)
    expect_equal(b$postprobs, r$postprobs, tolerance = 1e-10)
    expect_equal(b$probne0, r$probne0, tolerance = 1e-10)
    expect_equal(b$postprobs.bma, r$postprobs.bma, tolerance = 1e-10)
    expect_equal(b$missing.mass, r$missing.mass, tolerance = 1e-10)
    expect_equal(sum(b$postprobs), 1 - b$missing.mass)
    # renormalized estimates of the sampled models are kept
    expect_equal(sum(b$postprobs.RN), 1)
    expect_equal(b$Pq[1], 1)
    # the BMA estimates use postprobs.bma
    expect_equal(sum(coef(b)$postprobs), 1)
    expect_equal(length(predict(b)$fit), nrow(Pima.tr))
  }
  # the default estimator, and the dependent tree with renormalization
  d <- fit(4, tree.prob = "dependent", n.models = 40, burnin.iterations = 10,
           train.iterations = 80)
  expect_equal(d$postprob.method, "normalize.ML")
  expect_true(d$keep.first.stage)
  expect_null(d$missing.mass)
  expect_equal(sum(d$postprobs), 1)
  # the dependent tree needs training; checks of the arguments
  expect_error(fit(1, tree.prob = "dependent", train.iterations = 0), "positive")
  expect_error(fit(1, postprob.method = "HT"), "not available")
  lifecycle::expect_deprecated(
    e <- fit(1, estimator = "BFPS", n.models = 20, train.iterations = 50))
  expect_equal(e$postprob.method, "BFPS_Basu")
  lifecycle::expect_deprecated(
    e <- bas.glm(type ~ ., data = Pima.tr, method = "MCMC", MCMC.iterations = 500,
                 betaprior = bic.prior(), family = binomial(), renormalize = TRUE))
  expect_equal(e$postprob.method, "normalize.ML")
  expect_equal(e$postprobs, e$postprobs.RN)
  expect_error(bas.glm(type ~ ., data = Pima.tr, method = "MCMC+BAS",
                       betaprior = Jeffreys(), family = binomial(),
                       postprob.method = "BFPS_Basu"), "Jeffreys")
  expect_error(fit(1, thin = 0), "thin")
  expect_error(bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                       betaprior = bic.prior(), family = binomial(),
                       postprob.method = "BFPS_Basu"), "not available")
  expect_warning(bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                         betaprior = bic.prior(), family = binomial(),
                         keep.first.stage = FALSE), "ignored")
  expect_warning(bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                         betaprior = bic.prior(), family = binomial(),
                         tree.prob = "dependent"), "only used with")
})

test_that("dependent tree keeps the levels of a factor together (force.heredity)", {
  skip_if_not_installed("glmbb")
  data(crabs, package = "glmbb")
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  valid <- function(f) vapply(f$which, function(w) {
    g <- rep(0, f$n.vars); g[w + 1] <- 1
    all(vapply(which(g == 1), function(i) all(g[f$parents[i, ] != 0] == 1), TRUE))
  }, TRUE)
  run <- function(...) {
    set.seed(1)
    bas.glm(satell ~ color * spine * width + weight, data = crabs,
            family = poisson(), betaprior = EB.local(), modelprior = uniform(),
            force.heredity = TRUE, ...)
  }
  exact <- run(method = "BAS")          # the 38 models that satisfy them
  expect_equal(exact$n.models, 38)
  f <- run(method = "MCMC+BAS", tree.prob = "dependent", postprob.method = "BFPS_Basu",
           n.models = 38, burnin.iterations = 500, train.iterations = 1000, thin = 2)
  expect_true(all(valid(f)))
  expect_setequal(key(f), key(exact))
  expect_equal(f$missing.mass, 0, tolerance = 1e-10)
  expect_equal(f$probne0, exact$probne0, tolerance = 1e-5)
  set.seed(1)
  l <- bas.lm(log(satell + 1) ~ color * spine * width + weight, data = crabs,
              modelprior = uniform(), force.heredity = TRUE, method = "MCMC+BAS",
              tree.prob = "dependent", n.models = 20, burnin.iterations = 500,
              train.iterations = 1000)
  expect_true(all(valid(l)))
})

test_that("BFPS with the independent tree: q is that of the tree", {
  skip_if_not_installed("glmbb")
  data(crabs, package = "glmbb")
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  check_all <- function(f, exact) {
    # all of the models that satisfy the constraints: q sums to 1 over them,
    # its marginals are exact, and so are the BFPS estimates
    G <- which.matrix(f$which, f$n.vars)
    expect_setequal(key(f), key(exact))
    expect_equal(sum(f$sampleprobs), 1, tolerance = 1e-10)
    expect_equal(f$Pq, colSums(G * f$sampleprobs), tolerance = 1e-10)
    expect_equal(f$missing.mass, 0, tolerance = 1e-10)
    k <- match(key(exact), key(f))
    expect_equal(f$postprobs[k], exact$postprobs, tolerance = 1e-5)
    expect_equal(f$probne0, exact$probne0, tolerance = 1e-5)
  }
  fm <- log(satell + 1) ~ color * spine * width + weight
  exact <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE)
  set.seed(1)
  f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
              method = "MCMC+BAS", postprob.method = "BFPS_Basu", n.models = 38,
              burnin.iterations = 500, train.iterations = 1000)
  check_all(f, exact)
  set.seed(1)
  f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
              method = "MCMC+BAS", postprob.method = "BFPS_Basu", n.models = 30,
              burnin.iterations = 500, train.iterations = 1000)
  expect_true(all(f$sampleprobs > 0))
  expect_true(f$missing.mass < 1e-4)          # it was about 1
  expect_equal(f$probne0, exact$probne0, tolerance = 1e-4)
  # 20 of the 38 models (from the BAS stage only): Basu's ratio overestimates
  # the missing mass (0.16 for 0.011 here)
  set.seed(1)
  f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
              method = "MCMC+BAS", postprob.method = "BFPS_Basu", n.models = 20,
              burnin.iterations = 500, train.iterations = 1000)
  expect_true(f$missing.mass > 0 && f$missing.mass < 0.25)
  expect_equal(f$probne0, exact$probne0, tolerance = 0.05)
  run <- function(...) {
    set.seed(1)
    bas.glm(satell ~ color * spine * width + weight, data = crabs,
            family = poisson(), betaprior = EB.local(), modelprior = uniform(),
            force.heredity = TRUE, ...)
  }
  check_all(run(method = "MCMC+BAS", postprob.method = "BFPS_Basu", n.models = 38,
                burnin.iterations = 500, train.iterations = 1000),
            run(method = "BAS"))
  # without constraints: the marginals are the probabilities of the tree,
  # and the models of the BAS stage all have q > 0 (with q from the
  # marginal inclusion probabilities, a variable not visited in the MCMC
  # stage had q = 0 and its models were left out)
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(1)
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", postprob.method = "BFPS_Basu",
              n.models = 1000, modelprior = uniform())
  expect_true(all(b$sampleprobs > 0))
  expect_true(all(b$Pq[-1] > 0 & b$Pq[-1] < 1))
  expect_equal(b$Pq[1], 1)
})
