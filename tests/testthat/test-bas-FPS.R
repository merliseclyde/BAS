# Estimators of the posterior distribution from a sample of models
# (postprob.method and bfps.model in bas.lm() and bas.glm()): checked
# against the R reference implementation (R/FPS-estimators.R) and against
# enumeration.

ref <- function(f, est, n.draws) {
  bm <- if (is.null(f$bfps.model)) list(variance = "Basu", size = "q") else f$bfps.model
  BAS:::.fps.estimates(est, f$logmarg, f$logprior, log(f$sampleprobs),
                       f$freq, f$which, f$n.vars, n.draws, f$Pq,
                       bm$variance, bm$size)
}

# the estimators with q: HT, HH, and BFPS with its four super-population
# models
q.variants <- list(
  HT = list(postprob.method = "HT"),
  HH = list(postprob.method = "HH"),
  Basu.q = list(postprob.method = "BFPS"),
  GS.q = list(postprob.method = "BFPS", bfps.model = list(variance = "GS")),
  Basu.pi = list(postprob.method = "BFPS", bfps.model = list(size = "pi")),
  GS.pi = list(postprob.method = "BFPS",
               bfps.model = list(variance = "GS", size = "pi")))

test_that("AMCMC importance sampling estimators agree with the R reference", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  fits <- list()
  for (v in names(q.variants)) {
    set.seed(1)
    f <- do.call(bas.lm, c(list(y ~ ., data = UScrime, method = "AMCMC",
                                modelprior = uniform(), burnin.iterations = 0,
                                train.iterations = 1000, MCMC.iterations = 1500),
                           q.variants[[v]]))
    est <- q.variants[[v]]$postprob.method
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
      expect_null(f$bfps.model)
    } else {
      expect_equal(sum(f$postprobs), 1 - f$missing.mass)
      expect_equal(sum(f$postprobs.bma), 1)
    }
    fits[[v]] <- f
  }
  expect_equal(fits$GS.pi$bfps.model, list(variance = "GS", size = "pi"))
  expect_equal(fits$Basu.q$bfps.model, list(variance = "Basu", size = "q"))
  # GS with pi is the HT form, with x = 1 - exp(-tau q): C = sum_S m / x and
  # the BMA weights are proportional to m / x
  w <- fits$GS.pi$postprobs.bma
  lw <- fits$GS.pi$logmarg + fits$GS.pi$logprior
  lx <- lw - log(w) - fits$GS.pi$logC
  expect_equal(fits$GS.pi$logC, BAS:::.log.sum.exp(lw - lx))
  expect_true(all(lx <= 0))
  # the BMA estimates use postprobs.bma
  cf <- coef(fits$Basu.q)
  w <- fits$Basu.q$postprobs.bma
  expect_equal(sort(cf$postprobs, decreasing = TRUE), sort(w / sum(w), decreasing = TRUE))
})

test_that("estimators are close to the enumeration", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, method = "BAS", modelprior = uniform(),
               n.models = 2^15)
  logC <- BAS:::.log.sum.exp(ex$logmarg + ex$logprior)
  # not Basu with size pi: equal weights for the ratios m / x of the models
  # with x near 1 (large q), which do not follow m = x beta (log C +0.21
  # here); GS gives them weight 1 - x
  for (v in setdiff(names(q.variants), "Basu.pi")) {
    set.seed(2)
    f <- do.call(bas.lm, c(list(y ~ ., data = UScrime, method = "AMCMC",
                                modelprior = uniform(), burnin.iterations = 0,
                                train.iterations = 2000, MCMC.iterations = 4000),
                           q.variants[[v]]))
    missing <- -expm1(BAS:::.log.sum.exp(f$logmarg + f$logprior) - logC)
    expect_lt(sqrt(mean((f$probne0 - ex$probne0)^2)), 0.03)
    expect_lt(abs(f$missing.mass - missing), 0.1)
    expect_lt(abs(f$logC - logC), 0.25)
  }
})

test_that("BFPS is exact, and HT close, when every model is sampled", {
  data(Hald)
  exact <- bas.lm(Y ~ ., data = Hald, modelprior = uniform())
  for (v in names(q.variants)[-2]) {
    set.seed(3)
    # delta = 0.2: every model has q > 0.2^4, and is drawn in 20000 draws
    f <- do.call(bas.lm, c(list(Y ~ ., data = Hald, method = "AMCMC", delta = 0.2,
                                modelprior = uniform(), burnin.iterations = 0,
                                train.iterations = 500, MCMC.iterations = 20000),
                           q.variants[[v]]))
    expect_equal(f$n.models, 16)
    # BFPS is exact (sum_S q = 1); HT only as pi_i -> 1 for every model
    tol <- if (v == "HT") 1e-3 else 1e-10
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
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  for (v in names(q.variants)[3:6]) {
    for (tp in c("independent", "dependent")) {
      set.seed(42)
      f <- do.call(bas.lm, c(list(Y ~ ., data = Hald, method = "MCMC+BAS",
                                  tree.prob = tp, burnin.iterations = 0,
                                  train.iterations = 100, n.models = 16,
                                  modelprior = uniform()), q.variants[[v]]))
      expect_equal(f$postprob.method, "BFPS")
      expect_false(f$keep.first.stage)
      expect_equal(f$n.models, 16)
      expect_equal(f$missing.mass, 0, tolerance = 1e-10)
      k <- match(key(exact), key(f))
      expect_equal(f$postprobs[k], exact$postprobs, tolerance = 1e-10)
      expect_equal(f$probne0, exact$probne0, tolerance = 1e-10)
      expect_equal(f$Pq[1], 1)
      # fewer models: the R reference, with q from the sampling probabilities
      set.seed(4)
      b <- do.call(bas.lm, c(list(y ~ ., data = UScrime, method = "MCMC+BAS",
                                  tree.prob = tp, burnin.iterations = 0,
                                  train.iterations = 300, n.models = 500,
                                  modelprior = uniform()), q.variants[[v]]))
      r <- ref(b, "BFPS", 1)
      expect_equal(b$postprobs, r$postprobs, tolerance = 1e-10)
      expect_equal(b$probne0, r$probne0, tolerance = 1e-10)
      expect_equal(b$postprobs.bma, r$postprobs.bma, tolerance = 1e-10)
      expect_equal(b$missing.mass, r$missing.mass, tolerance = 1e-10)
      expect_equal(b$logC, r$logC, tolerance = 1e-10)
    }
  }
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
  expect_equal(f$postprob.method, "BFPS")
  suppressWarnings(expect_error(
    bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", FPS = "other"), "FPS must be"))
  # estimator: the old names
  for (old in c("renormalized", "BFPS", "Bayes_Basu")) {
    lifecycle::expect_deprecated(
      f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", estimator = old,
                  burnin.iterations = 0, train.iterations = 100, n.models = 16))
    expect_equal(f$postprob.method,
                 if (old == "renormalized") "normalize.ML" else "BFPS")
  }
  lifecycle::expect_deprecated(
    f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", estimator = "HH",
                MCMC.iterations = 500))
  expect_equal(f$postprob.method, "HH")
  # Bayes_HT: the HT form, BFPS with the GS model and size pi
  lifecycle::expect_deprecated(
    f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", estimator = "Bayes_HT",
                MCMC.iterations = 500))
  expect_equal(f$postprob.method, "BFPS")
  expect_equal(f$bfps.model, list(variance = "GS", size = "pi"))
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
                      postprob.method = "HT"), "inclusion probabilities")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS",
                      postprob.method = "Bayes_HT"), "must be one of")
  # bfps.model
  for (bad in list(list(variance = "other"), list(size = "other"), "GS",
                   list(other = 1), list("GS"))) {
    expect_error(bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS",
                        postprob.method = "BFPS", bfps.model = bad), "bfps.model")
  }
  expect_warning(bas.lm(Y ~ ., data = Hald, bfps.model = list(variance = "GS")),
                 "ignored")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      importance.sampling = TRUE, postprob.method = "MC.freq"),
               "importance.sampling = TRUE")
  expect_output(print(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                             postprob.method = "BFPS",
                             bfps.model = list(variance = "GS", size = "pi"),
                             MCMC.iterations = 500)),
                "BFPS \\(GS, pi\\)")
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
  for (est in c("normalize.ML", "BFPS")) {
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
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", postprob.method = "BFPS",
              tree.prob = "dependent", burnin.iterations = 0, train.iterations = 1000, n.models = 500,
              modelprior = uniform())
  expect_false(any(duplicated(key(b))))
  r <- ref(b, "BFPS", 1)
  expect_equal(b$probne0, r$probne0, tolerance = 1e-10)
  expect_equal(b$postprobs, r$postprobs, tolerance = 1e-10)
  expect_equal(b$missing.mass, r$missing.mass, tolerance = 1e-10)
  expect_true(all(b$Pq[-1] >= 0.025 & b$Pq[-1] <= 0.975))
  expect_lt(sum(b$sampleprobs), 1)
  # ignored with the other methods
  expect_warning(bas.lm(Y ~ ., data = Hald, tree.prob = "dependent"), "ignored")
})

test_that("sampling without replacement never repeats a model (dependent tree)", {
  skip_on_cran()
  # the mass of a branch whose models had all been sampled was left at
  # rounding level rather than 0, and scaled up as the other branches were
  # exhausted: near the end of the enumeration, with q of the models left
  # below that level, these seeds sampled 3 and 1 models twice (and missed
  # as many), so that q summed to more than 1
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  for (seed in c(9, 10)) {
    set.seed(seed)
    f <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", n.models = 2^15,
                burnin.iterations = 256, train.iterations = 1024, update = 2^16,
                postprob.method = "BFPS", tree.prob = "dependent")
    expect_equal(length(f$which), 2^15)
    expect_false(any(duplicated(key(f))))
    expect_equal(sum(f$sampleprobs), 1, tolerance = 1e-10)
    # R is at rounding level, times m / q of the models with the smallest q
    expect_lt(f$missing.mass, 1e-6)
  }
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
  dep <- rmse("dependent", "BFPS")
  expect_lt(dep, rmse("dependent", "normalize.ML"))
  expect_lt(dep, rmse("independent", "BFPS"))
  expect_lt(dep, 0.03)
})

test_that("Pq of the dependent tree: from the tree, with error a fraction of R", {
  # with update larger than the run, q is the proposal learned in the MCMC
  # stage, the same for every n.models with the same seed, and the run that
  # samples all of the models gives P_q(gamma_j = 1) exactly
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  run <- function(nm) {
    set.seed(11)
    bas.lm(y ~ M + Ed + Po1 + NW + U2 + Ineq + Prob + Time, data = UScrime,
           method = "MCMC+BAS", tree.prob = "dependent", postprob.method = "BFPS",
           burnin.iterations = 50, train.iterations = 200, n.models = nm,
           update = 1e6, modelprior = uniform())
  }
  all <- run(256)
  expect_false(any(duplicated(key(all))))
  expect_equal(sum(all$sampleprobs), 1, tolerance = 1e-10)
  exact <- colSums(which.matrix(all$which, all$n.vars) * all$sampleprobs)
  expect_equal(all$Pq, exact, tolerance = 1e-10)
  for (nm in c(32, 128)) {
    f <- run(nm)
    expect_equal(f$sampleprobs, all$sampleprobs[match(key(f), key(all))],
                 tolerance = 1e-12)
    # simulating P_q from the root of the tree had an error of about 1e-3,
    # up to 25 times R here
    R <- 1 - sum(f$sampleprobs)
    expect_lt(max(abs(f$Pq - exact)), 0.02 * R)
  }
})

test_that("the dependent tree with force.heredity", {
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  data(Hald)
  exact <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE,
                  modelprior = uniform())
  for (nm in c(40, exact$n.models)) {
    set.seed(10)
    f <- bas.lm(Y ~ .^2, data = Hald, method = "MCMC+BAS", force.heredity = TRUE,
                tree.prob = "dependent", postprob.method = "BFPS",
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
  # with keep.first.stage = FALSE (always with BFPS) the models of the
  # MCMC stage are dropped, and the BAS stage samples n.models models from a
  # new tree (so that it may draw them again)
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  for (pm in c("BFPS", "normalize.ML")) {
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
    if (pm == "BFPS") {
      r <- ref(b, "BFPS", 1)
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
                      postprob.method = "BFPS", keep.first.stage = TRUE),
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
    f <- fit(42, postprob.method = "BFPS", tree.prob = tp, n.models = 2^7,
             burnin.iterations = 10, train.iterations = 100)
    expect_equal(f$postprob.method, "BFPS")
    expect_false(f$keep.first.stage)
    expect_equal(f$n.models, 2^7)
    expect_equal(f$tree.prob, tp)
    expect_equal(f$missing.mass, 0, tolerance = 1e-10)
    k <- match(key(exact), key(f))
    expect_false(anyNA(k))
    expect_equal(f$postprobs[k], exact$postprobs, tolerance = 1e-8)
    expect_equal(f$probne0, exact$probne0, tolerance = 1e-8)
    # fewer models: the R reference, with the models of the BAS stage only
    for (v in names(q.variants)[4:6]) {
      g <- fit(4, postprob.method = "BFPS", tree.prob = tp, n.models = 40,
               burnin.iterations = 10, train.iterations = 80,
               bfps.model = q.variants[[v]]$bfps.model)
      r <- ref(g, "BFPS", 1)
      expect_equal(g$bfps.model$size, if (v == "GS.q") "q" else "pi")
      expect_equal(g$probne0, r$probne0, tolerance = 1e-10)
      expect_equal(g$postprobs.bma, r$postprobs.bma, tolerance = 1e-10)
      expect_equal(g$logC, r$logC, tolerance = 1e-10)
    }
    b <- fit(4, postprob.method = "BFPS", tree.prob = tp, n.models = 40,
             burnin.iterations = 10, train.iterations = 80)
    expect_equal(b$n.models, 40)
    r <- ref(b, "BFPS", 1)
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
  expect_equal(e$postprob.method, "BFPS")
  lifecycle::expect_deprecated(
    e <- bas.glm(type ~ ., data = Pima.tr, method = "MCMC", MCMC.iterations = 500,
                 betaprior = bic.prior(), family = binomial(), renormalize = TRUE))
  expect_equal(e$postprob.method, "normalize.ML")
  expect_equal(e$postprobs, e$postprobs.RN)
  expect_error(bas.glm(type ~ ., data = Pima.tr, method = "MCMC+BAS",
                       betaprior = Jeffreys(), family = binomial(),
                       postprob.method = "BFPS"), "Jeffreys")
  expect_error(fit(1, thin = 0), "thin")
  expect_error(bas.glm(type ~ ., data = Pima.tr, method = "BAS",
                       betaprior = bic.prior(), family = binomial(),
                       postprob.method = "BFPS"), "not available")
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
  f <- run(method = "MCMC+BAS", tree.prob = "dependent", postprob.method = "BFPS",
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
              method = "MCMC+BAS", postprob.method = "BFPS", n.models = 38,
              burnin.iterations = 500, train.iterations = 1000)
  check_all(f, exact)
  set.seed(1)
  f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
              method = "MCMC+BAS", postprob.method = "BFPS", n.models = 30,
              burnin.iterations = 500, train.iterations = 1000)
  expect_true(all(f$sampleprobs > 0))
  expect_true(f$missing.mass < 1e-4)          # it was about 1
  expect_equal(f$probne0, exact$probne0, tolerance = 1e-4)
  # 20 of the 38 models (from the BAS stage only): Basu's ratio overestimates
  # the missing mass (0.16 for 0.011 here)
  set.seed(1)
  f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
              method = "MCMC+BAS", postprob.method = "BFPS", n.models = 20,
              burnin.iterations = 500, train.iterations = 1000)
  expect_true(f$missing.mass > 0 && f$missing.mass < 0.25)
  expect_equal(f$probne0, exact$probne0, tolerance = 0.05)
  run <- function(...) {
    set.seed(1)
    bas.glm(satell ~ color * spine * width + weight, data = crabs,
            family = poisson(), betaprior = EB.local(), modelprior = uniform(),
            force.heredity = TRUE, ...)
  }
  check_all(run(method = "MCMC+BAS", postprob.method = "BFPS", n.models = 38,
                burnin.iterations = 500, train.iterations = 1000),
            run(method = "BAS"))
  # without constraints: the marginals are the probabilities of the tree,
  # and the models of the BAS stage all have q > 0 (with q from the
  # marginal inclusion probabilities, a variable not visited in the MCMC
  # stage had q = 0 and its models were left out)
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  set.seed(1)
  b <- bas.lm(y ~ ., data = UScrime, method = "MCMC+BAS", postprob.method = "BFPS",
              n.models = 1000, modelprior = uniform())
  expect_true(all(b$sampleprobs > 0))
  expect_true(all(b$Pq[-1] > 0 & b$Pq[-1] < 1))
  expect_equal(b$Pq[1], 1)
})
