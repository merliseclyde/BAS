# method = "ASI": the adaptively scaled individual adaptation sampler of
# Griffin, Latuszynski and Steel (2021)

test_that("ASI agrees with the enumeration", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  for (mp in list(uniform(), beta.binomial(1, 1), Bernoulli(0.3))) {
    ex <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", modelprior = mp)
    set.seed(1)
    f <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", modelprior = mp,
                method = "ASI", MCMC.iterations = 20000, burnin.iterations = 2000,
                asi.control = list(RB = TRUE))
    # the models stored have the marginal likelihoods and priors of BAS
    k <- match(key(f), key(ex))
    expect_false(any(is.na(k)))
    expect_false(any(duplicated(k)))
    expect_equal(f$logmarg, ex$logmarg[k], tolerance = 1e-10)
    expect_equal(f$logprior, ex$logprior[k], tolerance = 1e-10)
    # the frequencies (the estimates of Griffin et al.) and the
    # Rao-Blackwellized PIPs (asi.control$RB)
    expect_lt(max(abs(f$probne0.RB - ex$probne0)), 0.03)
    expect_lt(max(abs(f$probne0.MCMC - ex$probne0)), 0.04)
    expect_equal(f$probne0, f$probne0.MCMC)
    expect_equal(sum(f$freq), 20000)
    expect_true(f$accept > 0 && f$accept < 1)
    expect_true(f$zeta > 0 && f$zeta < 1)
  }
})

test_that("ASI with the other priors on coefficients and normalize.ML", {
  data(Hald)
  ex <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  set.seed(2)
  f <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform(),
              method = "ASI", MCMC.iterations = 4000, postprob.method = "normalize.ML",
              asi.control = list(nchains = 2, tau = 0.3))
  # only accepted models are stored: those visited carry almost all of the
  # posterior probability, and the renormalized estimates are close
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  k <- match(key(f), key(ex))
  expect_false(any(is.na(k)))
  expect_gt(sum(ex$postprobs[k]), 0.999)
  expect_equal(f$probne0, ex$probne0, tolerance = 1e-3)
  expect_null(f$probne0.RB)
  # the methods for the object
  expect_silent(coef(f))
  expect_silent(predict(f))
  expect_output(print(summary(f)))
  # include.always
  g <- bas.lm(Y ~ ., data = Hald, method = "ASI", include.always = ~ X4,
              MCMC.iterations = 500, asi.control = list(RB = TRUE))
  expect_equal(g$probne0.RB[5], 1)
  expect_true(all(vapply(g$which, function(w) 4 %in% w, TRUE)))
})

test_that("asi.control is checked, and ASI ignores force.heredity", {
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI",
                      asi.control = list(chains = 2)), "unknown")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI",
                      asi.control = list(tau = 1)), "tau")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI",
                      asi.control = list(nchains = 0)), "nchains")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI",
                      asi.control = list(nu = -1)), "nu")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI", asi.control = 1), "list")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI",
                      asi.control = list(adapt = "never")), "adapt")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI",
                      asi.control = list(RB = NA)), "RB")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "ASI",
                      asi.control = list(start = "best")), "start")
  expect_warning(bas.lm(Y ~ ., data = Hald, asi.control = list(nchains = 2)),
                 "ignored")
  expect_warning(bas.lm(Y ~ .^2, data = Hald, method = "ASI", force.heredity = TRUE,
                        MCMC.iterations = 200), "force.heredity")
  # a single model
  f <- bas.lm(Y ~ ., data = Hald, method = "ASI", n.models = 1)
  expect_equal(f$n.models, 1)
})

test_that("ASI with collinear and p > n designs", {
  set.seed(3)
  n <- 20
  X <- matrix(rnorm(n * 30), n, 30)
  X[, 2] <- X[, 1]            # an exact copy
  y <- X[, 1] + rnorm(n)
  d <- data.frame(y = y, X)
  f <- bas.lm(y ~ ., data = d, method = "ASI", prior = "hyper-g-n",
              modelprior = beta.binomial(1, 1), MCMC.iterations = 3000,
              burnin.iterations = 500, asi.control = list(nchains = 5, RB = TRUE))
  expect_true(all(is.finite(f$probne0.RB)))
  expect_true(all(f$probne0.RB >= 0 & f$probne0.RB <= 1))
  expect_true(all(is.finite(f$probne0)))
  expect_true(all(f$probne0 >= 0 & f$probne0 <= 1))
  expect_true(all(f$rank <= n))
})

test_that("ASI adapts throughout or in the burnin only", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, prior = "BIC", modelprior = uniform())
  for (ad in c("always", "burnin")) {
    set.seed(4)
    f <- bas.lm(y ~ ., data = UScrime, prior = "BIC", modelprior = uniform(),
                method = "ASI", MCMC.iterations = 20000, burnin.iterations = 5000,
                asi.control = list(adapt = ad))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.05)
    expect_equal(sum(f$freq), 20000)
  }
  # the same seed gives the same chains
  set.seed(4)
  g <- bas.lm(y ~ ., data = UScrime, prior = "BIC", modelprior = uniform(),
              method = "ASI", MCMC.iterations = 20000, burnin.iterations = 5000,
              asi.control = list(adapt = "burnin"))
  expect_equal(g$probne0, f$probne0)
})

test_that("train.iterations is checked", {
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC", train.iterations = 0),
               "positive")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", tree.prob = "dependent",
                      train.iterations = 0), "positive")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", train.iterations = -1),
               "non-negative")
  expect_warning(bas.lm(Y ~ ., data = Hald, method = "MCMC", train.iterations = 10,
                        MCMC.iterations = 100), "ignored")
  # the default for MCMC+BAS: n.models training iterations, counted
  set.seed(1)
  f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", n.models = 10,
              burnin.iterations = 50)
  expect_equal(sum(f$freq), 10)
})

test_that("ASI chains started at the initial model", {
  # with chains started from the prior inclusion probability (0.5 under the
  # default beta-binomial(1, 1)), a chain started at a large model can be
  # trapped: the proposal drops most of its variables at once, and the
  # correction for the reverse move rejects it.  start = "initial" starts
  # every chain at initial_model (the null model by default)
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, prior = "BIC")
  set.seed(5)
  f <- bas.lm(y ~ ., data = UScrime, prior = "BIC", method = "ASI",
              MCMC.iterations = 20000, burnin.iterations = 4000,
              asi.control = list(start = "initial", adapt = "burnin"))
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.05)
  # the first model stored is the initial (null) model
  expect_equal(f$which[[1]], 0)
})

test_that("ASI rejects the proposals of prior probability 0", {
  # the truncated prior gives the models with more than 2 variables
  # probability 0
  data(Hald)
  set.seed(1)
  f <- bas.lm(Y ~ ., data = Hald, method = "ASI", modelprior = tr.beta.binomial(1, 1, 2),
              MCMC.iterations = 2000, burnin.iterations = 200)
  ex <- bas.lm(Y ~ ., data = Hald, method = "BAS", modelprior = tr.beta.binomial(1, 1, 2))
  expect_lte(max(f$size), 3)                    # with the intercept
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.05)
})

test_that("lazy X'X (options(BAS.xtx.mb)) gives the same results", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  fits <- function() {
    run <- function(...) {
      set.seed(11)
      f <- bas.lm(y ~ ., data = UScrime, ...)
      list(f$probne0, f$logmarg, f$which, coef(f)$postmean)
    }
    list(run(method = "MCMC", MCMC.iterations = 2000),
         run(method = "ASI", MCMC.iterations = 2000),
         run(method = "AMCMC", MCMC.iterations = 2000, burnin.iterations = 200),
         run(method = "AMCMC", MCMC.iterations = 2000, burnin.iterations = 200,
             amcmc.control = list(active = 6)),
         run(method = "MCMC", MCMC.iterations = 2000, prior = ridge_hyper_g()),
         run(method = "ASI", MCMC.iterations = 2000, prior = ridge_fixed(4)))
  }
  old <- options(BAS.xtx.mb = 512)
  on.exit(options(old))
  dense <- fits()
  options(BAS.xtx.mb = 0)
  # equal to rounding: an optimized BLAS (dsyrk) may round X'X differently
  # from the lazy dot products
  expect_equal(fits(), dense)
  expect_error(bas.lm(y ~ ., data = UScrime, prior = "ZS-full", method = "MCMC",
                      MCMC.iterations = 100), "ZS-full")
})

test_that("ASI with a truncated model prior starts from sparse models", {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, method = "BAS", n.models = 2^15,
               modelprior = tr.poisson(4, 10))
  set.seed(2)
  f <- bas.lm(y ~ ., data = UScrime, method = "ASI", MCMC.iterations = 20000,
              modelprior = tr.poisson(4, 10))
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.05)
  set.seed(2)
  f <- bas.lm(y ~ ., data = UScrime, method = "ASI", MCMC.iterations = 20000,
              modelprior = tr.beta.binomial(1, 1, 10))
  ex <- bas.lm(y ~ ., data = UScrime, method = "BAS", n.models = 2^15,
               modelprior = tr.beta.binomial(1, 1, 10))
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.05)
})
