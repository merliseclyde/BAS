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
                method = "ASI", MCMC.iterations = 20000, burnin.iterations = 2000)
    # the models stored have the marginal likelihoods and priors of BAS
    k <- match(key(f), key(ex))
    expect_false(any(is.na(k)))
    expect_false(any(duplicated(k)))
    expect_equal(f$logmarg, ex$logmarg[k], tolerance = 1e-10)
    expect_equal(f$logprior, ex$logprior[k], tolerance = 1e-10)
    # Rao-Blackwellized and frequency PIPs
    expect_lt(max(abs(f$probne0.RB - ex$probne0)), 0.03)
    expect_lt(max(abs(f$probne0.MCMC - ex$probne0)), 0.04)
    expect_equal(f$probne0, f$probne0.MCMC)
    expect_equal(sum(f$freq), 20000)
    expect_true(f$accept > 0 && f$accept < 1)
    expect_true(f$zeta > 0 && f$zeta < 1)
  }
})

test_that("ASI with the other priors on coefficients and renormalize", {
  data(Hald)
  ex <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  set.seed(2)
  f <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform(),
              method = "ASI", MCMC.iterations = 4000, renormalize = TRUE,
              asi.control = list(nchains = 2, tau = 0.3))
  # only accepted models are stored: those visited carry almost all of the
  # posterior probability, and the renormalized estimates are close
  key <- function(f) vapply(f$which, paste, "", collapse = ",")
  k <- match(key(f), key(ex))
  expect_false(any(is.na(k)))
  expect_gt(sum(ex$postprobs[k]), 0.999)
  expect_equal(f$probne0, ex$probne0, tolerance = 1e-3)
  expect_lt(max(abs(f$probne0.RB - ex$probne0)), 0.03)
  # the methods for the object
  expect_silent(coef(f))
  expect_silent(predict(f))
  expect_output(print(summary(f)))
  # include.always
  g <- bas.lm(Y ~ ., data = Hald, method = "ASI", include.always = ~ X4,
              MCMC.iterations = 500)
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
              burnin.iterations = 500)
  expect_true(all(is.finite(f$probne0.RB)))
  expect_true(all(f$probne0.RB >= 0 & f$probne0.RB <= 1))
  expect_true(all(f$rank <= n))
})
