# method = "TGS": weighted tempered Gibbs sampling of Zanella and Roberts
# (2019), src/lm_tgs.c

test_that("TGS agrees with enumeration on UScrime", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  # 40 runs of 1e4 iterations (JZS with BB(1, 1), and the g-prior with a
  # truncated Poisson): largest |z| of the mean errors of the 15 PIPs 1.8
  # (Rao-Blackwellized) and 1.8 (weighted frequencies), so no bias
  for (cf in list(list("JZS", 1, beta.binomial(1, 1)),
                  list("g-prior", 47, Bernoulli(0.2)))) {
    ex <- bas.lm(y ~ ., data = UScrime, prior = cf[[1]], alpha = cf[[2]],
                 modelprior = cf[[3]], method = "BAS", n.models = 2^15)
    set.seed(1)
    tg <- bas.lm(y ~ ., data = UScrime, prior = cf[[1]], alpha = cf[[2]],
                 modelprior = cf[[3]], method = "TGS",
                 burnin.iterations = 1000, MCMC.iterations = 40000)
    # the estimates are the Rao-Blackwellized ones
    expect_equal(tg$probne0, tg$probne0.RB)
    expect_lt(max(abs(tg$probne0.RB - ex$probne0)), 0.015)
    expect_lt(max(abs(tg$probne0.MCMC - ex$probne0)), 0.03)
    # the weights of the models: the weighted frequencies of the models
    expect_equal(sum(tg$freq), 40000)
    expect_equal(tg$postprobs, tg$freq / sum(tg$freq))
    pe <- setNames(ex$postprobs, vapply(ex$which, paste, "", collapse = ","))
    pt <- setNames(tg$postprobs, vapply(tg$which, paste, "", collapse = ","))
    expect_lt(max(abs(pt - pe[names(pt)])), 0.02)
    expect_gt(tg$ess, 1000)
    expect_equal(tg$n.singular, 0L)
  }
})

test_that("TGS keeps a truncated model prior and include.always", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
               modelprior = tr.power.prior(1, 6), method = "BAS", n.models = 2^15)
  set.seed(2)
  tg <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
               modelprior = tr.power.prior(1, 6), method = "TGS",
               burnin.iterations = 1000, MCMC.iterations = 30000)
  # no model above the truncation (6 variables and the intercept)
  expect_lte(max(tg$size), 7)
  expect_true(all(is.finite(tg$logprior)))
  expect_lt(max(abs(tg$probne0 - ex$probne0)), 0.015)
  # include.always, two chains, and only the initial models stored
  ex <- bas.lm(y ~ ., data = UScrime, prior = "JZS", modelprior = uniform(),
               include.always = ~ M + Ed, method = "BAS", n.models = 2^15)
  set.seed(3)
  tg <- bas.lm(y ~ ., data = UScrime, prior = "JZS", modelprior = uniform(),
               include.always = ~ M + Ed, method = "TGS",
               burnin.iterations = 1000, MCMC.iterations = 30000,
               tgs.control = list(nchains = 2, keep.models = FALSE, start = "initial"))
  expect_equal(tg$probne0[match(c("M", "Ed"), tg$namesx)], c(1, 1))
  expect_lt(max(abs(tg$probne0 - ex$probne0)), 0.015)
  expect_lte(tg$n.models, 2)
  # a ridge prior with g fixed
  ex <- bas.lm(y ~ ., data = UScrime, prior = ridge_fixed(9, scaled.X = FALSE),
               modelprior = Bernoulli(0.3), method = "BAS", n.models = 2^15)
  set.seed(4)
  tg <- bas.lm(y ~ ., data = UScrime, prior = ridge_fixed(9, scaled.X = FALSE),
               modelprior = Bernoulli(0.3), method = "TGS",
               burnin.iterations = 1000, MCMC.iterations = 30000)
  expect_lt(max(abs(tg$probne0 - ex$probne0)), 0.015)
})

test_that("tgs.control and the settings TGS refuses are checked", {
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS", tgs.control = 1),
               "must be a list")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS", tgs.control = list(kk = 1)),
               "unknown components")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS", tgs.control = list(k = 0)),
               "must be positive")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS",
                      tgs.control = list(nchains = 0)), "positive integer")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS",
                      tgs.control = list(keep.models = NA)), "TRUE or FALSE")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS",
                      tgs.control = list(start = "x")), "\"prior\" or \"initial\"")
  expect_warning(bas.lm(Y ~ ., data = Hald, method = "MCMC", MCMC.iterations = 100,
                        tgs.control = list(k = 2)), "only used with method = \"TGS\"")
  # factors under heredity: one flip at a time cannot move them
  skip_if_not_installed("glmbb")
  data(crabs, package = "glmbb")
  expect_error(bas.lm(log(satell + 1) ~ color * spine * width + weight, data = crabs,
                      force.heredity = TRUE, method = "TGS", MCMC.iterations = 1000),
               "columns of a factor")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS",
                      prior = ridge_half_cauchy()), "not available")
  # p > n without a truncated prior: the chain reaches a singular X'X, or a
  # perfect fit (infinite marginal likelihoods under the g-prior)
  set.seed(1)
  d <- data.frame(y = rnorm(8), matrix(rnorm(8 * 15), 8))
  expect_error(suppressWarnings(bas.lm(y ~ ., data = d, method = "TGS", prior = "g-prior",
                                       alpha = 8, modelprior = uniform(),
                                       MCMC.iterations = 2000)),
               "singular|no variable can be flipped")
  # exactly collinear columns: a model with both is singular
  H <- Hald
  H$X5 <- H$X1
  set.seed(1)
  expect_error(bas.lm(Y ~ ., data = H, method = "TGS", MCMC.iterations = 5000), "singular")
  # only the null model has positive prior probability
  expect_error(bas.lm(Y ~ ., data = Hald, method = "TGS", modelprior = tr.poisson(2, 0),
                      MCMC.iterations = 100), "no variable can be flipped")
  # a single model is fit with method = "BAS"
  expect_equal(bas.lm(Y ~ ., data = Hald, method = "TGS", n.models = 1)$n.models, 1)
})

test_that("TGS with heredity: flips that break it are not made (Hald)", {
  skip_on_cran()
  data(Hald)
  for (pr in c("g-prior", "JZS")) {
    ex <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform(),
                 prior = pr, alpha = 13)
    set.seed(2)
    f <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform(),
                prior = pr, alpha = 13, method = "TGS", MCMC.iterations = 1e5,
                burnin.iterations = 2000, tgs.control = list(nchains = 2))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.01)
    # every model visited satisfies heredity
    ok <- vapply(f$which, function(w) {
      m <- rep(0, ncol(f$parents)); m[w + 1] <- 1
      all(f$parents[m == 1, m == 0, drop = FALSE] == 0)
    }, logical(1))
    expect_true(all(ok))
    expect_true(all(is.finite(f$logprior)))
  }
})
