context("AMCMC bas.lm")

# AMCMC is the adaptive Metropolis-Hastings sampler with the coupled
# dependent-Bernoulli proposal (src/lm_amcmc_growable.c, amcmc-funs.c);
# the reference is the posterior by enumeration.

crime <- function() {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  UScrime
}

test_that("AMCMC estimates the inclusion probabilities of UScrime", {
  d <- crime()
  exact <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  rmse <- function(f) sqrt(mean((f$probne0 - exact$probne0)^2))
  set.seed(1)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 20000)
  expect_lt(rmse(f), 0.015)
  expect_equal(sum(f$freq), 20000)
  # the estimates are the frequencies after burnin and training
  expect_equal(f$probne0, f$probne0.MCMC)
  # each setting of the proposal: zeta < 1, the independence sampler,
  # forgetting, no reordering, no Rao-Blackwellization in the burnin,
  # the sums of squares centred at their own mean
  for (ctrl in list(list(zeta = 0.5), list(eps = 1), list(eps = 0),
                    list(forget = TRUE), list(reorder = 0), list(RB = FALSE),
                    list(center = FALSE), list(burnin = "add-delete-swap"),
                    list(burnin = "ASI"), list(burnin = "PARNI"),
                    list(burnin = "ASI", burnin.fraction = 0.25),
                    list(burnin = "PARNI", burnin.fraction = 0.1, chains = 1),
                    list(burnin = "PARNI", parni.size = 2),
                    list(local.moves = "PARNI"),
                    list(burnin = "add-delete-swap", local = 0.3, local.moves = "add-delete-swap"),
                    list(local = 0))) {
    set.seed(2)
    g <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 20000,
                amcmc.control = ctrl)
    expect_lt(rmse(g), 0.03)
  }
  # importance sampling from the proposal frozen after the training
  set.seed(3)
  h <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 20000,
              importance.sampling = TRUE)
  expect_lt(rmse(h), 0.03)
  expect_true(all(h$sampleprobs[h$freq > 0] > 0))
})

test_that("weak shrinkage of the covariance is worse (self-reinforcement)", {
  d <- crime()
  exact <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  err <- function(lambda) {
    mean(sapply(1:3, function(s) {
      set.seed(s)
      f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 10000,
                  lambda = lambda)
      sqrt(mean((f$probne0 - exact$probne0)^2))
    }))
  }
  # the default lambda = 65 n + 1 against lambda = n + 2 (prior worth one
  # observation), n = 15
  expect_lt(err(NULL), err(17))
})

test_that("the Rao-Blackwellized burnin helps short runs", {
  d <- crime()
  exact <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  err <- function(RB) {
    mean(sapply(1:3, function(s) {
      set.seed(s)
      f <- bas.lm(y ~ ., data = d, method = "AMCMC", burnin.iterations = 64,
                  train.iterations = 64, MCMC.iterations = 512,
                  amcmc.control = list(RB = RB))
      sqrt(mean((f$probne0 - exact$probne0)^2))
    }))
  }
  expect_lt(err(TRUE), err(FALSE))
})

test_that("importance sampling with a defensive mixture", {
  # the frequencies of the i.i.d. draws match the probabilities of the
  # proposal that are returned (sampleprobs), without and with the
  # independent component
  data(Hald)
  # independent (defensive.delta = 0) or flattened dependent component
  for (ctrl in list(list(defensive = 0), list(defensive = 0.5, defensive.delta = 0),
                    list(defensive = 0.5))) {
    set.seed(6)
    f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", burnin.iterations = 200,
                MCMC.iterations = 40000, importance.sampling = TRUE,
                amcmc.control = ctrl)
    k <- f$freq > 0
    expect_lt(max(abs(f$freq[k] / sum(f$freq) - f$sampleprobs[k])), 0.01)
    expect_true(all(f$Pq >= 0 & f$Pq <= 1))
  }
  # the estimates stay accurate, also with every draw from the defensive
  # component (for the independent one the marginals of the proposal are its
  # means)
  d <- crime()
  exact <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  for (ctrl in list(list(defensive = 0.2), list(defensive = 1),
                    list(defensive = 1, defensive.delta = 0))) {
    set.seed(7)
    h <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 20000,
                importance.sampling = TRUE, amcmc.control = ctrl)
    expect_lt(sqrt(mean((h$probne0 - exact$probne0)^2)), 0.03)
  }
})

test_that("Rao-Blackwellized estimates of the inclusion probabilities", {
  d <- crime()
  exact <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  rmse <- function(x) sqrt(mean((x - exact$probne0)^2))
  e <- sapply(1:3, function(s) {
    set.seed(s)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", burnin.iterations = 128,
                train.iterations = 128, MCMC.iterations = 1024,
                amcmc.control = list(RB.all = TRUE))
    expect_equal(sum(f$freq), 1024)
    expect_length(f$probne0.RB, 16)
    expect_equal(f$probne0.RB[1], 1)            # the intercept
    c(rmse(f$probne0.RB), rmse(f$probne0.MCMC))
  })
  expect_lt(mean(e[1, ]), mean(e[2, ]))
  # not returned without RB.all, or with importance sampling
  set.seed(4)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 500)
  expect_null(f$probne0.RB)
  set.seed(4)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 500,
              importance.sampling = TRUE, amcmc.control = list(RB.all = TRUE))
  expect_null(f$probne0.RB)
})

test_that("the Rao-Blackwellized burnin with a singular X'X", {
  # x2 duplicates x1: the conditionals of a model with both are not
  # computed, and its indicators are used
  set.seed(5)
  n <- 50
  x1 <- rnorm(n); x3 <- rnorm(n)
  d <- data.frame(y = x1 + rnorm(n), x1 = x1, x2 = x1, x3 = x3)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", burnin.iterations = 200,
              MCMC.iterations = 500, initial_model = c(1, 1, 1, 0))
  expect_equal(sum(f$freq), 500)
  expect_true(all(f$probne0 >= 0 & f$probne0 <= 1))
  # throughout the run: the indicators of the models with both
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", burnin.iterations = 0,
              MCMC.iterations = 500, initial_model = c(1, 1, 1, 0),
              amcmc.control = list(RB.all = TRUE))
  expect_true(all(f$probne0.RB >= 0 & f$probne0.RB <= 1))
})

test_that("AMCMC with all variables fixed", {
  data(Hald)
  set.seed(4)
  f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", initprobs = c(1, 1, 0, 1, 1),
              burnin.iterations = 10, MCMC.iterations = 100)
  expect_equal(f$n.models, 1)
  expect_equal(sum(f$freq), 100)
})

test_that("the moves of the burnin", {
  data(Hald)
  exact <- bas.lm(Y ~ ., data = Hald, method = "BAS", n.models = 16)
  # add-delete-swap with only flips (prob.rw = 1) or mostly swaps, and
  # ASI's proposal; the null model (a boundary of the flips) is visited
  for (k in list(list("add-delete-swap", 1), list("add-delete-swap", 0.2),
                 list("add-delete-swap", 0.5), list("ASI", 0.5))) {
    set.seed(4)
    f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", MCMC.iterations = 20000,
                burnin.iterations = 2000, prob.rw = k[[2]],
                amcmc.control = list(burnin = k[[1]]))
    expect_lt(max(abs(f$probne0 - exact$probne0)), 0.03)
    expect_equal(sum(f$freq), 20000)
  }
  # the burnin moves do not change the run without a burnin
  set.seed(5)
  a <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", MCMC.iterations = 500,
              burnin.iterations = 0, amcmc.control = list(burnin = "ASI"))
  set.seed(5)
  b <- bas.lm(Y ~ ., data = Hald, method = "AMCMC", MCMC.iterations = 500,
              burnin.iterations = 0)
  expect_equal(a$probne0, b$probne0)
})

test_that("the Rao-Blackwellized burnin does not change the posterior of the chain", {
  # 30 predictors of rank 3 up to noise of 1e-5: the marginal likelihoods
  # of the neighbours from the rank-one updates of the conditionals differ
  # from FitModel()'s.  They have their own table, so that the
  # Metropolis-Hastings ratio uses FitModel()'s: the add-delete-swap burnin
  # visits the same models with and without RB (with one table, 703 models
  # against 1356).
  set.seed(42)
  n <- 100
  Z <- matrix(rnorm(n * 3), n, 3)
  X <- Z %*% matrix(runif(90), 3, 30) + 1e-5 * matrix(rnorm(n * 30), n, 30)
  d <- data.frame(y = drop(X[, c(3, 10, 20)] %*% c(1, -1, 0.5)) + rnorm(n), X)
  run <- function(rb) {
    set.seed(1)
    bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 0,
           burnin.iterations = 2000, train.iterations = 1, keep.first.stage = TRUE,
           amcmc.control = list(burnin = "add-delete-swap", RB = rb))
  }
  a <- run(TRUE)
  b <- run(FALSE)
  # the models of the burnin (the training iteration uses the mean, which RB
  # changes)
  k <- min(a$n.models, b$n.models) - 1
  expect_gt(k, 1000)
  expect_identical(a$which[seq_len(k)], b$which[seq_len(k)])
  expect_equal(a$logmarg[seq_len(k)], b$logmarg[seq_len(k)])
})

test_that("several chains with mixed starts", {
  # n = p = 40, four predictors: a chain whose first proposals have half of
  # the variables can learn models of that size (they fit well when n = p)
  # and stay among them, and two chains with the same q0 learn the same
  # region; a second chain from a sparse q0 (the default: two chains) lets
  # the pooled proposal reach the posterior.  Only the default is checked:
  # whether the others are trapped depends on the random path (they are with
  # these seeds on macOS/arm64, not on Linux/x86_64)
  set.seed(10)
  X <- matrix(rnorm(40 * 40), 40, 40)
  d <- data.frame(y = drop(X[, 1:4] %*% c(2, -2, 1.5, 1)) + rnorm(40), X)
  set.seed(1)
  ref <- bas.lm(y ~ ., data = d, method = "MCMC", MCMC.iterations = 2e5)$probne0.MCMC
  err <- function(ctrl) {
    sapply(1:3, function(s) {
      set.seed(s)
      f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000,
                  burnin.iterations = 256, train.iterations = 256,
                  amcmc.control = ctrl)
      expect_equal(sum(f$freq), 2000)
      sqrt(mean((f$probne0 - ref)^2))
    })
  }
  expect_lt(max(err(list())), 0.02)

  # each chain's settings, and the paths of the pooling (the sums of squares
  # about the running means, no reordering at the pooling), with UScrime
  dc <- crime()
  exact <- bas.lm(y ~ ., data = dc, method = "BAS", n.models = 2^15)
  rmse <- function(f) sqrt(mean((f$probne0 - exact$probne0)^2))
  for (ctrl in list(list(chains = 2),
                    list(chains = 3, q0 = c(NA, 0.2, 0.3),
                         burnin = c("coupled", "add-delete-swap", "ASI")),
                    list(chains = 2, center = FALSE, reorder = 0),
                    list(chains = 2, RB.all = TRUE, forget = TRUE))) {
    set.seed(2)
    g <- bas.lm(y ~ ., data = dc, method = "AMCMC", MCMC.iterations = 20000,
                amcmc.control = ctrl)
    expect_lt(rmse(g), 0.03)
    expect_equal(sum(g$freq), 20000)
  }
  # without a burnin the chains share the proposal from the start; thinning
  # counts every thin-th iteration of each chain; importance sampling
  set.seed(3)
  g <- bas.lm(y ~ ., data = dc, method = "AMCMC", MCMC.iterations = 20000,
              burnin.iterations = 0, thin = 2, amcmc.control = list(chains = 2))
  expect_equal(sum(g$freq), 10000)
  expect_lt(rmse(g), 0.03)
  set.seed(3)
  h <- bas.lm(y ~ ., data = dc, method = "AMCMC", MCMC.iterations = 20000,
              importance.sampling = TRUE, amcmc.control = list(chains = 2))
  expect_lt(rmse(h), 0.03)
  # one chain with q0 is the start of initprobs = q0
  set.seed(4)
  a <- bas.lm(y ~ ., data = dc, method = "AMCMC", MCMC.iterations = 500,
              amcmc.control = list(chains = 1, q0 = 0.2))
  set.seed(4)
  b <- bas.lm(y ~ ., data = dc, method = "AMCMC", MCMC.iterations = 500,
              initprobs = c(1, rep(0.2, 15)), amcmc.control = list(chains = 1))
  expect_equal(a$probne0.MCMC, b$probne0.MCMC)
})

test_that("amcmc.control is checked", {
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC", amcmc.control = 1),
               "must be a list")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(tau = 1)), "unknown components")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(zeta = 2)), "zeta must be in")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(eps = -1)), "eps must be in")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(reorder = NA)), "reorder must be in")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(defensive = 1.5)), "defensive must be in")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(defensive.delta = 0.5)),
               "defensive.delta must be in")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(forget = "yes")), "forget must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(RB = NA)), "RB must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(RB.all = 1)), "RB.all must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(center = "no")), "center must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(burnin = "MCMC")), "burnin must be one of")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(burnin.fraction = 0)), "burnin.fraction must be in")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(parni.size = 0)), "parni.size must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(local.moves = "MCMC")), "local.moves must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(local = 1)), "local must be in")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(chains = 0)), "chains must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(chains = 2,
                                           burnin = rep("coupled", 3))),
               "burnin must be one of")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(q0 = 1)), "q0 must be")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                      amcmc.control = list(q0 = c(0.1, 0.2, 0.3))), "q0 must be")
  expect_warning(bas.lm(Y ~ ., data = Hald, method = "MCMC", MCMC.iterations = 100,
                        amcmc.control = list(zeta = 0.5)),
                 "only used with method = \"AMCMC\"")
})

test_that("AMCMC rejects proposals with prior probability 0", {
  data(Hald)
  set.seed(1)
  # at most two of the four variables: the larger models proposed are
  # rejected
  f <- bas.lm(Y ~ ., data = Hald, method = "AMCMC",
              modelprior = tr.beta.binomial(1, 1, 2), MCMC.iterations = 2000)
  expect_true(all(f$size[f$freq > 0] <= 3))
  expect_equal(sum(f$freq), 2000)
})

test_that("MCMC+BAS stops when the estimated covariance is not positive definite", {
  data(Hald)
  set.seed(6)
  # lambda < n + 1 gives a negative prior scale for the inverse Wishart of
  # the dependent tree
  expect_error(
    bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", tree.prob = "dependent",
           lambda = 1, burnin.iterations = 0, train.iterations = 5, n.models = 10),
    "positive definite")
})
