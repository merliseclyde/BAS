# AMCMC with force.heredity = TRUE: the models that break heredity have
# prior probability 0, so AMCMC's proposals of them are rejected; the
# Rao-Blackwellized conditionals of a variable whose flip breaks heredity
# are 0 or 1.  Compared with enumeration.

heredity_ok <- function(f) {
  all(vapply(f$which, function(w) {
    m <- rep(0, ncol(f$parents)); m[w + 1] <- 1
    BAS:::prob.heredity(m, f$parents) > 0
  }, logical(1)))
}

test_that("AMCMC with heredity samples only models that satisfy it (Hald)", {
  data(Hald)
  exact <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform())
  set.seed(1)
  f <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform(),
              method = "AMCMC", MCMC.iterations = 20000,
              amcmc.control = list(RB = TRUE, RB.all = TRUE))
  expect_true(heredity_ok(f))
  expect_true(all(f$priorprobs > 0))
  expect_equal(f$probne0, exact$probne0, tolerance = 0.01)
  # the conditionals forced to 0 or 1 (without, errors of about 0.12)
  expect_equal(f$probne0.RB, exact$probne0, tolerance = 0.01)
})

test_that("AMCMC with heredity moves the columns of a factor together (crabs)", {
  skip_if_not_installed("glmbb")
  data(crabs, package = "glmbb")
  fm <- log(satell + 1) ~ color * spine * width + weight
  exact <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE)
  set.seed(2)
  f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
              method = "AMCMC", MCMC.iterations = 20000)
  expect_true(heredity_ok(f))
  expect_equal(f$probne0, exact$probne0, tolerance = 0.03)
})

test_that("ASI with heredity rejects the models that break it", {
  # ASI's moves flip columns independently; under heredity the models that
  # break it have prior 0, the chains start from draws completed with the
  # columns they require, and the RB conditionals are forced to 0 or 1
  data(Hald)
  exact <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform())
  set.seed(3)
  f <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform(),
              method = "ASI", MCMC.iterations = 20000, asi.control = list(RB = TRUE))
  expect_true(heredity_ok(f))
  expect_true(all(f$priorprobs > 0))
  # (over 40 seeds the mean maximum error is 0.016, and the largest mean
  # error 0.007, against 0.037 and 0.011 for ASI on Hald without heredity)
  expect_equal(f$probne0, exact$probne0, tolerance = 0.03)
  expect_equal(f$probne0.RB, exact$probne0, tolerance = 0.03)
  # the factors of crabs: a factor enters only when all its columns are
  # flipped together, and ASI is less accurate than AMCMC here (maximum
  # errors of 0.011 to 0.064 over 6 seeds); the chains start from the
  # largest valid submodels of their draws (completing the draws instead
  # gave nearly the full model, where the chains were trapped)
  skip_if_not_installed("glmbb")
  data(crabs, package = "glmbb")
  fm <- log(satell + 1) ~ color * spine * width + weight
  exact <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE)
  set.seed(4)
  f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
              method = "ASI", MCMC.iterations = 20000)
  expect_true(heredity_ok(f))
  expect_equal(f$probne0, exact$probne0, tolerance = 0.05)
})

test_that("AMCMC with heredity and importance sampling is refused", {
  data(Hald)
  expect_error(bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, method = "AMCMC",
                      importance.sampling = TRUE, MCMC.iterations = 200),
               "importance.sampling")
})

test_that("importance sampling does not count a draw of prior 0 for a model", {
  # a truncated model prior: the draws of models above the truncation have
  # prior 0; they were counted for the model the chain was at, which biased
  # the Hansen-Hurwitz estimate of log C upward (by 0.16 to 0.42 here)
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  fm <- y ~ M + Ed + Po1 + NW + U2 + Ineq + Prob + Time
  mp <- tr.beta.binomial(1, 1, 3)
  exact <- bas.lm(fm, data = UScrime, modelprior = mp)
  logC <- log(sum(exp(exact$logmarg + log(exact$priorprobs))))
  for (s in 1:3) {
    set.seed(s)
    f <- bas.lm(fm, data = UScrime, modelprior = mp, method = "AMCMC",
                importance.sampling = TRUE, postprob.method = "HH",
                MCMC.iterations = 4000)
    expect_lt(abs(f$logC - logC), 0.06)
    expect_lt(sum(f$freq), 4000)
  }
})

test_that("the hybrid and batched chains with heredity agree with enumeration", {
  data(Hald)
  exact <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform())
  # PARNI's moves in the burnin: a flip that breaks heredity has weight 0
  for (ctl in list(list(active = 4), list(chains = 2, batch = 1), list(local = 0),
                   list(burnin = "PARNI", burnin.fraction = 0.5),
                   list(active = 4, local.moves = "PARNI"))) {
    set.seed(4)
    f <- bas.lm(Y ~ .^2, data = Hald, force.heredity = TRUE, modelprior = uniform(),
                method = "AMCMC", MCMC.iterations = 20000, amcmc.control = ctl)
    expect_true(heredity_ok(f))
    expect_equal(f$probne0, exact$probne0, tolerance = 0.02)
  }
})

test_that("heredity in the proposal: a factor's columns enter together (crabs)", {
  # with the constraints in the coupled proposal (a column after the first
  # of its factor copies it; a term without its parents is out) the PIPs on
  # crabs are about 10 times more accurate than with rejection alone
  skip_if_not_installed("glmbb")
  data(crabs, package = "glmbb")
  fm <- log(satell + 1) ~ color * spine * width + weight
  exact <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE)
  sse <- sapply(1:5, function(s) {
    set.seed(100 + s)
    f <- bas.lm(fm, data = crabs, modelprior = uniform(), force.heredity = TRUE,
                method = "AMCMC", MCMC.iterations = 10000)
    sum((f$probne0 - exact$probne0)^2)
  })
  expect_lt(mean(sse), 2e-4)   # about 5e-5; 5e-4 with rejection alone
})
