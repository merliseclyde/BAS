# method = "PARNI": the pointwise adaptive random neighbourhood informed
# sampler of Liang, Livingstone and Griffin (2022), src/lm_parni.c

test_that("PARNI agrees with enumeration on UScrime", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  ex <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
               modelprior = beta.binomial(1, 1), method = "BAS", n.models = 2^15)
  set.seed(1)
  pa <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
               modelprior = beta.binomial(1, 1), method = "PARNI",
               burnin.iterations = 5000, MCMC.iterations = 40000,
               parni.control = list(RB = TRUE))
  # 40 seeds of the ridge prior with Bernoulli(0.05): largest |z| of the
  # mean errors 1.8 over the 15 PIPs (no bias); max error here about 0.01
  expect_lt(max(abs(pa$probne0 - ex$probne0)), 0.03)
  expect_lt(max(abs(pa$probne0.RB - ex$probne0)), 0.02)
  expect_true(pa$accept > 0 && pa$accept <= 1)
  expect_true(pa$omega > 0 && pa$omega < 1)
  expect_gt(pa$n.evals, 0)
  expect_gt(pa$esjd, 0)
  expect_equal(sum(pa$freq), 40000)
  # the variants run and keep the target
  for (ctrl in list(list(omega.adapt = "rm"), list(omega.adapt = "fixed"),
                    list(balance = "barker"), list(start = "initial", nchains = 4))) {
    set.seed(2)
    pv <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
                 modelprior = beta.binomial(1, 1), method = "PARNI",
                 burnin.iterations = 5000, MCMC.iterations = 40000,
                 parni.control = ctrl)
    expect_lt(max(abs(pv$probne0 - ex$probne0)), 0.05)
  }
})

test_that("PARNI with heredity samples the models that satisfy it", {
  skip_on_cran()
  data(Hald)
  f <- Y ~ (X1 + X2 + X3 + X4)^2
  ex <- bas.lm(f, data = Hald, method = "BAS", n.models = 2^10,
               force.heredity = TRUE, prior = "g-prior", alpha = 13)
  set.seed(3)
  pa <- bas.lm(f, data = Hald, method = "PARNI", force.heredity = TRUE,
               prior = "g-prior", alpha = 13, burnin.iterations = 5000,
               MCMC.iterations = 40000, parni.control = list(RB = TRUE))
  P <- ex$parents
  ok <- vapply(pa$which, function(w) {
    z <- integer(ncol(P)); z[w + 1] <- 1
    all((P %*% z)[z == 1] == rowSums(P)[z == 1])
  }, logical(1))
  expect_true(all(ok))
  expect_true(all(is.finite(pa$priorprobs)))
  expect_lt(max(abs(pa$probne0 - ex$probne0)), 0.03)
  expect_lt(max(abs(pa$probne0.RB - ex$probne0)), 0.03)
})

test_that("parni.control is checked", {
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI", parni.control = 1),
               "must be a list")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(foo = 1)), "unknown components")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(nchains = 0)), "positive integer")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(nchains = 1)), "at least two chains")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(kappa = 0.5)), "kappa")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(omega.init = 1)), "omega.init")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(omega.adapt = "x")), "omega.adapt")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(omega.par = 1)), "omega.par")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(balance = "x")), "balance")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(start = "x")), "start")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      parni.control = list(RB = NA)), "RB")
  expect_error(bas.lm(Y ~ ., data = Hald, method = "PARNI",
                      prior = "ridge-half-cauchy", parni.control = list(RB = TRUE)),
               "parni.control")
  expect_warning(bas.lm(Y ~ ., data = Hald, method = "BAS",
                        parni.control = list(RB = TRUE)), "only used with")
  # one chain with a fixed omega is allowed
  set.seed(1)
  pa <- bas.lm(Y ~ ., data = Hald, method = "PARNI", MCMC.iterations = 1000,
               burnin.iterations = 100,
               parni.control = list(nchains = 1, omega.adapt = "fixed"))
  expect_equal(sum(pa$freq), 1000)
})

test_that("ASI and PARNI grow their output from a small n.models.init", {
  # every move a new model (p = 300, pure noise, Bernoulli(0.5)): the
  # chains' initial models filled n.models.init = K slots, and the stored
  # models exceeded burnin + MCMC.iterations + 1 (each of the K chains runs
  # ceiling(iterations / K) steps after its initial model); both wrote past
  # the end of the output vectors
  set.seed(3)
  n <- 400; p <- 300
  d <- data.frame(y = rnorm(n), matrix(rnorm(n * p), n))
  for (meth in c("PARNI", "ASI")) {
    for (init in c(2, 26)) {
      set.seed(1)
      f <- bas.lm(y ~ ., data = d, method = meth, MCMC.iterations = 30,
                  burnin.iterations = 0, modelprior = Bernoulli(0.5),
                  n.models.init = init)
      expect_equal(length(f$which), f$n.models)
      expect_true(f$n.models > 31)
      expect_true(all(lengths(f$which) > 0))
      expect_equal(sum(f$freq), 25 * ceiling(30 / 25))
    }
  }
  # 2^p smaller than K + 1
  set.seed(1)
  f <- bas.lm(y ~ X1 + X2 + X3, data = d, method = "PARNI",
              MCMC.iterations = 500, n.models.init = 2)
  expect_equal(f$n.models, length(f$which))
  expect_true(f$n.models <= 8)
})
