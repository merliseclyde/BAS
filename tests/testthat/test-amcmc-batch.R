# Batched adaptation of AMCMC (amcmc.control$batch) and the disagreement of
# the chains at the end of the burnin (amcmc.chain.diff, chain.tol)

.uscrime <- function() {
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  UScrime
}

test_that("batched AMCMC converges to the exact posterior", {
  skip_on_cran()
  d <- .uscrime()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  for (b in list(NULL, 16, 64)) {
    set.seed(1)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                burnin.iterations = 2000, train.iterations = 2000,
                amcmc.control = list(batch = b))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  }
})

test_that("batched AMCMC: burnin kernels, one chain, forget, importance sampling", {
  skip_on_cran()
  d <- .uscrime()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  ctl <- list(list(burnin = "ASI"), list(burnin = "add-delete-swap"),
              list(burnin = c("coupled", "ASI")), list(chains = 1),
              list(forget = TRUE),
              # the sums of squares about the running mean (amc_flush()
              # from t0, g0), also with the counts halved
              list(center = FALSE), list(center = FALSE, forget = TRUE))
  for (k in seq_along(ctl)) {
    set.seed(k)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                burnin.iterations = 2000, train.iterations = 2000,
                amcmc.control = c(ctl[[k]], list(batch = 16)))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.04)
  }
  # importance sampling: the buffer is flushed before the proposal is frozen
  set.seed(2)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", importance.sampling = TRUE,
              MCMC.iterations = 20000, burnin.iterations = 3000, train.iterations = 3003,
              amcmc.control = list(batch = 16))
  expect_true(all(is.finite(f$probne0)))
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.05)
})

test_that("amcmc.control$batch is checked", {
  d <- .uscrime()
  for (b in list(0, -1, 1.5, "a", c(2, 3))) {
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(batch = b)), "batch")
  }
  for (g in list(-1, NA, "a", c(0.1, 0.2))) {
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(batch.growth = g)), "batch.growth")
  }
  expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                      amcmc.control = list(batch.growth = 0.1, active = 5)), "batch.growth")
})

test_that("amcmc.control$batch.growth: rarer refactors, the same posterior", {
  skip_on_cran()
  d <- .uscrime()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  # 0 is the default (a refactor at every flush)
  set.seed(5)
  f0 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000)
  set.seed(5)
  f1 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000,
               amcmc.control = list(batch.growth = 0))
  expect_equal(f1$probne0, f0$probne0)
  for (ctl in list(list(batch.growth = 1/8), list(batch.growth = 1, center = FALSE),
                   list(batch.growth = 1/8, chains = 1))) {
    set.seed(6)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                burnin.iterations = 2000, train.iterations = 2000, amcmc.control = ctl)
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  }
})

test_that("amcmc.control$delta.relative: a bound relative to the means", {
  d <- .uscrime()
  for (r in list(-0.1, Inf, NA, "a", c(0.1, 0.2))) {
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(delta.relative = r)), "delta.relative")
  }
  skip_on_cran()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  # 4 is the default of the full proposal
  set.seed(5)
  f0 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000)
  set.seed(5)
  f1 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000,
               amcmc.control = list(delta.relative = 4))
  expect_equal(f1$probne0, f0$probne0)
  # 0 (the bound delta) and 4 against enumeration, full proposal
  for (r in c(0, 4)) {
    set.seed(6)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                burnin.iterations = 2000, train.iterations = 2000,
                amcmc.control = list(delta.relative = r))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  }
  # batched and batch = 1, ASI's burnin (its scale uses the same bound), and
  # the hybrid
  for (ctl in list(list(), list(batch = 1), list(burnin = "ASI"), list(active = 5))) {
    set.seed(6)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                burnin.iterations = 2000, train.iterations = 2000,
                amcmc.control = c(ctl, delta.relative = 0.5))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  }
})

test_that("the hybrid's defaults: a prior weight 64 active and delta.relative 0.5", {
  skip_on_cran()
  d <- .uscrime()
  n <- 15
  set.seed(1)
  f0 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000,
               amcmc.control = list(active = 5))
  set.seed(1)
  f1 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000,
               lambda = n + 1 + 64 * 5,
               amcmc.control = list(active = 5, delta.relative = 0.5))
  expect_equal(f1$probne0, f0$probne0)
  # an active set larger than n: the weight is 64 n, as without active
  set.seed(1)
  f2 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000,
               amcmc.control = list(active = 100))
  set.seed(1)
  f3 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 5000,
               lambda = 65 * n + 1,
               amcmc.control = list(active = 100, delta.relative = 0.5))
  expect_equal(f3$probne0, f2$probne0)
})

test_that("amcmc.chain.diff and the chain.tol warning", {
  d <- .uscrime()
  set.seed(1)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000,
              burnin.iterations = 200)
  expect_named(f$amcmc.chain.diff, c("max", "rms"))
  expect_true(all(f$amcmc.chain.diff >= 0 & f$amcmc.chain.diff <= 1))
  expect_lte(f$amcmc.chain.diff[["rms"]], f$amcmc.chain.diff[["max"]])
  set.seed(1)
  expect_warning(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000,
                        burnin.iterations = 20, amcmc.control = list(chain.tol = 0)),
                 "disagree")
  expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                      amcmc.control = list(chain.tol = 2)), "chain.tol")
  # one chain: no pooling
  set.seed(1)
  f1 <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000,
               burnin.iterations = 200, amcmc.control = list(chains = 1))
  expect_true(all(is.na(f1$amcmc.chain.diff)))
})

test_that("the hybrid proposal (amcmc.control$active)", {
  skip_on_cran()
  d <- .uscrime()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  # an active set of the 5 variables with the largest means, one chain,
  # forget, and all 15 variables (the full proposal, in another order)
  for (ctl in list(list(active = 5), list(active = 8, chains = 1),
                   list(active = 5, forget = TRUE, reorder = 0.5),
                   list(active = 15, active.tol = 0),
                   list(active = 5, active.update = TRUE),
                   list(active = 5, active.update = TRUE, forget = TRUE, center = FALSE),
                   list(active = 6, burnin = "ASI", active.update = TRUE))) {
    set.seed(3)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                burnin.iterations = 2000, train.iterations = 2000, amcmc.control = ctl)
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
    expect_lte(length(f$amcmc.active), ctl$active)
    expect_true(all(f$amcmc.active %in% f$namesx[-1]))
  }
  # the active set: the variables with the largest PIPs
  set.seed(1)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 20000,
              burnin.iterations = 2000, amcmc.control = list(active = 4))
  expect_setequal(f$amcmc.active, ex$namesx[order(-ex$probne0)][2:5])
  # no variable reaches active.tol: an independent proposal throughout
  set.seed(1)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 20000,
              burnin.iterations = 2000, amcmc.control = list(active = 4, active.tol = 0.9999))
  expect_length(f$amcmc.active, 0)
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.05)
})

test_that("amcmc.control$active is checked", {
  d <- .uscrime()
  for (a in list(0, 1.5, "a", c(2, 3))) {
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(active = a)), "active")
  }
  expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                      amcmc.control = list(active = 3, active.tol = 1)), "active.tol")
  expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                      amcmc.control = list(active = 3, batch = 1)), "batch")
  expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                      amcmc.control = list(active = 3, active.update = NA)), "active.update")
  expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                      importance.sampling = TRUE, amcmc.control = list(active = 3)),
               "importance")
})

test_that("amcmc.control$adapt = \"train\": a fixed kernel after the training", {
  skip_on_cran()
  d <- .uscrime()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  for (act in list(NULL, 5L)) {
    set.seed(1)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                burnin.iterations = 2000, train.iterations = 2000,
                amcmc.control = list(adapt = "train", active = act))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  }
  # "always" is the default
  set.seed(2)
  a <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000)
  set.seed(2)
  b <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000,
              amcmc.control = list(adapt = "always"))
  expect_identical(a$probne0, b$probne0)
  for (a in list("burnin", NA, c("always", "train"))) {
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(adapt = a)), "adapt")
  }
})

test_that("amcmc.control$local: the defaults and the local moves", {
  skip_on_cran()
  ctl <- BAS:::.amcmc.control
  expect_equal(ctl(list())$local, 0.1)
  expect_equal(ctl(list(active = 5L))$local, 0.1)
  expect_equal(ctl(list(), IS = TRUE)$local, 0)
  expect_equal(ctl(list(active = 5L), IS = TRUE)$local, 0)
  expect_equal(ctl(list(active = 5L, local = 0.2))$local, 0.2)
  expect_identical(ctl(list())$local.moves, "PARNI")
  d <- .uscrime()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  # add-delete-swap local moves
  set.seed(5)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
              amcmc.control = list(local.moves = "add-delete-swap"))
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  # ASI's local moves, with the full proposal and the hybrid (with and
  # without ASI's kernel in the burnin, which then starts their scale)
  for (ac in list(list(), list(active = 5L), list(active = 5L, burnin = "coupled"))) {
    set.seed(3)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                amcmc.control = c(ac, list(local = 0.5, local.moves = "ASI")))
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  }
  # PARNI's local moves (the default) with the hybrid
  set.seed(3)
  f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
              amcmc.control = list(active = 5L, local = 0.5))
  expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  # without local moves the kernel is unused: the same draws
  set.seed(4); a <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000,
                           amcmc.control = list(local = 0))
  set.seed(4); b <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2000,
                           amcmc.control = list(local = 0, local.moves = "add-delete-swap"))
  expect_identical(a$probne0, b$probne0)
  for (lm in list("asi", NA, c("ASI", "add-delete-swap")))
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(local.moves = lm)), "local.moves")
})

test_that("amcmc.control$local.moves = c(\"PARNI\", \"ASI\"): both kinds of local move", {
  skip_on_cran()
  ctl <- BAS:::.amcmc.control
  expect_equal(ctl(list(local.moves = c("PARNI", "ASI")))$local, c(0.05, 0.05))
  expect_equal(ctl(list(local.moves = c("PARNI", "ASI"), local = 0.3))$local, c(0.15, 0.15))
  expect_equal(ctl(list(local.moves = c("PARNI", "ASI")), IS = TRUE)$local, c(0, 0))
  d <- .uscrime()
  ex <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^15)
  # against enumeration, the full proposal (either order, unequal weights)
  # and the hybrid
  for (ac in list(list(local.moves = c("PARNI", "ASI")),
                  list(local.moves = c("ASI", "PARNI"), local = c(0.3, 0.1)),
                  list(local.moves = c("PARNI", "ASI"), local = 0.5, active = 5L))) {
    set.seed(3)
    f <- bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 40000,
                amcmc.control = ac)
    expect_lt(max(abs(f$probne0 - ex$probne0)), 0.03)
  }
  for (l in list(c(0.6, 0.5), c(0.1, NA), c(0.1, 0.1, 0.1), -0.1))
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(local.moves = c("PARNI", "ASI"), local = l)),
                 "local")
  for (lm in list(c("PARNI", "PARNI"), c("PARNI", "add-delete-swap")))
    expect_error(bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 100,
                        amcmc.control = list(local.moves = lm)), "local.moves")
})
