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
              list(forget = TRUE))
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
