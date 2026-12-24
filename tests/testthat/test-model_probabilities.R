test_that("truncated priors normalization", {
  # Poisson
  # a function for log(1-exp(-x)) 
  # based on Martin M\"{a}chler's work (https://cran.r-project.org/web/packages/Rmpfr/vignettes/log1mexp-note.pdf)
  log1mexp = function(x, x0=log(2)) ifelse(x<x0, log(-expm1(-x)), log1p(-exp(-x)))
  
  
  # generate data
  p = 3
  n = 2*p
  X = matrix(rnorm(n*p),n,p)
  y = rnorm(n)
  
  ### truncated poisson
  # poisson rate
  lambda = 1
  trunc = p-1
  
  # get log prior
  log_prior = dpois(0:trunc, lambda = lambda, log=TRUE) - ppois(trunc, lambda = lambda, log.p = TRUE) - lchoose(p,0:trunc)
  
  # get BAS output
  bas_out = bas.lm(y~X, modelprior = tr.poisson(lambda = lambda, trunc = p-1))
  
  # check prior, something is wrong
  expect_equal(1, sum(bas_out$priorprobs))
  expect_equal(1, sum(exp(log_prior[bas_out$size])))
  expect_equal(bas_out$priorprobs, exp(log_prior[bas_out$size]))
  
  ### truncated power prior (Yang, Wainwright and Jordan 2016): a prior on
  ### the models, P(gamma) proportional to p^(-kappa |gamma|)
  kappa = 2
  log_prior = -kappa * (0:trunc) * log(p)
  log_prior = log_prior - log(sum(choose(p, 0:trunc) * exp(log_prior)))

  bas_out = bas.lm(y~X, modelprior = tr.power.prior(kappa = kappa, trunc = trunc))
  expect_equal(1, sum(bas_out$priorprobs))
  expect_equal(bas_out$priorprobs, exp(log_prior[bas_out$size]))
  # every model of the same size has the same probability, and the ratio of
  # the probabilities of sizes k + 1 and k is p^-kappa
  expect_equal(diff(log(bas_out$priorprobs[order(bas_out$size)][c(1, 2)])),
               -kappa * log(p))
})

test_that("truncated power prior: YWJ's prior on models, p without the intercept and include.always", {
  set.seed(97)
  p <- 6; n <- 30
  X <- matrix(rnorm(n * p), n, p)
  y <- X[, 1] - X[, 2] + rnorm(n)
  d <- data.frame(y = y, X)
  kappa <- 1.5
  # without truncation it is Bernoulli(1 / (1 + p^kappa))
  a <- bas.lm(y ~ ., data = d, modelprior = tr.power.prior(kappa, p))
  b <- bas.lm(y ~ ., data = d, modelprior = Bernoulli(1 / (1 + p^kappa)))
  key <- function(o) sapply(o$which, paste, collapse = ",")
  expect_equal(a$priorprobs[order(key(a))], b$priorprobs[order(key(b))])
  expect_equal(a$probne0, b$probne0)
  # truncation: zero above trunc, renormalized below
  tr <- 2
  a <- bas.lm(y ~ ., data = d, modelprior = tr.power.prior(kappa, tr))
  k <- a$size - 1
  lp <- -kappa * (0:tr) * log(p)
  lZ <- log(sum(choose(p, 0:tr) * exp(lp)))
  expect_equal(sum(a$priorprobs), 1)
  expect_equal(a$priorprobs, ifelse(k <= tr, exp(-kappa * k * log(p) - lZ), 0))
  # include.always: q = p - 2 free variables, sizes count only those
  a <- bas.lm(y ~ ., data = d, include.always = ~ X1 + X2,
              modelprior = tr.power.prior(kappa, tr))
  q <- p - 2; k <- a$size - 3
  lp <- -kappa * (0:tr) * log(q)
  lZ <- log(sum(choose(q, 0:tr) * exp(lp)))
  expect_equal(sum(a$priorprobs), 1)
  expect_equal(a$priorprobs, exp(-kappa * k * log(q) - lZ))
  # a single free variable: uniform over the two models
  a <- bas.lm(y ~ ., data = d[, 1:3], include.always = ~ X1,
              modelprior = tr.power.prior(kappa, 1))
  expect_equal(a$priorprobs, c(0.5, 0.5))
})
