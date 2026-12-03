# The tCCH integral used by bas.glm() for the hyper-g/n, intrinsic and tCCH
# priors (src/tcch_integrate.c), through the exported trCCH(), and the
# resulting marginal likelihoods and shrinkage (GitHub issue #116)

# reference: log int_0^(1/v) z^(a-1) (1 - v z)^(b-1) (k + (1 - k) v z)^(-r)
# exp(-s z) dz by integrate() over t = logit(v z), scaled at the maximum
tcch_reference <- function(a, b, r, s, v, k) {
  log1pexp <- function(x) ifelse(x > 30, x, log1p(exp(x)))
  f <- function(t) {
    lx <- -log1pexp(-t)
    l1mx <- -log1pexp(t)
    a * lx + b * l1mx - r * log(k + (1 - k) * exp(lx)) - (s / v) * exp(lx)
  }
  grid <- seq(-800, 800, by = 0.25)
  i <- which.max(f(grid))
  opt <- optimize(f, grid[i] + c(-1, 1), maximum = TRUE, tol = 1e-12)
  g <- function(t) {
    e <- exp(f(t) - opt$objective)
    e[!is.finite(e)] <- 0
    e
  }
  I <- integrate(g, -Inf, opt$maximum, rel.tol = 1e-12, subdivisions = 5000L)$value +
    integrate(g, opt$maximum, Inf, rel.tol = 1e-12, subdivisions = 5000L)$value
  log(I) + opt$objective - a * log(v)
}

# parameters of the integrals bas.glm() computes for p coefficients (other
# than the intercept) and Wald statistic W
tcch_args <- function(prior, p, W, n) {
  switch(prior,
    "hyper.g.n" = c(a = (1 + p) / 2, b = 1, r = 1.5, s = W / 2, v = 1, k = 1 / n),
    "intrinsic" = c(a = (1 + p) / 2, b = 0.5, r = 1, s = W / 2,
                    v = (n + p + 1) / (p + 1), k = (n + p + 1) / n),
    # tCCH(alpha = 1, beta = 2, s = 2, r = 1, v = 1, theta = 0.5)
    "tCCH" = c(a = (1 + p) / 2, b = 1, r = 1, s = (2 + W) / 2, v = 1, k = 0.5),
    "CCH" = c(a = (0.5 + p) / 2, b = n / 2, r = 0, s = W / 2, v = 1, k = 1)
  )
}

test_that("trCCH agrees with integrate() for the bas.glm priors", {
  skip_on_cran()
  cases <- expand.grid(prior = c("hyper.g.n", "intrinsic", "tCCH", "CCH"),
                       p = c(0, 1, 5, 20, 100, 200),
                       W = c(0, 0.01, 10, 1e3, 1e5), n = c(50, 1e5),
                       stringsAsFactors = FALSE)
  cases <- cases[cases$p < cases$n - 2, ]
  for (i in seq_len(nrow(cases))) {
    z <- with(cases[i, ], tcch_args(prior, p, W, n))
    expect_equal(trCCH(z[["a"]], z[["b"]], z[["r"]], z[["s"]], z[["v"]],
                       z[["k"]], log = TRUE),
                 tcch_reference(z[["a"]], z[["b"]], z[["r"]], z[["s"]],
                                z[["v"]], z[["k"]]),
                 tolerance = 5e-8, scale = 1,
                 label = paste(cases[i, ], collapse = " "))
  }
})

test_that("trCCH special cases", {
  # 2F1 and 1F1, as in the examples of trCCH
  k <- 10; a <- 1.5; b <- 2; r <- 2
  expect_equal(trCCH(a, b, r, s = 0, v = 1, k = k) * k^r / beta(a, b),
               hypergeometric2F1(a, r, a + b, 1 - 1 / k, log = FALSE))
  s <- 3
  expect_equal(trCCH(a, b, 0, s, 1, 1),
               beta(a, b) * hypergeometric1F1(a, a + b, -s, log = FALSE))
  # a beta function when r = s = 0, and the truncation v
  expect_equal(trCCH(2.5, 0.5, 0, 0, 1, 1), beta(2.5, 0.5))
  expect_equal(trCCH(2.5, 0.5, 0, 0, 4, 1), beta(2.5, 0.5) / 4^2.5)
  # vectorised
  expect_equal(trCCH(c(1, 2), c(1, 1), c(0, 0), c(0, 0), c(1, 1), c(1, 1)),
               c(1, 0.5))
  # previously the absolute tolerance of 1.2e-4 gave inaccurate values when
  # the integral was small
  expect_equal(trCCH(100.5, 1, 1.5, 10, 1, 1e-5, log = TRUE),
               tcch_reference(100.5, 1, 1.5, 10, 1, 1e-5), tolerance = 1e-8,
               scale = 1)
  # integrands that are not log-concave at the starting value of the search
  # for the mode (large |r|, small a and b)
  odd <- rbind(c(0.695, 0.381, -22.12, 1.99, 0.291),
               c(0.193, 0.498, 11.05, 0.373, 0.0212),
               c(0.554, 0.124, 24.16, 11.37, 5.52),
               c(0.224, 0.190, 13.47, 1.81, 78.9))
  for (i in seq_len(nrow(odd))) {
    z <- odd[i, ]
    expect_equal(trCCH(z[1], z[2], z[3], z[4], 1, z[5], log = TRUE),
                 tcch_reference(z[1], z[2], z[3], z[4], 1, z[5]),
                 tolerance = 1e-8, scale = 1)
  }
  # invalid parameters
  expect_true(is.nan(trCCH(0, 1, 0, 0, 1, 1, log = TRUE)))
  expect_true(is.nan(trCCH(1, -1, 0, 0, 1, 1, log = TRUE)))
})

test_that("bas.glm marginal likelihoods and shrinkage for tCCH priors are exact", {
  skip_on_cran()
  set.seed(2)
  n <- 20000
  X <- matrix(rnorm(n * 4), n)
  d <- data.frame(y = rbinom(n, 1, plogis(1.5 * X[, 1] - X[, 2])), X)
  key <- function(f) vapply(f$which, function(w) paste(sort(w), collapse = ","), "")
  fit_g <- bas.glm(y ~ ., data = d, family = binomial(), betaprior = g.prior(n),
                   method = "BAS", modelprior = uniform())
  p <- fit_g$size - 1
  # log marginal likelihood without the prior on g
  base <- fit_g$logmarg + p / 2 * log(1 + n) + fit_g$Q / (2 * (1 + n))
  for (prior in c("hyper.g.n", "intrinsic", "tCCH")) {
    betaprior <- switch(prior, hyper.g.n = hyper.g.n(3, n), intrinsic = intrinsic(n),
                        tCCH = tCCH(1, 2, 2, 1, 1, 0.5))
    fit <- bas.glm(y ~ ., data = d, family = binomial(), betaprior = betaprior,
                   method = "BAS", modelprior = uniform())
    o <- match(key(fit_g), key(fit))
    lref <- vapply(seq_along(p), function(m) {
      if (p[m] == 0) return(0)
      z <- tcch_args(prior, p[m], fit_g$Q[m], n)
      # the prior's normalizing constant: a = alpha/2, without W
      z0 <- tcch_args(prior, p[m], 0, n)
      z0[["a"]] <- tcch_args(prior, 0, 0, n)[["a"]]
      tcch_reference(z[["a"]], z[["b"]], z[["r"]], z[["s"]], z[["v"]], z[["k"]]) -
        tcch_reference(z0[["a"]], z0[["b"]], z0[["r"]], z0[["s"]], z0[["v"]], z0[["k"]])
    }, 0)
    expect_equal(fit$logmarg[o], base + lref, tolerance = 1e-8, scale = 1,
                 label = prior)
    sref <- vapply(seq_along(p), function(m) {
      if (p[m] == 0) return(1)
      z <- tcch_args(prior, p[m], fit_g$Q[m], n)
      1 - exp(tcch_reference(z[["a"]] + 1, z[["b"]], z[["r"]], z[["s"]], z[["v"]], z[["k"]]) -
                tcch_reference(z[["a"]], z[["b"]], z[["r"]], z[["s"]], z[["v"]], z[["k"]]))
    }, 0)
    expect_equal(fit$shrinkage[o], sref, tolerance = 1e-7, scale = 1,
                 label = prior)
    expect_true(all(fit$shrinkage >= 0 & fit$shrinkage <= 1))
  }
})

test_that("hypergeometric1F1 is accurate for large |x| (GitHub issue #116)", {
  # log 1F1(a; b; x) = log int_0^1 u^(a-1) (1-u)^(b-a-1) exp(x u) du - lbeta(a, b - a)
  for (x in c(-1e5, -5000, -1000, -100, -4.9, -0.5, 0, 0.5, 4.9, 100, 600,
              5000)) {
    for (ab in list(c(1, 2.5), c(2, 3), c(0.25, 50.25), c(10.5, 11.5))) {
      a <- ab[1]; b <- ab[2]
      expect_equal(hypergeometric1F1(a, b, x, log = TRUE),
                   tcch_reference(a, b - a, 0, -x, 1, 1) - lbeta(a, b - a),
                   tolerance = 1e-8, scale = 1,
                   label = paste("1F1", a, b, x))
    }
  }
  # previously -486.4 (Cephes overflowed) rather than -6.50
  expect_equal(hypergeometric1F1(1, 2.5, -1000, log = TRUE), -6.502791,
               tolerance = 1e-6)
})

test_that("bas.glm marginal likelihoods and shrinkage for CCH priors are exact", {
  skip_on_cran()
  set.seed(2)
  n <- 20000
  X <- matrix(rnorm(n * 4), n)
  d <- data.frame(y = rbinom(n, 1, plogis(1.5 * X[, 1] - X[, 2])), X)
  key <- function(f) vapply(f$which, function(w) paste(sort(w), collapse = ","), "")
  fit_g <- bas.glm(y ~ ., data = d, family = binomial(), betaprior = g.prior(n),
                   method = "BAS", modelprior = uniform())
  p <- fit_g$size - 1
  base <- fit_g$logmarg + p / 2 * log(1 + n) + fit_g$Q / (2 * (1 + n))
  expect_gt(max(fit_g$Q), 2000)  # where Cephes 1F1 overflowed
  # numerator and normalizing constant: (a, b) of the beta-type prior on
  # u = 1/(1 + g), with a = NA for Jeffreys (improper)
  priors <- list(
    default = list(prior = CCH(0.5, n, 0), a = 0.5, b = n),
    hyper.g = list(prior = hyper.g(3), a = 1, b = 2),
    Jeffreys = list(prior = Jeffreys(), a = 0, b = 2),
    beta.prime = list(prior = beta.prime(n), a = 0.5, b = NA))
  for (name in names(priors)) {
    pr <- priors[[name]]
    fit <- bas.glm(y ~ ., data = d, family = binomial(), betaprior = pr$prior,
                   method = "BAS", modelprior = uniform())
    # Jeffreys() excludes the null model
    o <- match(key(fit), key(fit_g))
    ref <- t(vapply(seq_along(p), function(m) {
      if (p[m] == 0) return(c(0, 1))
      b <- if (is.na(pr$b)) n - p[m] - 1.5 else pr$b
      num <- tcch_reference((pr$a + p[m]) / 2, b / 2, 0, fit_g$Q[m] / 2, 1, 1)
      num1 <- tcch_reference((pr$a + p[m] + 2) / 2, b / 2, 0, fit_g$Q[m] / 2, 1, 1)
      den <- if (pr$a > 0) lbeta(pr$a / 2, b / 2) else 0
      c(num - den, 1 - exp(num1 - num))
    }, numeric(2)))
    expect_false(anyNA(o))
    expect_equal(fit$logmarg, base[o] + ref[o, 1], tolerance = 1e-8, scale = 1,
                 label = name)
    expect_equal(fit$shrinkage, ref[o, 2], tolerance = 1e-7, scale = 1,
                 label = name)
    expect_true(all(fit$shrinkage >= 0 & fit$shrinkage <= 1))
  }
})

test_that("integer hyperparameters are accepted", {
  data(Pima.tr, package = "MASS")
  fit_int <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                     betaprior = CCH(0.5, nrow(Pima.tr), 0L), method = "BAS",
                     modelprior = uniform())
  fit_dbl <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                     betaprior = CCH(0.5, as.numeric(nrow(Pima.tr)), 0),
                     method = "BAS", modelprior = uniform())
  key <- function(f) vapply(f$which, function(w) paste(sort(w), collapse = ","), "")
  expect_equal(fit_int$logmarg[match(key(fit_dbl), key(fit_int))],
               fit_dbl$logmarg)
})

test_that("beta.prime gives zero probability to models with p >= n - 1.5", {
  # the Beta(a/2, (n - p - 1.5)/2) prior on u is improper for these models;
  # previously their log marginal likelihoods were NaN
  data(Pima.tr, package = "MASS")
  small <- Pima.tr[1:8, ]
  fit <- suppressWarnings(
    bas.glm(type ~ ., data = small, family = binomial(),
            betaprior = beta.prime(), method = "BAS", modelprior = uniform())
  )
  improper <- fit$size - 1 >= nrow(small) - 1.5
  expect_true(any(improper))
  expect_true(all(fit$logmarg[improper] == -Inf))
  expect_true(all(fit$postprobs[improper] == 0))
  expect_false(anyNA(fit$postprobs))
  expect_false(anyNA(fit$shrinkage))
  expect_equal(sum(fit$postprobs), 1)
})

test_that("the laplace arguments are deprecated and ignored", {
  data(Pima.tr, package = "MASS")
  default <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                     betaprior = hyper.g(3), method = "BAS",
                     modelprior = uniform())
  lifecycle::expect_deprecated(
    lap <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                   betaprior = hyper.g(3), method = "BAS",
                   modelprior = uniform(), laplace = TRUE)
  )
  key <- function(f) vapply(f$which, function(w) paste(sort(w), collapse = ","), "")
  o <- match(key(default), key(lap))
  expect_equal(lap$logmarg[o], default$logmarg)
  expect_equal(lap$shrinkage[o], default$shrinkage)
  lifecycle::expect_deprecated(
    h <- hypergeometric1F1(1, 2.5, -1000, laplace = TRUE)
  )
  expect_equal(h, hypergeometric1F1(1, 2.5, -1000))
})

test_that("1F1 for b <= a uses the Cephes library", {
  # outside the integral representation (b > a > 0)
  expect_equal(hypergeometric1F1(2, 1.5, 0.5, log = FALSE),
               sum(sapply(0:60, function(k)
                 exp(lgamma(2 + k) - lgamma(2) - lgamma(1.5 + k) + lgamma(1.5) +
                       k * log(0.5) - lgamma(k + 1)))))
  expect_equal(hypergeometric1F1(2, 1.5, -0.5, log = FALSE),
               exp(-0.5) * hypergeometric1F1(-0.5, 1.5, 0.5, log = FALSE))
})

test_that("robust prior gives finite results", {
  # Q = 0 (all coefficients exactly 0) gave NaN; Q is now at least machine
  # epsilon, although Q = 0 is not expected in practice
  data(Pima.tr, package = "MASS")
  fit <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                 betaprior = robust(), method = "BAS", modelprior = uniform())
  expect_false(anyNA(fit$logmarg))
  expect_false(anyNA(fit$shrinkage))
})
