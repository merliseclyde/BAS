context("ridge priors in bas.lm")

# reference: the log Bayes factor (against the null model), the posterior
# means and the posterior standard deviations under the ridge prior with g
# fixed, from the centred (and scaled) predictors Xc, by data augmentation
.ridge.ref <- function(Xc, y, cols, g) {
  n <- length(y)
  yc <- y - mean(y)
  SSY <- sum(yc^2)
  q <- length(cols)
  if (q == 0) return(list(lbf = 0, beta = numeric(0), se = numeric(0)))
  Xa <- rbind(Xc[, cols, drop = FALSE], diag(1 / sqrt(g), q))
  f <- lm.fit(Xa, c(yc, rep(0, q)))
  S <- sum(f$residuals^2)
  R <- qr.R(qr(Xa))
  Minv <- chol2inv(R)
  list(
    lbf = -q / 2 * log(g) - sum(log(abs(diag(R)))) - (n - 1) / 2 * log(S / SSY),
    beta = as.numeric(f$coefficients), se = sqrt(diag(Minv) * S / (n - 1))
  )
}

# the log Bayes factor with the half-Cauchy prior (scale s) on g, or the
# hyper-g prior (a), by integrate() over log(g)
.ridge.hc.ref <- function(Xc, y, cols, s, family = "half-cauchy") {
  lprior <- if (family == "half-cauchy") {
    function(g) log(2 / (pi * s)) - log1p((g / s)^2)
  } else {
    function(g) log((s - 2) / 2) - s / 2 * log1p(g)
  }
  lf <- function(u) {
    sapply(u, function(uu) .ridge.ref(Xc, y, cols, exp(uu))$lbf + uu + lprior(exp(uu)))
  }
  o <- optimize(lf, c(-30, 30), maximum = TRUE)
  o$objective + log(integrate(function(u) exp(lf(u) - o$objective),
    o$maximum - 60, o$maximum + 60,
    rel.tol = 1e-10, subdivisions = 2000
  )$value)
}

.hald.scaled <- function() {
  data(Hald, envir = environment())
  X <- as.matrix(Hald[, -5])
  Xc <- scale(X, scale = FALSE)
  list(X = X, Xc = Xc, Xs = sweep(Xc, 2, sqrt(colMeans(Xc^2)), "/"), y = Hald$Y)
}

test_that("ridge priors: constructors and their arguments", {
  r <- ridge_fixed(2)
  expect_s3_class(r, "prior")
  expect_equal(r$hyper, 2)
  expect_true(r$hyper.parameters$scaled.X)
  h <- ridge_half_cauchy(3, scaled.X = FALSE)
  expect_equal(h$class, "ridge-half-cauchy")
  expect_false(h$hyper.parameters$scaled.X)
  expect_error(ridge_fixed(-1), "positive")
  expect_error(ridge_fixed(c(1, 2)), "positive")
  expect_error(ridge_half_cauchy(Inf), "positive")
  expect_error(ridge_fixed(1, scaled.X = NA), "scaled.X")
  expect_equal(ridge_hyper_g()$hyper, 3)
  expect_error(ridge_hyper_g(2), "greater than 2")
})

test_that("ridge priors: one model against the R reference (C entry point)", {
  d <- .hald.scaled()
  X <- cbind(1, d$Xs)
  for (cols in list(1:4, c(1, 3), 2)) {
    r <- .ridge.ref(d$Xs, d$y, cols, 2)
    fit <- .Call(BAS:::C_lm_ridge_fit, d$y, X, rep(1, 13),
                 as.integer(c(0, cols)), 2, 10L)
    expect_equal(fit$logmarg, r$lbf, tolerance = 1e-10)
    expect_equal(fit$coefficients, c(mean(d$y), r$beta), tolerance = 1e-10)
    expect_equal(fit$se[-1], r$se, tolerance = 1e-10)
    hc <- .Call(BAS:::C_lm_ridge_fit, d$y, X, rep(1, 13),
                as.integer(c(0, cols)), 1, 11L)
    expect_equal(hc$logmarg, .ridge.hc.ref(d$Xs, d$y, cols, 1), tolerance = 1e-8)
    hg <- .Call(BAS:::C_lm_ridge_fit, d$y, X, rep(1, 13),
                as.integer(c(0, cols)), 2.5, 12L)
    expect_equal(hg$logmarg, .ridge.hc.ref(d$Xs, d$y, cols, 2.5, "hyper-g"),
                 tolerance = 1e-8)
  }
})

test_that("ridge-fixed: enumeration, coefficients on the scale of X, string = object", {
  d <- .hald.scaled()
  data(Hald)
  for (scaled in c(TRUE, FALSE)) {
    g <- if (scaled) 2 else 100
    Xc <- if (scaled) d$Xs else d$Xc
    b <- bas.lm(Y ~ ., data = Hald, prior = ridge_fixed(g, scaled.X = scaled),
                modelprior = uniform())
    expect_equal(b$n.models, 16)
    ref <- sapply(b$which, function(w) .ridge.ref(Xc, d$y, w[-1], g)$lbf)
    expect_equal(b$logmarg, ref, tolerance = 1e-10)
    expect_true(all(b$shrinkage == 1))
    full <- which(b$size == 5)
    beta <- .ridge.ref(Xc, d$y, 1:4, g)$beta
    if (scaled) beta <- beta / sqrt(colMeans(d$Xc^2))
    expect_equal(b$mle[[full]][-1], beta, tolerance = 1e-10)
    expect_equal(b$scale.x, if (scaled) sqrt(colMeans(d$Xc^2)) else NULL,
                 tolerance = 1e-12, check.attributes = FALSE)
  }
  b1 <- bas.lm(Y ~ ., data = Hald, prior = "ridge-fixed", alpha = 2,
               modelprior = uniform())
  b2 <- bas.lm(Y ~ ., data = Hald, prior = ridge_fixed(2), modelprior = uniform())
  k1 <- sapply(b1$which, paste, collapse = ",")
  k2 <- sapply(b2$which, paste, collapse = ",")
  expect_equal(b1$logmarg[order(k1)], b2$logmarg[order(k2)])
  expect_equal(b1$prior, "ridge-fixed")
  b3 <- bas.lm(Y ~ ., data = Hald, prior = "ridge-half-cauchy", modelprior = uniform())
  expect_equal(b3$alpha, 1)
})

test_that("ridge priors: the samplers agree with enumeration, and refit", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  key <- function(o) sapply(o$which, paste, collapse = ",")
  for (pr in list(ridge_fixed(2), ridge_half_cauchy(1))) {
    e <- bas.lm(y ~ ., data = UScrime, prior = pr, modelprior = uniform())
    lm.e <- setNames(e$logmarg, key(e))
    for (m in c("MCMC", "MCMC+BAS", "AMCMC", "ASI", "deterministic")) {
      set.seed(2)
      o <- bas.lm(y ~ ., data = UScrime, prior = pr, modelprior = uniform(),
                  method = m, n.models = 1000, MCMC.iterations = 5000)
      expect_equal(unname(o$logmarg), unname(lm.e[key(o)]), tolerance = 1e-10)
    }
    # without stored coefficients: computed again with the same prior
    o2 <- bas.lm(y ~ ., data = UScrime, prior = pr, modelprior = uniform(),
                 coefficients = FALSE)
    c1 <- coef(e)
    c2 <- coef(o2, n.models = e$n.models)
    expect_equal(c1$postmean, c2$postmean, tolerance = 1e-10)
    expect_equal(c1$postsd, c2$postsd, tolerance = 1e-10)
  }
  # the Rao-Blackwellized conditionals with g fixed (penalised updates)
  e <- bas.lm(y ~ ., data = UScrime, prior = ridge_fixed(2), modelprior = uniform())
  set.seed(3)
  a <- bas.lm(y ~ ., data = UScrime, prior = ridge_fixed(2), modelprior = uniform(),
              method = "AMCMC", MCMC.iterations = 10000,
              amcmc.control = list(RB.all = TRUE))
  expect_lt(max(abs(a$probne0.RB - e$probne0)), 0.02)
})

test_that("ridge-half-cauchy: models that fit exactly (p > n)", {
  skip_on_cran()
  data(UScrime, package = "MASS")
  UScrime[, -2] <- log(UScrime[, -2])
  sub <- UScrime[1:12, ]
  s <- suppressWarnings(bas.lm(y ~ ., data = sub, prior = ridge_half_cauchy(),
                               modelprior = uniform()))
  expect_false(anyNA(s$logmarg))
  expect_true(all(s$rank == s$size))
  X <- model.matrix(y ~ ., sub)[, -1]
  Xc <- scale(X, scale = FALSE)
  Xs <- sweep(Xc, 2, sqrt(colMeans(Xc^2)), "/")
  full <- which(s$size == 16)
  expect_equal(s$logmarg[full], .ridge.hc.ref(Xs, sub$y, 1:15, 1), tolerance = 1e-6)
})

test_that("ridge priors: what is refused", {
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, prior = ridge_fixed(), alpha = 2),
               "alpha is given by the prior object")
  expect_error(bas.lm(Y ~ ., data = Hald, prior = g.prior(3)),
               "give the others by name")
  expect_error(bas.lm(Y ~ ., data = Hald, prior = "ridge-fixed", alpha = -1),
               "alpha must be positive")
  expect_error(bas.lm(Y ~ ., data = Hald, prior = ridge_half_cauchy(),
                      method = "ASI", asi.control = list(RB = TRUE)),
               "Rao-Blackwellized")
  b <- bas.lm(Y ~ ., data = Hald, prior = "ridge-fixed", modelprior = uniform())
  # predictions with standard errors: for g fixed, the t scale from data
  # augmentation
  p <- predict(b, newdata = Hald[1:3, ], se.fit = TRUE, estimator = "HPM")
  X <- scale(as.matrix(Hald[, -5]), scale = FALSE)
  sx <- sqrt(colMeans(X^2))
  cols <- b$which[[p$best]][-1]
  Xs <- sweep(X, 2, sx, "/")[, cols, drop = FALSE]
  Mi <- solve(crossprod(Xs) + diag(1, length(cols)))
  yc <- Hald$Y - mean(Hald$Y)
  S <- sum(yc^2) - sum(crossprod(Xs, yc) * (Mi %*% crossprod(Xs, yc)))
  xn <- Xs[1:3, , drop = FALSE]
  expect_equal(p$se.fit, sqrt(S / 12 * (1 / 13 + rowSums((xn %*% Mi) * xn))),
               check.attributes = FALSE)
  expect_equal(p$se.pred, sqrt(p$se.fit^2 + S / 12), check.attributes = FALSE)
  expect_length(confint(p)[, 1], 3)
  expect_error(update(b, newprior = "BIC"), "cannot change the prior")
  expect_error(bas.glm(Y > 95 ~ ., data = Hald, family = binomial(),
                       betaprior = ridge_fixed()), "only in bas.lm")
  # predictions without standard errors work
  expect_length(predict(b, estimator = "BMA")$fit, 13)
})

test_that("ridge priors with orthogonal predictors: the g-prior with n g", {
  # with X'X = n I (centred, scaled) the ridge prior with g is the g-prior
  # with n g, and the hyper-g ridge prior is hyper-g-n
  set.seed(42)
  n <- 40
  p <- 6
  X <- qr.Q(qr(scale(matrix(rnorm(n * p), n), scale = FALSE))) * sqrt(n)
  colnames(X) <- paste0("x", 1:p)
  d <- data.frame(y = drop(X %*% c(1, 0.5, 0, 0, 0.2, 0)) + rnorm(n, sd = 2), X)
  key <- function(o) sapply(o$which, paste, collapse = ",")
  same <- function(a, b) {
    expect_equal(a$logmarg[order(key(a))], b$logmarg[order(key(b))], tolerance = 1e-9)
    expect_equal(a$probne0, b$probne0, tolerance = 1e-9)
    expect_equal(coef(a)$postmean, coef(b)$postmean, tolerance = 1e-9)
    # the posterior sds: the ridge code (eigendecomposition, quadrature over
    # log g) against the g-priors' (coef.bas(), E[s] and E[s^2])
    expect_equal(coef(a)$postsd, coef(b)$postsd, tolerance = 1e-9)
    # predictions and their standard errors (lm_ridge_predict() in C against
    # the moments of s in R), for BMA and the HPM
    pa <- predict(a, newdata = d[1:5, ], se.fit = TRUE)
    pb <- predict(b, newdata = d[1:5, ], se.fit = TRUE)
    expect_equal(pa$fit, pb$fit, tolerance = 1e-9, check.attributes = FALSE)
    expect_equal(pa$se.bma.fit, pb$se.bma.fit, tolerance = 1e-9)
    expect_equal(pa$se.bma.pred, pb$se.bma.pred, tolerance = 1e-9)
    ha <- predict(a, newdata = d[1:5, ], se.fit = TRUE, estimator = "HPM")
    hb <- predict(b, newdata = d[1:5, ], se.fit = TRUE, estimator = "HPM")
    expect_equal(ha$se.fit, hb$se.fit, tolerance = 1e-9)
    expect_equal(ha$se.pred, hb$se.pred, tolerance = 1e-9)
  }
  same(bas.lm(y ~ ., d, prior = ridge_fixed(10), modelprior = uniform()),
       bas.lm(y ~ ., d, prior = "g-prior", alpha = 10 * n, modelprior = uniform()))
  for (a in c(2.5, 4)) {
    same(bas.lm(y ~ ., d, prior = ridge_hyper_g(a), modelprior = uniform()),
         bas.lm(y ~ ., d, prior = "hyper-g-n", alpha = a, modelprior = uniform()))
  }
  # the posterior standard deviations are exact: the t scale with n - 1 df
  r <- bas.lm(y ~ ., d, prior = ridge_fixed(10), modelprior = uniform())
  full <- which(r$size == p + 1)
  s <- 10 * n / (1 + 10 * n)
  SSY <- sum((d$y - mean(d$y))^2)
  R2 <- summary(lm(y ~ ., d))$r.squared
  expect_equal(unname(r$mle.se[[full]][-1]), rep(sqrt(s * SSY * (1 - s * R2) / (n - 1) / n), p),
               tolerance = 1e-10)
})

test_that("ridge-hyper-g: infinite posterior sd in the null space when E[g | y] is", {
  # two identical columns: rank 1; E[g | y] is finite only for a > 3
  set.seed(1)
  n <- 20
  x <- rnorm(n)
  x <- (x - mean(x)) / sqrt(mean((x - mean(x))^2))
  y <- x + rnorm(n)
  X <- cbind(1, x, x)
  f3 <- .Call(BAS:::C_lm_ridge_fit, y, X, rep(1, n), 0:2, 3, 12L)
  expect_true(all(is.infinite(f3$se[2:3])))
  expect_true(is.finite(f3$logmarg))
  f35 <- .Call(BAS:::C_lm_ridge_fit, y, X, rep(1, n), 0:2, 3.5, 12L)
  expect_true(all(is.finite(f35$se)))
  data(Hald)
  expect_error(bas.lm(Y ~ ., data = Hald, prior = ridge_hyper_g(),
                      method = "AMCMC", amcmc.control = list(RB.all = TRUE)),
               "Rao-Blackwellized")
  expect_error(bas.lm(Y ~ ., data = Hald, prior = "ridge-hyper-g", alpha = 2),
               "greater than 2")
  # the samplers (and the plug-in g of the AMCMC burnin) with hyper-g
  e <- bas.lm(Y ~ ., data = Hald, prior = ridge_hyper_g(4), modelprior = uniform())
  set.seed(4)
  o <- bas.lm(Y ~ ., data = Hald, prior = ridge_hyper_g(4), modelprior = uniform(),
              method = "AMCMC", MCMC.iterations = 2000)
  k <- function(o) sapply(o$which, paste, collapse = ",")
  expect_equal(unname(o$logmarg), unname(setNames(e$logmarg, k(e))[k(o)]),
               tolerance = 1e-10)
  # refit with hyper-g
  o2 <- bas.lm(Y ~ ., data = Hald, prior = ridge_hyper_g(4), modelprior = uniform(),
               coefficients = FALSE)
  expect_equal(coef(o2, n.models = 16)$postsd, coef(e)$postsd, tolerance = 1e-10)
})
