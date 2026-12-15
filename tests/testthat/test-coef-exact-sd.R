context("exact posterior standard deviations of the coefficients (bas.lm)")

# the exact posterior variances of the coefficients of one model under a
# mixture of g-priors with log prior density lprior on g, by integrate()
.gmix.var.ref <- function(X, y, lprior) {
  n <- length(y)
  Xc <- scale(X, scale = FALSE)
  yc <- y - mean(y)
  SSY <- sum(yc^2)
  V <- solve(crossprod(Xc))
  bh <- drop(V %*% crossprod(Xc, yc))
  R2 <- 1 - sum((yc - Xc %*% bh)^2) / SSY
  q <- ncol(X)
  lw <- function(u) {
    g <- exp(u)
    (n - 1 - q) / 2 * log1p(g) - (n - 1) / 2 * log1p(g * (1 - R2)) + lprior(g) + u
  }
  m <- optimize(lw, c(-20, 30), maximum = TRUE)$objective
  E <- function(f) {
    integrate(function(u) exp(lw(u) - m) * f(exp(u)), -40, 60,
              rel.tol = 1e-12, subdivisions = 2000)$value
  }
  Z <- E(function(g) 1)
  Es <- E(function(g) g / (1 + g)) / Z
  Es2 <- E(function(g) (g / (1 + g))^2) / Z
  c(SSY * (1 - Es * R2) / (n - 3) / n,
    SSY * (Es - R2 * Es2) * diag(V) / (n - 3) + (Es2 - Es^2) * bh^2)
}

.crime <- function() {
  data(UScrime, package = "MASS", envir = environment())
  UScrime[, -2] <- log(UScrime[, -2])
  UScrime[, c("y", "M", "Ed", "Po1", "NW", "U2", "Ineq", "Prob")]
}

test_that("g-prior: conditionalsd is the scale of the posterior t", {
  d <- .crime()
  n <- nrow(d)
  X <- model.matrix(y ~ ., d)[, -1]
  g <- 100
  s <- g / (1 + g)
  o <- bas.lm(y ~ ., d, prior = "g-prior", alpha = g, modelprior = uniform())
  cf <- coef(o)
  i <- which(order(-o$postprobs) == which(o$size == ncol(X) + 1))
  Xc <- scale(X, scale = FALSE)
  yc <- d$y - mean(d$y)
  R2 <- summary(lm(y ~ ., d))$r.squared
  S <- sum(yc^2) * (1 - s * R2)
  expect_equal(unname(cf$conditionalsd[i, ]),
               sqrt(c(S / (n - 1) / n, s * S * diag(solve(crossprod(Xc))) / (n - 1))),
               tolerance = 1e-10, check.attributes = FALSE)
  # postsd: the variance of the t (n - 1 df) and of the conditional means
  v <- cf$conditionalsd^2 * (n - 1) / (n - 3)
  m <- sweep(cf$conditionalmeans, 2, cf$postmean)
  expect_equal(cf$postsd, sqrt(drop(cf$postprobs %*% v + cf$postprobs %*% m^2)),
               check.attributes = FALSE)
})

test_that("mixtures of g-priors: exact conditional variances", {
  d <- .crime()
  n <- nrow(d)
  X <- model.matrix(y ~ ., d)[, -1]
  priors <- list(
    list("hyper-g", 3, function(g) log(0.5) - 1.5 * log1p(g)),
    list("hyper-g-n", 3, function(g) log(0.5) - log(n) - 1.5 * log1p(g / n)),
    list("JZS", 1, function(g) dgamma(1 / g, 0.5, rate = n / 2, log = TRUE) - 2 * log(g))
  )
  for (pr in priors) {
    o <- bas.lm(y ~ ., d, prior = pr[[1]], alpha = pr[[2]], modelprior = uniform())
    cf <- coef(o)
    i <- which(order(-o$postprobs) == which(o$size == ncol(X) + 1))
    expect_equal(unname(cf$conditionalsd[i, ]^2 * (n - 1) / (n - 3)),
                 .gmix.var.ref(X, d$y, pr[[3]]), tolerance = 1e-8, check.attributes = FALSE)
  }
  # EB-local: g plugged in, the t scale with its shrinkage
  o <- bas.lm(y ~ ., d, prior = "EB-local", modelprior = uniform())
  cf <- coef(o)
  i <- which(order(-o$postprobs) == which(o$size == ncol(X) + 1))
  s <- o$shrinkage[which(o$size == ncol(X) + 1)]
  S <- sum((d$y - mean(d$y))^2) * (1 - s * summary(lm(y ~ ., d))$r.squared)
  expect_equal(unname(cf$conditionalsd[i, 1]), sqrt(S / (n - 1) / n), tolerance = 1e-10)
})

test_that("BIC: postsd is the sd of the t with n - p df", {
  data(Hald)
  o <- bas.lm(Y ~ ., data = Hald, prior = "BIC", modelprior = uniform())
  cf <- coef(o)
  df <- o$df[order(-o$postprobs)]
  v <- cf$conditionalsd^2 * df / (df - 2)
  m <- sweep(cf$conditionalmeans, 2, cf$postmean)
  expect_equal(cf$postsd, sqrt(drop(cf$postprobs %*% v + cf$postprobs %*% m^2)),
               check.attributes = FALSE)
  # with the MLE standard errors as the scales
  top <- order(-o$postprobs)[1]
  expect_equal(cf$conditionalsd[1, o$which[[top]] + 1], o$mle.se[[top]],
               check.attributes = FALSE)
})

test_that("exact fits and saturated models keep finite scales", {
  # n = 6: the full model (5 predictors and the intercept) is saturated
  set.seed(3)
  d <- data.frame(matrix(rnorm(30), 6))
  d$y <- rnorm(6)
  o <- suppressWarnings(bas.lm(y ~ ., d, prior = "hyper-g", alpha = 3,
                               modelprior = uniform()))
  cf <- coef(o)
  expect_false(anyNA(cf$conditionalsd))
  expect_false(anyNA(cf$postsd))
  # an exact fit with residual degrees of freedom: the old scale is kept
  d2 <- data.frame(x1 = 1:10, x2 = c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3))
  d2$y <- 1 + 2 * d2$x1
  o2 <- suppressWarnings(bas.lm(y ~ ., d2, prior = "g-prior", alpha = 10,
                                modelprior = uniform()))
  expect_false(anyNA(coef(o2)$conditionalsd))
})

test_that("predict: exact variances of the mean and of new observations", {
  d <- .crime()
  n <- nrow(d)
  X <- model.matrix(y ~ ., d)[, -1]
  q <- ncol(X)
  Xc <- sweep(X, 2, colMeans(X))
  yc <- d$y - mean(d$y)
  SSY <- sum(yc^2)
  V <- solve(crossprod(Xc))
  bh <- drop(V %*% crossprod(Xc, yc))
  R2 <- 1 - sum((yc - Xc %*% bh)^2) / SSY
  new <- d[c(3, 10, 20), ]
  xn <- sweep(model.matrix(y ~ ., new)[, -1], 2, colMeans(X))
  h <- rowSums((xn %*% V) * xn)
  b <- drop(xn %*% bh)
  lprior <- function(g) log(0.5) - 1.5 * log1p(g)
  lw <- function(u) {
    (n - 1 - q) / 2 * log1p(exp(u)) - (n - 1) / 2 * log1p(exp(u) * (1 - R2)) +
      lprior(exp(u)) + u
  }
  m <- optimize(lw, c(-20, 30), maximum = TRUE)$objective
  E <- function(f) {
    integrate(function(u) exp(lw(u) - m) * f(exp(u)), -40, 60,
              rel.tol = 1e-12, subdivisions = 2000)$value
  }
  Z <- E(function(g) 1)
  s1 <- E(function(g) g / (1 + g)) / Z
  s2 <- E(function(g) (g / (1 + g))^2) / Z
  vf <- (SSY * (1 - s1 * R2) / n + SSY * (s1 - R2 * s2) * h) / (n - 3) + (s2 - s1^2) * b^2
  vp <- vf + SSY * (1 - s1 * R2) / (n - 3)
  o <- bas.lm(y ~ ., d, prior = "hyper-g", alpha = 3, modelprior = uniform())
  p <- predict(o, newdata = new, se.fit = TRUE)
  i <- which(o$size[p$best] == q + 1)
  expect_equal(p$se.fit[i, ]^2 * (n - 1) / (n - 3), vf, tolerance = 1e-8,
               check.attributes = FALSE)
  expect_equal(p$se.pred[i, ]^2 * (n - 1) / (n - 3), vp, tolerance = 1e-8,
               check.attributes = FALSE)
  # BMA: the variances of the t's and of the conditional means
  df <- p$df
  v <- sweep(p$se.fit^2, 1, df / (df - 2), FUN = "*")
  expect_equal(p$se.bma.fit,
               sqrt(drop(p$postprobs %*% v + p$postprobs %*% sweep(p$Ypred, 2, p$fit)^2)))
  # a single model (HPM)
  ph <- predict(o, newdata = new, se.fit = TRUE, estimator = "HPM")
  expect_equal(ph$se.fit, p$se.fit[1, ], check.attributes = FALSE)
  # g fixed: the exact t scale
  g <- 50
  s <- g / (1 + g)
  o <- bas.lm(y ~ ., d, prior = "g-prior", alpha = g, modelprior = uniform())
  p <- predict(o, newdata = new, se.fit = TRUE)
  i <- which(o$size[p$best] == q + 1)
  S <- SSY * (1 - s * R2)
  expect_equal(p$se.fit[i, ], sqrt(S / (n - 1) * (1 / n + s * h)), tolerance = 1e-10,
               check.attributes = FALSE)
})
