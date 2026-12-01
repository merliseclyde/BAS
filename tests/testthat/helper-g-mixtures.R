# Reference values for mixtures of g-priors in bas.lm(), by integrate() over
# u = log(g), scaled at the maximum (GitHub issues #114 and #115).
# d is the rank of the model including the intercept; alpha is rscale^2 for
# "JZS" and the hyperparameter for "hyper-g" and "hyper-g-n".
gmix_reference <- function(R2, n, d, alpha, prior = "JZS") {
  if (d <= 1) return(c(logmarg = 0, shrinkage = 1))
  if (d >= n) {
    # saturated model: the posterior of g is its prior
    return(c(logmarg = 0, shrinkage = gmix_prior_mean(n, alpha, prior)))
  }
  # perfect fits are evaluated at R2 = 1 - .Machine$double.eps
  R2 <- min(R2, 1 - .Machine$double.eps)
  log1pexp <- function(x) ifelse(x > 30, x, log1p(exp(x)))
  logprior <- switch(prior,
    "JZS" = function(u) 0.5 * log(0.5 * n * alpha) - lgamma(0.5) - 1.5 * u -
      0.5 * alpha * n * exp(-u),
    "hyper-g" = function(u) log(alpha / 2 - 1) - alpha / 2 * log1pexp(u),
    "hyper-g-n" = function(u) log(alpha / 2 - 1) - log(n) -
      alpha / 2 * log1pexp(u - log(n))
  )
  logf <- function(u) {
    0.5 * ((n - d) * log1pexp(u) - (n - 1) * log1pexp(u + log1p(-R2))) +
      logprior(u) + u
  }
  opt <- optimize(logf, c(-log(n) - 30, log(n) - log1p(-R2) + 30),
                  maximum = TRUE, tol = 1e-10)
  f <- function(u) {
    v <- exp(logf(u) - opt$objective)
    v[!is.finite(v)] <- 0
    v
  }
  int <- function(h) {
    integrate(h, -Inf, opt$maximum, rel.tol = 1e-9)$value +
      integrate(h, opt$maximum, Inf, rel.tol = 1e-9)$value
  }
  I <- int(f)
  Is <- int(function(u) f(u) * plogis(u))
  c(logmarg = log(I) + opt$objective, shrinkage = Is / I)
}

# prior mean of g/(1 + g)
gmix_prior_mean <- function(n, alpha, prior) {
  dens <- switch(prior,
    "JZS" = function(g) sqrt(n * alpha / 2) / gamma(0.5) * g^(-1.5) *
      exp(-n * alpha / (2 * g)),
    "hyper-g" = function(g) (alpha - 2) / 2 * (1 + g)^(-alpha / 2),
    "hyper-g-n" = function(g) (alpha - 2) / (2 * n) * (1 + g / n)^(-alpha / 2)
  )
  integrate(function(g) g / (1 + g) * dens(g), 0, Inf, rel.tol = 1e-10)$value
}

# check all models in a bas.lm fit against gmix_reference()
gmix_check <- function(fit, alpha = fit$alpha, prior = fit$prior, tol = 1e-6) {
  ref <- t(vapply(seq_along(fit$which), function(m)
    gmix_reference(fit$R2[m], fit$n, fit$rank[m], alpha, prior), numeric(2)))
  testthat::expect_equal(fit$logmarg, unname(ref[, "logmarg"]), tolerance = tol)
  testthat::expect_equal(fit$shrinkage, unname(ref[, "shrinkage"]), tolerance = tol)
}

# log marginal likelihood and shrinkage for a single model from the C code
gmix_C <- function(R2, n, d, alpha, prior) {
  method <- c("hyper-g" = 1L, "hyper-g-laplace" = 6L, "hyper-g-n" = 8L,
              "JZS" = 9L)[[prior]]
  tmp <- .C(BAS:::C_gexpectations_vect, nmodels = 1L, p = as.integer(d),
            pmodel = as.integer(d), nobs = as.integer(n), R2 = as.double(R2),
            alpha = as.double(alpha), method = method,
            RSquareFull = as.double(R2), SSY = 1, logmarg = 0, shrinkage = 0)
  c(logmarg = tmp$logmarg, shrinkage = tmp$shrinkage)
}

# reorder the models in `fit` to match those in `target`
match_models <- function(fit, target) {
  key <- function(x) vapply(x$which, function(w) paste(sort(w), collapse = ","), "")
  match(key(target), key(fit))
}
