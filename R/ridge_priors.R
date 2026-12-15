#' Ridge Priors for the Coefficients of Linear Models
#'
#' Create objects for the ridge priors of \code{\link{bas.lm}}: independent
#' normal priors on the coefficients of the predictors in a model,
#' \deqn{\beta_\gamma | \sigma^2, g \sim N(0, \sigma^2 g I),} with a flat
#' prior on the intercept and \eqn{p(\sigma^2) \propto 1/\sigma^2}.  With
#' \code{ridge_fixed} g is fixed; with \code{ridge_half_cauchy} g has a
#' half-Cauchy prior with scale \code{scale}, \deqn{p(g) = \frac{2}{\pi s (1
#' + (g/s)^2)}, \quad g > 0,} and with \code{ridge_hyper_g} the hyper-g prior
#' of Liang et al. (2008), \deqn{p(g) = \frac{a - 2}{2} (1 + g)^{-a/2}, \quad
#' g > 0,} for which g/(1 + g) has a Beta(1, a/2 - 1) distribution.  For
#' these the marginal likelihood and the posterior moments of the
#' coefficients are obtained by numerical integration over log(g), from the
#' eigendecomposition of \eqn{X_\gamma'X_\gamma}.  Both have a finite
#' density at g = 0; the hyper-g prior has the heavier tail for a < 4
#' (order \eqn{g^{-a/2}} against \eqn{g^{-2}}).  With orthogonal
#' predictors and \code{scaled.X = TRUE} (\eqn{X'X = n I}) the ridge prior
#' with g is Zellner's g-prior with n g, so that \code{ridge_fixed(g)} is
#' \code{prior = "g-prior"} with \code{alpha = n g} and
#' \code{ridge_hyper_g(a)} is \code{prior = "hyper-g-n"} with \code{alpha =
#' a}.
#'
#' The prior with a fixed g is that of Schäfer and Chopin (2013), and of
#' Griffin, Łatuszyński and Steel (2021), with g = 100 and \code{scaled.X =
#' FALSE}.  The published version of the latter puts a half-Cauchy prior on
#' g; their Matlab code (Version 3.0, the update of g) uses the hyper-g
#' prior with a = 4, \eqn{p(g) = (1 + g)^{-2}}.  Unlike the g-priors, the ridge priors are not invariant to the scale
#' of the predictors: with \code{scaled.X = TRUE} (the default) the
#' predictors are centred and divided by their (weighted) root mean squares
#' before the prior is applied, so that \code{g = 1} is a unit-information
#' prior on each standardized coefficient.  Either way, the coefficients
#' returned (\code{coef()}) are on the scale of the original predictors.
#' The prior gives every model a posterior, including models with more
#' predictors than observations.
#'
#' The prior can also be given to \code{bas.lm} by name, \code{prior =
#' "ridge-fixed"}, \code{"ridge-half-cauchy"} or \code{"ridge-hyper-g"},
#' with \code{alpha} the g, the scale or a, and \code{scaled.X = TRUE}.
#'
#' @param g the prior variance of each coefficient, relative to
#'   \eqn{\sigma^2}.
#' @param scale the scale of the half-Cauchy prior on g.
#' @param a the parameter of the hyper-g prior on g, greater than 2.
#' @param scaled.X logical: standardize the predictors before applying the
#'   prior (see Details).
#' @return an object of class \code{"prior"}, with the family and
#'   hyperparameters.
#' @references Liang, F., Paulo, R., Molina, G., Clyde, M. A. and Berger,
#'   J. O. (2008) Mixtures of g priors for Bayesian variable selection.
#'   Journal of the American Statistical Association 103, 410-423.
#'   \doi{10.1198/016214507000001337}
#'
#'   Schäfer, C. and Chopin, N. (2013) Sequential Monte Carlo on
#'   large binary sampling spaces. Statistics and Computing 23, 163-184.
#'   \doi{10.1007/s11222-011-9299-z}
#'
#'   Griffin, J. E., Łatuszyński, K. G. and Steel, M. F. J. (2021) In search
#'   of lost mixing time: adaptive Markov chain Monte Carlo schemes for
#'   Bayesian variable selection with very large p. Biometrika 108, 53-69.
#'   \doi{10.1093/biomet/asaa055}
#' @seealso \code{\link{bas.lm}}
#' @family beta priors
#' @examples
#' data(Hald)
#' hald.ridge <- bas.lm(Y ~ ., data = Hald, prior = ridge_fixed(g = 1),
#'                      modelprior = uniform())
#' coef(hald.ridge)
#' hald.hc <- bas.lm(Y ~ ., data = Hald, prior = ridge_half_cauchy(),
#'                   modelprior = uniform())
#' hald.hc$probne0
#' hald.hg <- bas.lm(Y ~ ., data = Hald, prior = ridge_hyper_g(4),
#'                   modelprior = uniform())
#' @rdname ridge_priors
#' @export
ridge_fixed <- function(g = 1, scaled.X = TRUE) {
  .check.ridge.args(g, scaled.X, "g")
  structure(list(
    family = "ridge_fixed", class = "ridge-fixed",
    hyper = as.numeric(g),
    hyper.parameters = list(g = as.numeric(g), scaled.X = scaled.X)
  ),
  class = "prior"
  )
}

#' @rdname ridge_priors
#' @export
ridge_half_cauchy <- function(scale = 1, scaled.X = TRUE) {
  .check.ridge.args(scale, scaled.X, "scale")
  structure(list(
    family = "ridge_half_cauchy", class = "ridge-half-cauchy",
    hyper = as.numeric(scale),
    hyper.parameters = list(scale = as.numeric(scale), scaled.X = scaled.X)
  ),
  class = "prior"
  )
}

#' @rdname ridge_priors
#' @export
ridge_hyper_g <- function(a = 3, scaled.X = TRUE) {
  .check.ridge.args(a, scaled.X, "a")
  if (!(a > 2)) stop("a must be greater than 2")
  structure(list(
    family = "ridge_hyper_g", class = "ridge-hyper-g",
    hyper = as.numeric(a),
    hyper.parameters = list(a = as.numeric(a), scaled.X = scaled.X)
  ),
  class = "prior"
  )
}

.check.ridge.args <- function(x, scaled.X, name) {
  if (!(is.numeric(x) && length(x) == 1 && is.finite(x) && x > 0)) {
    stop(name, " must be a positive number")
  }
  if (!(is.logical(scaled.X) && length(scaled.X) == 1 && !is.na(scaled.X))) {
    stop("scaled.X must be TRUE or FALSE")
  }
  invisible(NULL)
}

# TRUE for the names of the ridge priors of bas.lm()
.is.ridge <- function(prior) {
  is.character(prior) && length(prior) == 1 &&
    prior %in% c("ridge-fixed", "ridge-half-cauchy", "ridge-hyper-g")
}

# the weighted root mean squares of the centred predictors (all but the
# first column of X), 1 for a constant column
.ridge.scale <- function(X, weights) {
  s <- sqrt(colSums(weights * X[, -1, drop = FALSE]^2) / sum(weights))
  s[!(s > 0)] <- 1
  s
}

# coefficients and standard errors of the models (which: the 0-based
# columns, 0 the intercept) from the scaled predictors back on the scale
# of X
.ridge.unscale <- function(mle, mle.se, which, scale.x) {
  sc <- c(1, scale.x)
  for (m in seq_along(which)) {
    if (is.null(mle[[m]])) next
    d <- sc[which[[m]] + 1]
    mle[[m]] <- mle[[m]] / d
    mle.se[[m]] <- mle.se[[m]] / d
  }
  list(mle = mle, mle.se = mle.se)
}
