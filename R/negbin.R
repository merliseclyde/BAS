#' Negative binomial family for bas.glm
#'
#' Family objects for negative binomial regression with \code{\link{bas.glm}}
#' (GitHub issue #15).  The default, \code{type = "NB2"}, is the negative
#' binomial model with variance \eqn{\mu + \mu^2/\theta} of
#' \code{MASS::glm.nb} and \code{MASS::negative.binomial}, from a Poisson
#' model with a Gamma random effect with shape \eqn{\theta}.  For fixed
#' \eqn{\theta} this is a GLM with dispersion 1; if \code{theta} is
#' \code{NULL} (the default), \eqn{\theta} is estimated for each model by
#' maximizing its marginal likelihood (with \eqn{g} integrated out), an
#' empirical Bayes estimate (the maximum likelihood estimate for the AIC
#' and BIC priors).  Each model is then refit by IRLS at each value of
#' \eqn{\theta} visited by a one-dimensional search, about 20 to 30 fits,
#' so this is slower than a fixed \eqn{\theta}.  \code{bas.glm} also
#' accepts \code{MASS::negative.binomial(theta)} as the family, with
#' \eqn{\theta} fixed.
#'
#' \code{type = "NB1"} is the negative binomial model with variance
#' \eqn{\phi\mu}, \eqn{\phi > 1}, from a Poisson model with a Gamma random
#' effect with scale proportional to the mean.  It is not a GLM, as the
#' shape \eqn{\mu/(\phi - 1)} depends on the mean, and is approximated by
#' the \code{quasipoisson()} family, which has the same mean and variance
#' and so the same extended quasi-likelihood; \code{negbin(type = "NB1")}
#' returns \code{quasipoisson(link)}, and the dispersion is integrated out
#' or estimated as for the other families with an unknown dispersion (see
#' the \code{dispersion} argument of \code{\link{bas.glm}}).
#'
#' @param theta the shape \eqn{\theta} of the NB2 model, or \code{NULL} to
#' estimate it for each model.
#' @param link the link function; only \code{"log"} is available.
#' @param type \code{"NB2"} (the default) or \code{"NB1"}.
#' @return a family object of class \code{"family"}; for NB2 the family
#' name is \code{"negbin"} and the component \code{theta} is the fixed
#' value or \code{NA}.  The \code{bas.glm} object has a component
#' \code{theta} with the value of \eqn{\theta} for each model.
#' @seealso \code{\link{bas.glm}}
#' @examples
#' data(Pima.tr, package = "MASS")
#' pima.nb <- bas.glm(npreg ~ age + bmi + glu, data = Pima.tr,
#'                    family = negbin(), betaprior = g.prior(nrow(Pima.tr)),
#'                    modelprior = uniform(), method = "BAS")
#' pima.nb$theta
#' @family BMA functions
#' @export
negbin <- function(theta = NULL, link = "log", type = c("NB2", "NB1")) {
  type <- match.arg(type)
  if (!identical(link, "log")) {
    stop("only the log link is implemented for the negative binomial")
  }
  if (type == "NB1") {
    return(stats::quasipoisson(link = "log"))
  }
  if (is.null(theta)) {
    theta <- NA_real_
  }
  if (!(is.numeric(theta) && length(theta) == 1 && (is.na(theta) || theta > 0))) {
    stop("theta must be NULL or a positive number")
  }
  theta <- as.numeric(theta)
  lnk <- stats::make.link("log")
  structure(list(
    family = "negbin",
    link = "log",
    linkfun = lnk$linkfun,
    linkinv = lnk$linkinv,
    variance = function(mu) mu + mu^2 / theta,
    dev.resids = function(y, mu, wt) .negbin.dev.resids(y, mu, wt, theta),
    aic = function(y, n, mu, wt, dev) {
      -2 * sum(wt * stats::dnbinom(y, size = theta, mu = mu, log = TRUE))
    },
    mu.eta = lnk$mu.eta,
    initialize = expression({
      if (any(y < 0)) {
        stop("negative values not allowed for the negative binomial family")
      }
      n <- rep(1, nobs)
      mustart <- y + (y == 0) / 6
    }),
    validmu = function(mu) all(mu > 0),
    valideta = function(eta) TRUE,
    theta = theta
  ), class = "family")
}
