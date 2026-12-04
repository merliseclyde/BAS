#' Families with overdispersion for bas.glm
#'
#' Family objects for \code{\link{bas.glm}} that determine how 
#' the parameters the allow for overdisperion in the sample model is handled: fully Bayes 
#' ( \code{_FB})
#' where the parameter is integrated out of the marginal likelihood
#' of each model  or replaced by its empirical
#' Bayes estimate, which maximizes the marginal likelihood of each model with
#' \eqn{g} integrated out (\code{_EB}; for the AIC and BIC priors this is the
#' maximum likelihood estimate).  The families
#' with an unknown dispersion, \code{\link[stats]{gaussian}()},
#' \code{\link[stats]{Gamma}()} and \code{\link[stats]{quasipoisson}()} use
#' the fully Bayes versions (GitHub issues #15 and #106) by default.
#'
#' For the overdispersion families the fully Bayes version uses the 
#' prior \eqn{p(\phi) \propto 1/\phi} with the g-prior
#' \eqn{\beta | g, \phi \sim N(0, g \phi I^{-1})}; the integral over
#' \eqn{\phi} is in closed form (exact for the Gaussian family, for which the
#' results are those of \code{\link{bas.lm}}, and with an exact correction
#' for the Gamma family; see \code{\link{bas.glm}}), and is usually faster
#' than the empirical Bayes estimate, which requires a one-dimensional
#' optmization for each model.
#'
#' \code{negbin_EB} and \code{negbin_FB} are the negative binomial model.
#' With \code{variance = "NB2"} (or \code{"mu + mu^2/theta"}), the default,
#' it is the model with variance \eqn{\mu + \mu^2/\theta} of
#' \code{MASS::glm.nb}, from a Poisson model with a Gamma random effect with
#' shape \eqn{\theta}, which for fixed \eqn{\theta} is a GLM with dispersion
#' 1.  The empirical Bayes version, \code{negbin_EB}, also available as
#' \code{negbin}, is the default as it is faster: each model is refit by IRLS
#' at each value of \eqn{\theta} visited by a one-dimensional search, about
#' 20 to 30 fits.  The fully Bayes version, \code{negbin_FB}, integrates
#' over \eqn{\theta} with a half-Cauchy(0, 1) prior on the overdispersion
#' \eqn{1/\theta}, which is proper (the likelihood does not vanish as
#' \eqn{\theta \to \infty}, the Poisson model) and has positive density at
#' the Poisson model; the integral over \eqn{\log\theta} is computed by
#' Gauss-Hermite quadrature centred at the posterior mode, with about 35
#' further fits for each model, so that it takes two to three times as long
#' (the error in the log marginal likelihood is about \eqn{10^{-8}} when the
#' data are clearly over-dispersed and \eqn{10^{-3}} or less when they are
#' close to Poisson, for which the posterior of \eqn{\log\theta} is
#' skewed).  The
#' coefficients, standard errors and \eqn{\theta} reported for each model are
#' at the posterior mode of \eqn{\theta}, and the marginal likelihood and
#' shrinkage are averaged over \eqn{\theta}.  For a known \eqn{\theta} use
#' \code{MASS::negative.binomial(theta)} as the family.
#'
#' With \code{variance = "NB1"} (or \code{"phi * mu"}) it is the negative
#' binomial model with variance \eqn{\phi\mu}, \eqn{\phi > 1}, from a Poisson
#' model with a Gamma random effect with scale proportional to the mean.
#' This is not a GLM, as the shape \eqn{\mu/(\phi - 1)} depends on the mean,
#' and is approximated by the quasi-Poisson family, which has the same mean
#' and variance and so the same extended quasi-likelihood:
#' \code{negbin_EB(variance = "NB1")} is \code{quasipoisson_EB()} and
#' \code{negbin_FB(variance = "NB1")} is \code{quasipoisson()}.
#'
#' @param link the link function: \code{"identity"} for
#' \code{gaussian_EB}, \code{"log"} for the others (the only links
#' implemented in \code{bas.glm}).
#' @param variance for the negative binomial, \code{"NB2"} (or
#' \code{"mu + mu^2/theta"}) or \code{"NB1"} (or \code{"phi * mu"}).
#' @return a family object of class \code{"family"}, with the component
#' \code{bas.dispersion}, \code{"EB"} or \code{"FB"}.  For the negative
#' binomial (NB2) the family name is \code{"negbin"}; the \code{bas.glm}
#' object has a component \code{theta} with the value of \eqn{\theta} for
#' each model, and for the other families a component \code{dispersion}.
#' @seealso \code{\link{bas.glm}}
#' @examples
#' data(Pima.tr, package = "MASS")
#' pima.nb <- bas.glm(npreg ~ age + bmi + glu, data = Pima.tr,
#'                    family = negbin(), betaprior = g.prior(nrow(Pima.tr)),
#'                    modelprior = uniform(), method = "BAS")
#' pima.nb$theta
#' pima.fb <- bas.glm(npreg ~ age + bmi + glu, data = Pima.tr,
#'                    family = negbin_FB(), betaprior = g.prior(nrow(Pima.tr)),
#'                    modelprior = uniform(), method = "BAS")
#' cbind(EB = pima.nb$probne0, FB = pima.fb$probne0)
#' @name overdispersion_families
#' @aliases negbin negbin_EB negbin_FB Gamma_EB Gamma_FB gaussian_EB gaussian_FB quasipoisson_EB quasipoisson_FB
#' @family BMA functions
NULL

#' @rdname overdispersion_families
#' @export
negbin_EB <- function(link = "log", variance = c("NB2", "NB1")) {
  .negbin(link, variance, "EB")
}

#' @rdname overdispersion_families
#' @export
negbin <- negbin_EB

#' @rdname overdispersion_families
#' @export
negbin_FB <- function(link = "log", variance = c("NB2", "NB1")) {
  .negbin(link, variance, "FB")
}

#' @rdname overdispersion_families
#' @export
Gamma_EB <- function(link = "log") .dispersion(stats::Gamma(link = link), "EB")

#' @rdname overdispersion_families
#' @export
Gamma_FB <- function(link = "log") .dispersion(stats::Gamma(link = link), "FB")

#' @rdname overdispersion_families
#' @export
gaussian_EB <- function(link = "identity") {
  .dispersion(stats::gaussian(link = link), "EB")
}

#' @rdname overdispersion_families
#' @export
gaussian_FB <- function(link = "identity") {
  .dispersion(stats::gaussian(link = link), "FB")
}

#' @rdname overdispersion_families
#' @export
quasipoisson_EB <- function(link = "log") {
  .dispersion(stats::quasipoisson(link = link), "EB")
}

#' @rdname overdispersion_families
#' @export
quasipoisson_FB <- function(link = "log") {
  .dispersion(stats::quasipoisson(link = link), "FB")
}

.dispersion <- function(family, method) {
  family$bas.dispersion <- method
  family
}

.negbin <- function(link, variance, method) {
  variance <- match.arg(variance[1],
                        c("NB2", "NB1", "mu + mu^2/theta", "phi * mu"))
  variance <- switch(variance, "mu + mu^2/theta" = "NB2", "phi * mu" = "NB1",
                     variance)
  if (!identical(link, "log")) {
    stop("only the log link is implemented for the negative binomial")
  }
  if (variance == "NB1") {
    return(.dispersion(stats::quasipoisson(link = "log"), method))
  }
  .dispersion(.negbin.family(NA_real_), method)
}

# NB2 family object with log link; theta NA if it is estimated or
# integrated over for each model by bas.glm
.negbin.family <- function(theta) {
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
