# Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html
#
#' Coefficients of a Bayesian Model Average object
#'
#' Extract conditional posterior means and standard deviations, marginal
#' posterior means and standard deviations, posterior probabilities, and
#' marginal inclusions probabilities under Bayesian Model Averaging from an
#' object of class 'bas'
#'
#' Calculates posterior means and standard deviations of the regression
#' coefficients under Bayesian Model averaging.  Print returns overall
#' summaries.
#'
#' For \code{bas.lm()}, given each model the coefficients have (or, with a
#' prior on g, are summarized by) a t distribution with \code{df} degrees of
#' freedom, location \code{conditionalmeans} and scale
#' \code{conditionalsd}, whose variance is \code{conditionalsd^2 df/(df -
#' 2)}.  With the g-priors, with s = g/(1 + g) and the shrinkage E[s | Y],
#' this is exact for a fixed g (\code{"g-prior"}; \code{"EB-local"} and
#' \code{"EB-global"}, with the estimate of g): the scale is that of the
#' posterior t with n - 1 degrees of freedom, \eqn{s S V_{jj}/(n - 1)},
#' with \eqn{S = SSY (1 - s R^2)} and V the inverse of X'X (X centred).
#' With a prior on g (\code{"hyper-g"}, \code{"hyper-g-n"}, \code{"JZS"})
#' the posterior is a mixture over g, and the scale is that of the t with
#' its exact variance, \eqn{SSY (E[s] - R^2 E[s^2]) V_{jj}/(n - 3) +
#' Var(s) \hat\beta_j^2}, where \eqn{E[s^2 | Y]} is obtained by
#' numerical integration over g (for the Laplace approximations
#' \code{"ZS-null"} and \code{"hyper-g-laplace"} it is that of
#' \code{"JZS"} and \code{"hyper-g"}; for \code{"ZS-full"} Var(s) is
#' taken to be 0).  With \code{"BIC"} and \code{"AIC"} the scale is the
#' standard error of the MLE, with n - p degrees of freedom.  With the ridge
#' priors (\code{\link{ridge_fixed}}) the means and scales are those
#' computed in \code{bas.lm()}.  \code{postsd} is the standard deviation of
#' the mixture over models of these distributions.  Before BAS 2.2.0 the
#' scales with the g-priors were the standard errors of the MLE times the
#' square root of the shrinkage, and \code{postsd} took them as standard
#' deviations.  For \code{bas.glm()} the summaries are, as before, from
#' the MLE and its standard error, with the shrinkage.
#'
#' @aliases coef.bas coef coefficients coefficients.bas print.coef.bas
#' @param object object of class 'bas' created by BAS
#' @param x object of class 'coef.bas' to print
#' @param n.models Number of top models to report in the printed summary, for
#' coef the default is to use all models.  To extract summaries for the Highest
#' Probability Model, use n.models=1 or estimator="HPM".
#' @param estimator return summaries for a selected model, rather than using
#' BMA.  Options are 'HPM' (highest posterior probability model), 'MPM' (median
#' probability model), 'BPM' (best predictive model, whose fitted values are
#' closest to the BMA fitted values for the data used in fitting), and 'BMA'.
#' The MPM and BPM are refit with \code{\link{extract_model}}, as they may
#' not have been sampled.
#' @param digits number of significant digits to print
#' @param ... other optional arguments
#' @return \code{coefficients} returns an object of class coef.bas with the
#' following:
#'  \item{conditionalmeans}{a matrix with conditional posterior means
#' for each model}
#'  \item{conditionalsd}{the scales of the t distributions of the
#' coefficients given each model (\code{bas.lm()}; see Details), or their
#' standard deviations (\code{bas.glm()})}
#'  \item{postmean}{marginal posterior means of each regression coefficient
#' using BMA}
#'  \item{postsd}{marginal posterior standard deviations using BMA}
#'  \item{postne0}{vector of posterior inclusion probabilities, marginal
#' probability that a coefficient is non-zero}
#' @note With highly correlated variables, marginal summaries may not be
#' representative of the joint distribution. Use \code{\link{plot.coef.bas}} to
#' view distributions.  The value reported for the intercept is
#' under the centered parameterization.  Under the  Gaussian error
#' model it will be centered at the sample mean of Y.
#' @author Merlise Clyde \email{clyde@@duke.edu}
#' @seealso \code{\link{bas}}, \code{\link{confint.coef.bas}}
#' @references Liang, F., Paulo, R., Molina, G., Clyde, M. and Berger, J.O.
#' (2005) Mixtures of g-priors for Bayesian Variable Selection.  Journal of the
#' American Statistical Association.  103:410-423.  \cr
#' \doi{10.1198/016214507000001337}
#' @keywords regression
#' @examples
#'
#' data("Hald")
#' hald.gprior =  bas.lm(Y~ ., data=Hald, n.models=2^4, alpha=13,
#'                       prior = "JZS", initprobs="Uniform", update=10)
#' coef.hald.gprior = coefficients(hald.gprior)
#' coef.hald.gprior
#' plot(coef.hald.gprior)
#' confint(coef.hald.gprior)
#'
#' #Estimation under Median Probability Model
#' coef.hald.gprior = coefficients(hald.gprior, estimator="MPM")
#' coef.hald.gprior
#' plot(coef.hald.gprior)
#' plot(confint(coef.hald.gprior))
#'
#'
#' coef.hald.gprior = coefficients(hald.gprior, estimator="HPM")
#' coef.hald.gprior
#' plot(coef.hald.gprior)
#' confint(coef.hald.gprior)
#'
#' # To add estimation under Best Predictive Model
#'
#'
#' @rdname coef
#' @family bas methods
#' @export
coef.bas <- function(object, n.models, estimator = "BMA", ...) {
  if (!(estimator %in% c("BMA", "HPM", "MPM", "BPM"))) {
    stop("Estimator must be one of 'BMA', 'BPM', 'HPM', or 'MPM'.")
  }
  if (estimator == "MPM" | estimator == "BPM") {
    # refit the single model with the same arguments as object, so that
    # this works for bas.glm and when the MPM or BPM was not sampled
    # (GitHub issues #49 and #53)
    object <- .extract_model(object, estimator, env = parent.frame())
  }
  postprobs <- .bma.weights(object)
  if (estimator != "BMA") {
    n.models <- 1
  }
  if (missing(n.models)) {
    # without stored coefficients, the models are fit again: by default the
    # top models with posterior probability 0.999 (at most 10000)
    n.models <- if (is.null(object$mle)) .n.models.refit(object) else
      length(postprobs)
  }

  topm <- order(-postprobs)[1:n.models]
  object <- .with.coef(object, topm)
  postprobs <- postprobs[topm] / sum(postprobs[topm])
  shrinkage <- object$shrinkage[topm]
  conditionalmeans <- list2matrix.bas(object, "mle", which.models = topm)
  conditionalmeans[, -1] <- sweep(conditionalmeans[, -1, drop = F], 1,
    shrinkage,
    FUN = "*"
  )
  postmean <- as.vector(postprobs %*% conditionalmeans)

  # workaround for issue #65
  if (inherits(object, "basglm")) {
     object$prior = object$betaprior$class
  }
  
  conditionalsd <- list2matrix.bas(object, "mle.se", which.models = topm)
  ic <- object$prior %in% c("AIC", "BIC", "IC")
  lm.bas <- !inherits(object, "basglm")
  if (lm.bas && !ic && !.is.ridge(object$prior)) {
    # the g-priors: the exact scales of the t distributions (n - 1 df)
    conditionalsd <- .gprior.scales(object, topm, conditionalsd)
  } else if (!ic && !lm.bas) {
    conditionalsd[, -1] <- sweep(conditionalsd[, -1, drop = F], 1,
      sqrt(shrinkage),
      FUN = "*"
    )
  }
  # the posterior variances given each model: conditionalsd is the scale of
  # a t distribution in bas.lm(), with variance scale^2 df/(df - 2)
  condvar <- conditionalsd^2
  if (lm.bas && !is.null(object$df)) {
    dft <- object$df[topm]
    condvar <- condvar * ifelse(dft > 2, dft / (dft - 2), Inf)
    condvar[conditionalsd == 0] <- 0
  }

  postsd <- sqrt(postprobs %*% condvar +
    postprobs %*% ((sweep(conditionalmeans, 2, postmean, FUN = "-")
    )^2))
  postsd <- as.vector(postsd)
  if (is.null(object$df[topm])) { # nocov start
    df <- rep(object$n, length(postprobs))
    if (object$prior == "BIC" | object$prior == "AIC" | object$prior == "IC") {
      df <- df - object$rank
    } else {
      df <- df - 1
    } 
    # nocov end
  } else {
    df <- object$df[topm]
  }

  out <- list(
    postmean = postmean,
    postsd = postsd,
    probne0 = object$probne0,
    conditionalmeans = conditionalmeans,
    conditionalsd = conditionalsd,
    namesx = object$namesx,
    postprobs = postprobs,
    n.vars = object$n.vars,
    n.models = n.models,
    df = df,
    estimator = estimator
  )
  class(out) <- "coef.bas"
  return(out)
}

#' Print coefficients generated from coef.bas
#' @rdname coef
#' @aliases print.coef.bas
#' @family bas coefs
#' @method print coef.bas
#' @export
print.coef.bas <- function(x,
                           digits = max(3, getOption("digits") - 3), ...) {
  out <- cbind(x$postmean, x$postsd, x$probne0)
  dimnames(out) <- list(x$namesx, c("post mean", "post SD", "post p(B != 0)"))

  cat("\n Marginal Posterior Summaries of Coefficients: \n")
  cat("\n Using ", x$estimator, "\n")
  cat("\n Based on the top ", x$n.models, "models \n")
  print.default(format(out, digits = digits),
    print.gap = 2,
    quote = FALSE, ...
  )
  invisible()
}

# the weights of the models for BMA estimates (coef(), predict()): with the
# Bayes estimators from samples of models (postprob.method = "BFPS" in
# bas.lm() and bas.glm()) postprobs are the probabilities of
# the sampled models, which sum to one less the missing mass, and the BMA
# weights (postprobs.bma) include the prediction for the models not sampled
.bma.weights <- function(object) {
  if (!is.null(object$postprobs.bma)) object$postprobs.bma else object$postprobs
}

# The g-priors in bas.lm(): the scale, for each model, of the t distribution
# (n - 1 degrees of freedom) with the posterior variance of each
# coefficient.  With s = g/(1 + g), S(g) = SSY (1 - s R2) and V = (X'X)^-1
# (X centred), given g the coefficients are t with n - 1 df, location s
# beta-hat and scale^2 s S(g) V_jj/(n - 1), and the intercept has location
# ybar and scale^2 S(g)/(n - 1)/sum(w); so
#   Var(beta_j | Y) = SSY (E[s] - R2 E[s^2]) V_jj / (n - 3) + Var(s) beta-hat_j^2,
#   Var(intercept | Y) = SSY (1 - E[s] R2) / (n - 3) / sum(w),
# exact for a fixed g, where it is the scale of the posterior t (Var(s) = 0),
# and the variance of the mixture over g otherwise (E[s^2] from
# shrinkage_moments_vect()).  V_jj comes from the MLE standard errors and
# the MSE of each model, mle.se^2 / mse.  The scale is sqrt(Var (n - 3)/(n - 1)).
.gprior.scales <- function(object, models, mle.se) {
  nobs <- sum(object$weights > 0)
  if (nobs <= 3) return(mle.se) # nocov: no posterior variance
  s1 <- object$shrinkage[models]
  R2 <- object$R2[models]
  s2 <- .shrinkage.moments(object, models)
  SSY <- .weighted.ssy(object)
  mse <- object$mse[models]
  # V_jj; models that fit the data exactly (mse 0) keep the old scale
  V <- sweep(mle.se^2, 1, mse, FUN = "/")
  exact <- mse > 0
  bhat <- list2matrix.bas(object, "mle", which.models = models)
  var <- sweep(V, 1, SSY * (s1 - R2 * s2) / (nobs - 3), FUN = "*") +
    sweep(bhat^2, 1, s2 - s1^2, FUN = "*")
  var[, 1] <- V[, 1] * SSY * (1 - s1 * R2) / (nobs - 3)
  scale <- sqrt(var * (nobs - 3) / (nobs - 1))
  old <- mle.se
  old[, -1] <- sweep(mle.se[, -1, drop = FALSE], 1, sqrt(s1), FUN = "*")
  scale[!exact, ] <- old[!exact, ]
  scale[mle.se == 0] <- 0   # variables not in the model (or pivoted out)
  scale
}

# E[s^2 | Y] for the shrinkage s = g/(1 + g) of the models with indices
# 'models' of a bas.lm() object under its g-prior (shrinkage_moments_vect()
# in C): E[s]^2 + Var(s | Y), with Var(s | Y) 0 for a fixed g (and for the
# priors without g: AIC, BIC)
.shrinkage.moments <- function(object, models) {
  methods <- c(
    "g-prior" = 0, "hyper-g" = 1, "EB-local" = 2, "ZS-null" = 4,
    "ZS-full" = 5, "hyper-g-laplace" = 6, "EB-global" = 2,
    "hyper-g-n" = 8, "JZS" = 9
  )
  s1 <- object$shrinkage[models]
  if (!(object$prior %in% names(methods))) return(s1^2)
  .C(C_shrinkage_moments_vect,
    nmodels = as.integer(length(models)), pmodel = as.integer(object$rank[models]),
    nobs = as.integer(sum(object$weights > 0)), R2 = as.numeric(object$R2[models]),
    alpha = as.numeric(object$alpha),
    method = as.integer(methods[[object$prior]]), shrinkage = as.numeric(s1),
    shrinkage2 = numeric(length(models))
  )$shrinkage2
}
