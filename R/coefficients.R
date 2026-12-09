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
#' Calculates posterior means and (approximate) standard deviations of the
#' regression coefficients under Bayesian Model averaging using g-priors and
#' mixtures of g-priors.  Print returns overall summaries. For fully Bayesian
#' methods that place a prior on g, the posterior standard deviations do not
#' take into account full uncertainty regarding g. Will be updated in future
#' releases.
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
#'  \item{conditionalsd}{ standard deviations for each model }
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
  if (!(object$prior == "AIC" | object$prior == "BIC" | object$prior == "IC")) {
    conditionalsd[, -1] <- sweep(conditionalsd[, -1, drop = F], 1,
      sqrt(shrinkage),
      FUN = "*"
    )
  }

  postsd <- sqrt(postprobs %*% conditionalsd^2 +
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
# Bayes estimators from samples of models (postprob.method = "Bayes_HT" or
# "BFPS_Basu" in bas.lm() and bas.glm()) postprobs are the probabilities of
# the sampled models, which sum to one less the missing mass, and the BMA
# weights (postprobs.bma) include the prediction for the models not sampled
.bma.weights <- function(object) {
  if (!is.null(object$postprobs.bma)) object$postprobs.bma else object$postprobs
}
