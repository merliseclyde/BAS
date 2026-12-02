# Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html
#
#' BAS MCMC diagnostic plot
#'
#' Function to help assess convergence of MCMC sampling for bas objects.
#'
#' BAS calculates posterior model probabilities in two ways when method="MCMC".
#' The first is using the relative Monte Carlo frequencies of sampled models.
#' The second is to renormalize the marginal likelihood times prior
#' probabilities over the sampled models.  If the Markov chain has converged,
#' these two quantities should be the same and fall on a 1-1 line.  If not,
#' running longer may be required.  If the chain has not converged, the Monte
#' Carlo frequencies may have less bias, although may exhibit more
#' variability on repeated runs.
#'
#' @param obj an object created by bas.lm or bas.glm
#' @param type type of diagnostic plot.  If "pip" the marginal inclusion
#' probabilities are used, while if "model", plot posterior model probabilities
#' @param ... additional graphics parameters to be passed to plot
#' @return a plot with of the marginal inclusion probabilities (pip) estimated
#' by MCMC and renormalized marginal likelihoods times prior probabilities or
#' model probabilities.
#' @author Merlise Clyde (\email{clyde@duke.edu})
#' @examples
#'
#' library(MASS)
#' data(UScrime)
#' UScrime[, -2] <- log(UScrime[, -2])
#' crime.ZS <- bas.lm(y ~ .,
#'   data = UScrime,
#'   prior = "JZS",
#'   modelprior = uniform(),
#'   method = "MCMC",
#'   MCMC.iter = 1000
#' ) # short run for the example
#' diagnostics(crime.ZS)
#' @family bas methods
#' @export
diagnostics <- function(obj, type = c("pip", "model"), ...) {
  # the MCMC estimates are available for method = "MCMC" and "AMCMC", and for
  # the default method of bas.glm() (MCMC); previously this checked
  # obj$call$method, which is NULL when the method is not given explicitly
  # and so gave the error "argument is of length zero"
  if (!is.null(obj$probne0.MCMC) && !is.null(obj$postprobs.MCMC)) {
    for (i in 1:length(type)) {
      if (type[i] == "pip") {
        plot(obj$probne0.RN, obj$probne0.MCMC,
          xlab = "pip (renormalized)",
          ylab = "pip (MCMC)", xlim = c(0, 1), ylim = c(0, 1),
          main = "Convergence Plot: Posterior Inclusion Probabilities",
          ...
        )
        abline(0, 1)
      }
      else {
        ax.lim <- range(pretty(c(obj$postprobs.RN, obj$postprobs.MCMC)))
        plot(obj$postprobs.RN, obj$postprobs.MCMC,
          xlab = "p(M | Y) (renormalized)",
          ylab = "p(M | Y) (MCMC)", xlim = ax.lim, ylim = ax.lim,
          main = "Convergence Plot: Posterior Model Probabilities",
          ...
        )
        abline(0, 1)
      }
    }
  }
  else {
    stop(paste("Diagnostic plots are only available using method = 'MCMC'",
               "or 'AMCMC' for sampling. Please rerun."))
  }
}
