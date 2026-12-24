# Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html
#
normalize.initprobs.lm <- function(initprobs, p) {
  if (length(initprobs) != p) {
    stop(paste(
      "length of initprobs is", length(initprobs),
      "is not same as dimensions of X", p
    ))
  }

  if (initprobs[1] < 1.0 | initprobs[1] > 1.0) initprobs[1] <- 1.0
  # intercept is always included otherwise we get a segmentation
  # fault (relax later)
  prob <- as.numeric(initprobs)
  prob[initprobs < 0.0] = 0.0
  prob[initprobs > 1.0] = 1.0

  #    if (!is.null(lm.obj)) {
  #        pval = summary(lm.obj)$coefficients[,4]
  #        if (any(is.na(pval))) {
  #            print(paste("warning full model is rank deficient."))
  #        }}
  #
  return(prob)
}

normalize.modelprior <- function(modelprior, p) {
  if (modelprior$family == "Bernoulli") {
    if (length(modelprior$hyper.parameters) == 1) {
      modelprior$hyper.parameters <- c(1, rep(modelprior$hyper.parameters, p - 1))
    }
    if (length(modelprior$hyper.parameters) == (p - 1)) {
      modelprior$hyper.parameters <- c(1,
                                       modelprior$hyper.parameters)
    }
    if (length(modelprior$hyper.parameters) != p) {
      stop(" Number of probabilities in Bernoulli family is not equal to the number of variables or 1")
    }
  }
  return(modelprior)
}

normalize.n.models <- function(n.models, p, initprobs, method, bigmem) {

  # should not be reached: bas.lm() and bas.glm() set n.models before calling
  # this function
  if (is.null(n.models)) { # nocov start
    p = max(25, p)
    n.models <- 2^(p - 1)
  } # nocov end
  if (n.models > 2^(p - 1)) n.models <- 2^(p - 1)
  deg <- sum(initprobs >= 1) + sum(initprobs <= 0)
  if (deg > 1 & n.models == 2^(p - 1)) {
    n.models <- 2^(p - deg)
  }

  if (n.models > 2^25 && !bigmem && !(method == "MCMC")) {
    stop(paste0("Number of requested models to sample is ",
               n.models,
               "; rerun with bigmem=TRUE (and consider coefficients=FALSE ",
               "to reduce the memory) or using method='MCMC'"
               ))
  }
  return(n.models)
}


#' Bayesian Adaptive Sampling for Bayesian Model Averaging and Variable Selection in
#' Linear Models
#'
#' Sample without replacement from a posterior distribution on models
#'
#' BAS provides several algorithms to sample from posterior distributions
#' of models for
#' use in Bayesian Model Averaging or Bayesian variable selection. For p less than
#' 20-25, BAS can enumerate all models depending on memory availability.  As BAS saves all
#' models, MLEs, standard errors, log marginal likelihoods, prior and posterior and  probabilities
#' memory requirements grow linearly with M*p where M is the number of models
#' and p is the number of predictors.  For example, enumeration with p=21 with 2,097,152 takes just under
#' 2 Gigabytes on a 64 bit machine to store all summaries that would be needed for model averaging.
#' (A future version will likely include an option to not store all summaries if
#' users do not plan on using  model averaging or model selection on Best Predictive models.)
#' For larger p, BAS samples without replacement using random or deterministic
#' sampling. The Bayesian Adaptive Sampling algorithm of Clyde, Ghosh, Littman
#' (2010) samples models without replacement using the initial sampling
#' probabilities, and will optionally update the sampling probabilities every
#' "update" models using the estimated marginal inclusion probabilities. BAS
#' uses different methods to obtain the \code{initprobs}, which may impact the
#' results in high-dimensional problems. The deterministic sampler provides a
#' list of the top models in order of an approximation of independence using
#' the provided \code{initprobs}.  This may be effective after running the
#' other algorithms to identify high probability models and works well if the
#' correlations of variables are small to modest.
#' We recommend "MCMC" for
#' problems where enumeration is not feasible (memory or time constrained)
#' or even modest p if the number of
#' models sampled is not close to the number of possible models and/or there are significant
#' correlations among the predictors as the bias in estimates of inclusion
#' probabilities from "BAS" or "MCMC+BAS" may be large relative to the reduced
#' variability from using the normalized model probabilities as shown in Clyde and Ghosh, 2012.
#' Diagnostic plots with MCMC can be used to assess convergence.
#' For large problems we recommend thinning with MCMC to reduce memory requirements.
#' The priors on coefficients
#' include Zellner's g-prior, the Hyper-g prior (Liang et al 2008, the
#' Zellner-Siow Cauchy prior, Empirical Bayes (local and global) g-priors.  AIC
#' and BIC are also included, while a range of priors on the model space are available.
#'
#' @section Large p:
#' The samplers keep \eqn{X'X} as two p x p matrices (16 p^2 bytes: 400 MB
#' for p = 5000, 6.4 GB for p = 20000).  With \code{method = "MCMC"},
#' \code{"ASI"} or \code{"AMCMC"}, when these would take more than
#' \code{getOption("BAS.xtx.mb", 512)} MB, \eqn{X'X} is kept lazily: its
#' entries for the variables of a model are computed when needed (O(n) each),
#' and the columns \eqn{X'x_j} of the variables of the models whose
#' conditional inclusion probabilities are computed (ASI, and AMCMC's
#' Rao-Blackwellized burnin) are computed once and kept (8p bytes each).  The
#' results are the same.  \code{prior = "ZS-full"} (which needs the full
#' model when n > p) is then not available.  The other methods always keep
#' the dense matrices.  With many columns, pass the predictors as a matrix
#' column of \code{data} (\code{y ~ X}) rather than \code{y ~ .}: R's
#' \code{terms()} builds a (p + 1) x p matrix for a formula of p terms and
#' may need \code{--max-ppsize}.  For p > n use one of the truncated model
#' priors (\code{tr.poisson}, \code{tr.beta.binomial},
#' \code{tr.power.prior}).
#'
#' @section Saturated models, perfect fits and p > n:
#' For the mixtures of g-priors (\code{"JZS"}, \code{"hyper-g"} and
#' \code{"hyper-g-n"}), let d be the rank of a model including the intercept.
#' \itemize{
#' \item If \eqn{R^2 < 1} and d < n, the Bayes factor and the posterior mean
#' of the shrinkage factor g/(1 + g) are finite and the posterior distribution
#' is proper for every rank (for the hyper-g priors this needs only
#' alpha > 2).  Liang et al (2008, Section 7) suggest placing zero prior
#' probability on models of rank greater than or equal to n - 3 - alpha
#' (hyper-g) or n - 2 (Zellner-Siow); this is not needed for the Bayes factors
#' or E[g/(1 + g)] to be finite, although moments of g itself, such as E[g],
#' may not exist.
#' \item A saturated model (d = n, possible only when p >= n) fits the data
#' exactly, and its likelihood does not depend on g, so the posterior
#' distribution of g is its prior.  Its Bayes factor (relative to the null
#' model) is 1 and its shrinkage is the prior mean of g/(1 + g): 2/alpha for
#' \code{"hyper-g"}, and obtained by numerical integration for \code{"JZS"}
#' and \code{"hyper-g-n"}.
#' \item A model that fits the data exactly but has residual degrees of
#' freedom (\eqn{R^2 = 1} and d < n) has an infinite Bayes factor, which is how
#' these priors resolve the "information paradox" of Liang et al (2008); for
#' \code{"hyper-g"} and \code{"hyper-g-n"} this holds when alpha <= n - d + 2,
#' so for all such models if 2 < alpha <= 3 (otherwise it is large but finite).
#' In floating point, \eqn{1 - R^2} for an exact fit is rounding error (which
#' grows with the mean of the response relative to its standard deviation and
#' differs between platforms), and \eqn{R^2} is capped at
#' \eqn{1 -} \code{.Machine$double.eps}, so the Bayes factor is very large but
#' depends on the rounding error; such a model dominates the posterior, and
#' \code{bas.lm} gives a warning.
#' }
#' Truncated priors on the model space are therefore not needed for proper
#' posterior distributions when p > n, but they are often desirable: there
#' are \code{choose(p, n - 1)} saturated models, each with Bayes factor 1, and
#' many near-saturated models, which together may have appreciable posterior
#' probability under \code{beta.binomial()} or \code{uniform()} priors and slow
#' down sampling, while they provide no information about which predictors
#' are important.  \code{tr.beta.binomial(1, 1, trunc = n - 2)} (where
#' \code{trunc} counts the predictors, excluding the intercept) gives zero
#' prior probability to the saturated models; a smaller value of \code{trunc},
#' such as the rank restriction of Liang et al (2008), also excludes
#' near-saturated models.
#'
#' @aliases bas bas.lm
#' @param formula linear model formula for the full model with all predictors,
#' Y ~ X.  All code assumes that an intercept will be included in each model
#' and that the X's will be centered.
#' @param data a data frame.  Factors will be converted to numerical vectors based on
#' the using `model.matrix`.
#' @param subset an optional vector specifying a subset of observations to be
#' used in the fitting process.
#' @param weights an optional vector of weights to be used in the fitting
#' process. Should be NULL or a numeric vector. If non-NULL, Bayes estimates
#' are obtained assuming that \eqn{Y_i \sim N(x^T_i\beta, \sigma^2/w_i)}. Weights must be non-negative; observations with zero
#' weight are not used in fitting (so they do not count in the sample size or
#' degrees of freedom), as in \code{lm}, but are kept in the object for fitted
#' values.
#' @param contrasts an optional list. See the contrasts.arg of `model.matrix.default()`.
#' @param na.action a function which indicates what should happen when the data
#' contain NAs. The default is "na.omit".
#' @param n.models number of models to sample either without replacement
#' (method="BAS" or "MCMC+BAS") or initial number of models to sample with replacement (method="MCMC" or "AMCMC"). 
#' If NULL,BAS with method="BAS" will try to enumerate/sample
#' the min(2^p, 2^16). If 'n.models' > 2^25, the user should use 'bigmem = TRUE' to sample/enumerate
#' 'n.models'.  With method="MCMC" or "AMCMC", 'n.models' controls the initial number of models with 
#' the default for n.models = min(2000, 2^p), and is increased as needed to store the unique models sampled.
#' With method="MCMC+BAS", 'n.models' is the total number of models of the two
#' stages, or with 'keep.first.stage = FALSE' the number of models of the BAS stage.
#' With 'n.models = 1' the single model ('bestmodel' if given) is fit with method="BAS",
#' as repeated MCMC sampling at one model adds no information.
#' Sampling will stop once burnin.iterations + MCMC.iterations are exceeded.
#' On exit 'n.models' is the number of unique models that have
#' been sampled.  For sampling with replacement (MCMC or AMCMC) the counts for 
#' the number of times a models is sampled is stored in the output as "freq".
#' @param prior prior distribution for regression coefficients.  Choices
#' include
#' \itemize{
#' \item "AIC"
#' \item "BIC"
#' \item "g-prior", Zellner's g prior where `g` is specified using the argument `alpha`
#' \item "JZS" (the default) Jeffreys-Zellner-Siow prior which uses the Jeffreys
#' prior on sigma and the Zellner-Siow Cauchy prior on the coefficients.
#' The optional parameter `alpha` can be used to control
#' the squared scale of the prior, where the default is alpha=1. Setting
#' `alpha` is equal to rscale^2 in the BayesFactor package of Morey.
#' The marginal likelihood and the posterior mean of the shrinkage factor
#' g/(1 + g) are obtained by numerical integration over log(g).
#' \item  "ZS-null" `r lifecycle::badge("deprecated")` a Laplace approximation to the 'JZS' prior
#' for integration of g, with alpha = 1 only.  Use 'JZS' instead,
#' which agrees with the BayesFactor package; "ZS-null" was the default
#' prior before BAS 2.2.0.
#' \item "ZS-full" (to be deprecated)
#' \item "hyper-g", a mixture of g-priors where the prior on
#' g/(1+g) is a Beta(1, alpha/2 - 1) as in Liang et al (2008).  The
#' marginal likelihoods and the posterior mean of the shrinkage factor
#' g/(1 + g) use the Gauss hypergeometric function 2F1 (from the Cephes
#' library), with numerical integration over log(g) when 2F1 overflows
#' (large n and R2).  Default choice of alpha is 3.
#' \item "hyper-g-laplace" `r lifecycle::badge("deprecated")` Same as "hyper-g" but using a Laplace
#' approximation to integrate over the prior on g.  Use "hyper-g" instead.
#' \item "hyper-g-n", a mixture of g-priors where
#' u = g/n and u/(1 + u) ~ Beta(1, alpha/2 - 1) to provide consistency
#' when the null model is true.  The marginal likelihood and the posterior
#' mean of g/(1 + g) are obtained by numerical integration over log(g).
#' \item "EB-local", use the MLE of g from the marginal likelihood
#' within each model
#' \item "EB-global" uses an EM algorithm to find a common or
#' global estimate of g, averaged over all models.  When it is not possible to
#' enumerate all models, the EM algorithm uses only the
#' models sampled under EB-local.
#' \item "ridge-fixed", independent normal priors on the coefficients,
#' \eqn{\beta_\gamma | \sigma^2 \sim N(0, \sigma^2 g I)}, with g = alpha
#' (default 1).  Equivalent to \code{\link{ridge_fixed}(g = alpha)}, which
#' also sets whether the predictors are standardized (\code{scaled.X}, TRUE
#' with the string).
#' \item "ridge-half-cauchy", the same with a half-Cauchy prior on g with
#' scale alpha (default 1), integrated numerically over log(g); see
#' \code{\link{ridge_half_cauchy}}.
#' \item "ridge-hyper-g", the same with the hyper-g prior on g, p(g) =
#' ((alpha - 2)/2) (1 + g)^(-alpha/2), alpha > 2 (default 3); see
#' \code{\link{ridge_hyper_g}}.
#' }
#' With the ridge priors the coefficients (\code{mle}, \code{mle.se}) are
#' the posterior means and standard deviations given each model, on the scale
#' of the original predictors, and \code{shrinkage} is 1.  \code{prior} can
#' also be one of the objects \code{ridge_fixed()},
#' \code{ridge_half_cauchy()} or \code{ridge_hyper_g()}.
#' @param alpha optional hyperparameter in g-prior or hyper g-prior.  For
#' Zellner's g-prior, alpha = g, for the Liang et al hyper-g or hyper-g-n
#' method, recommended choice is alpha are between (2 < alpha < 4), with alpha
#' = 3 the default; 2 < alpha <= 3 resolves the information paradox for all
#' models with residual degrees of freedom (see the section below).  For the Zellner-Siow prior alpha = 1 by default, but can be used
#' to modify the rate parameter in the gamma prior on g,  
#' \deqn{1/g \sim G(1/2, n*\alpha/2)} so that
#' \deqn{\beta \sim C(0, \sigma^2 \alpha (X'X/n)^{-1})}.
#' If alpha = NULL, then the following defaults are used currently:
#' \itemize{
#' \item  "g-prior" = n,
#' \item "hyper-g" = 3,
#' \item "EB-local" = 2,
#' \item "BIC" = n,
#' \item "ZS-null" = 1,
#' \item "ZS-full" = n,
#' \item "hyper-g-laplace" = 3,
#' \item "AIC" = 0,
#' \item "EB-global" = 2,
#' \item "hyper-g-n" = 3,
#' \item "JZS" = 1,
#' \item "ridge-fixed" = 1,
#' \item "ridge-half-cauchy" = 1,
#' \item "ridge-hyper-g" = 3,
#' }
#' Note that Porwal & Raftery (2022) recommend alpha = sqrt(n) for the g-prior
#' based on extensive range of simulations and examples for comparing BMA.
#' @param modelprior A function for a family of prior distribution on the models.  Choices
#' include \code{\link{uniform}} \code{\link{Bernoulli}} or
#' \code{\link{beta.binomial}}, \code{\link{tr.beta.binomial}},
#' (with truncation) \code{\link{tr.poisson}} (a truncated Poisson), and
#' \code{\link{tr.power.prior}} (a truncated power family),
#'  with the default being a
#' \code{beta.binomial(1,1)}.  Truncated versions are useful for p > n.
#' @param initprobs Vector of length p or a character string specifying which
#' method is used to create the vector. This is used to order variables for
#' sampling all methods for potentially more efficient storage while sampling
#' and provides the initial inclusion probabilities used for sampling without
#' replacement with method="BAS".  Options for the character string giving the
#' method are: "Uniform" or "uniform" where each predictor variable is equally
#' likely to be sampled (equivalent to random sampling without replacement);
#' "eplogp" uses the \code{\link{eplogprob}} function to approximate the Bayes
#' factor from p-values from the full model to find initial marginal inclusion
#' probabilities; "marg-eplogp" uses\code{\link{eplogprob.marg}} function to
#' approximate the Bayes factor from p-values from the full model each simple
#' linear regression.  To run a Markov Chain to provide initial estimates of
#' marginal inclusion probabilities for "BAS", use method="MCMC+BAS" below.
#' While the initprobs are not used in sampling for method="MCMC", this
#' determines the order of the variables in the lookup table and affects memory
#' allocation in large problems where enumeration is not feasible.  For
#' variables that should always be included set the corresponding initprobs to
#' 1, to override the `modelprior` or use `include.always` to force these variables
#' to always be included in the model.
#' @param include.always A formula with terms that should always be included
#' in the model with probability one.  By default this is `~ 1` meaning that the
#' intercept is always included.  This will also override any of the values in `initprobs`
#' above by setting them to 1.  With \code{force.heredity = TRUE}, the terms that these
#' terms require (the main effects and lower order interactions in an interaction)
#' are always included too.
#' @param method A character variable indicating which sampling method to use:
#' \itemize{
#' \item  "deterministic" uses the "top k" algorithm described in Ghosh and Clyde (2011)
#' to sample models in order of approximate probability under conditional independence
#' using the "initprobs".  This is the most efficient algorithm for enumeration.
#' \item  "BAS" uses Bayesian Adaptive Sampling (without replacement) using the
#' sampling probabilities given in initprobs under a model of conditional independence.
#' These can be updated based on estimates of the marginal inclusion probabilities.
#' \item  "MCMC" samples with
#' replacement via a MCMC algorithm that combines the birth/death random walk
#' in Hoeting et al (1997) of MC3 with a random swap move to interchange a
#' variable in the model with one currently excluded as described in Clyde,
#' Ghosh and Littman (2010).
#' \item  "MCMC+BAS" runs an initial MCMC to
#' calculate marginal inclusion probabilities and then samples without
#' replacement as in BAS.  For BAS, the sampling probabilities can be updated
#' as more models are sampled. (see update below).
#' \item  "AMCMC" an adaptive Metropolis-Hastings sampler whose proposal
#' is a dependent Bernoulli distribution: a product of conditional inclusion
#' probabilities, each the ridge regression of an indicator on those before
#' it, from the mean and covariance of the indicators of the models visited
#' so far (updated by rank-one updates of their Cholesky factor).  It starts
#' as a product of independent Bernoulli proposals and learns the
#' dependence as it runs.  The proposal is coupled with the current model:
#' with \code{amcmc.control$zeta = 1} (the default) each indicator is
#' changed with the largest probability that keeps its conditional
#' distribution, the dependent analogue of the informed proposal of Griffin
#' et al. (2021), and with probability \code{amcmc.control$eps} a model is
#' drawn from the proposal independently of the current one.  With
#' `importance.sampling = TRUE` the adaptation stops after the burnin and
#' training iterations and the \code{MCMC.iterations} models are drawn
#' independently from the proposal (importance sampling), with the
#' estimators of \code{postprob.method}.
#' \item "ASI" the adaptively scaled individual adaptation sampler of Griffin,
#' Latuszynski and Steel (2021), following their Matlab code: each of several
#' chains, which start from models drawn with the prior inclusion
#' probability, proposes to add or drop each variable independently, with
#' probabilities from the current estimates of the marginal inclusion
#' probabilities, scaled by a factor that is adapted to a target acceptance
#' rate; the chains share the estimates and the scale (see
#' \code{asi.control}).  In the burnin the estimates are the averages of the
#' Rao-Blackwellized conditional probabilities of each variable given the
#' others in the current models (computed for all variables with rank-one
#' updates), and after it of the indicators.  The estimates of the inclusion
#' probabilities are the frequencies after the burnin (or renormalized, with
#' \code{postprob.method = "normalize.ML"}).  \code{burnin.iterations} and
#' \code{MCMC.iterations} are totals over the chains.
#' With \code{force.heredity = TRUE} the models that break heredity have
#' prior probability 0, so that ASI's proposals of them are rejected (its
#' moves flip columns independently), the chains' initial models drawn from
#' the prior inclusion probability are reduced to their largest submodels
#' that satisfy heredity, and the Rao-Blackwellized conditional of a column whose flip
#' alone breaks heredity is 0 or 1.
#' \item "PARNI" the pointwise adaptive random neighbourhood informed sampler
#' of Liang, Livingstone and Griffin (2022), following their R code (without
#' tempering): each of several chains, which start as ASI's, draws a
#' neighbourhood of variables, each with probability
#' \eqn{\min\{1, \hat\pi_j/(1-\hat\pi_j)\}} if excluded and
#' \eqn{\min\{1, (1-\hat\pi_j)/\hat\pi_j\}} if included, visits them in a
#' random order, and flips each with a locally balanced (informed)
#' probability from the posterior of the model with it flipped, with a
#' weight \eqn{\omega} adapted to the jumping distance; the proposal is
#' accepted with the ratio of the normalizing constants of these choices
#' on the forward and reverse paths.  An iteration costs one marginal
#' likelihood for each variable of the neighbourhood (\code{n.evals}
#' counts them).  The estimates \eqn{\hat\pi_j} average the
#' Rao-Blackwellized conditionals of the chains' models in the burnin and are
#' then fixed (see \code{parni.control}); the estimates of the inclusion
#' probabilities are the frequencies after the burnin.  \code{burnin.iterations}
#' and \code{MCMC.iterations} are totals over the chains.  With
#' \code{force.heredity = TRUE} a flip to a model that breaks heredity has
#' probability 0, and the chains start as ASI's.
#' \item "TGS" weighted tempered Gibbs sampling (wTGS) of Zanella and Roberts
#' (2019, Section 4.3): at each iteration, with \eqn{c_j} the conditional
#' probability that variable \eqn{j} is in the model given the others, a
#' variable is chosen with probability proportional to
#' \eqn{(c_j + k/p)/p(\gamma_j \mid \gamma_{-j}, Y)} (the denominator the
#' conditional probability of its current value) and flipped, and the model
#' is given the weight \eqn{1/Z}, \eqn{Z} the sum of these over the
#' variables.  Every iteration moves; an iteration costs the conditionals of
#' all the variables (as ASI's Rao-Blackwellization).  The estimates of the
#' inclusion probabilities, \code{probne0}, are the weighted averages of
#' the conditionals (Rao-Blackwellized; \code{probne0.RB}), and
#' \code{probne0.MCMC} the weighted frequencies; \code{freq} holds the
#' weights of the models (summing to the number of iterations counted), so
#' that \code{postprob.method = "MC.freq"} gives the weighted frequencies of
#' the models.  When one value of \eqn{\gamma_j} gives a model of prior
#' probability 0 (a truncated model prior, or with \code{force.heredity} a
#' flip that breaks heredity) variable \eqn{j} is not flipped, and its
#' conditional probability is 0 or 1.  With \code{force.heredity} the
#' starting models are reduced to their largest submodels that satisfy it;
#' not with factors under heredity (their columns enter the model together,
#' which one flip at a time cannot do).  See \code{tgs.control}.  Not with
#' the ridge priors with a prior on \eqn{g}; an error if the chain reaches a model
#' whose \eqn{X'X} is singular (collinear columns, or with \eqn{p \ge n} a
#' model prior not truncated below the rank of \eqn{X}).
#' }
#' @param update number of iterations between potential updates of the sampling
#' probabilities for method "BAS" or "MCMC+BAS". If NULL do not update, otherwise the
#' algorithm will update using the marginal inclusion probabilities as they
#' change while sampling takes place.  For large model spaces, updating is
#' recommended. If the model space will be enumerated, leave at the default.
#' @param bestmodel `r lifecycle::badge("deprecated")` Use
#' \code{initial_model} instead; \code{bestmodel} is the old name of that
#' argument.
#' @param initial_model optional binary (0/1) vector giving the model used to
#' start sampling, with one entry for each column of the design matrix (the
#' intercept first, in the order of \code{object$namesx}).  If NULL, sampling
#' starts with the null model (the intercept and any variables in
#' \code{include.always}); variables in \code{include.always} are always added.
#' With \code{method = "BAS"} the initial model is the first model sampled, so with
#' \code{n.models = 1} \code{method = "BAS"} fits just that model. With the MCMC methods it is the
#' starting state of the Markov chain, e.g. to restart sampling at the highest
#' probability model from an earlier run.  With \code{n.models = 1} the MCMC
#' methods fit just the initial model using \code{method = "BAS"}).  It is never
#' used with \code{method = "deterministic"}, which enumerates models in order of
#' their probability under \code{initprobs}: the first model includes the
#' variables with \code{initprobs} greater than 0.5, and a warning is given if
#' \code{initial_model} is supplied.  With \code{force.heredity = TRUE} an
#' initial model that violates the heredity constraints is replaced by the null
#' model.  See \code{\link{extract_model}} to fit a single model such as the
#' median probability model.
#' @param prob.local A future option to allow sampling of models "near" the
#' median probability model.  Not used at this time.
#' @param prob.rw For "MCMC", "MCMC+BAS" (and "AMCMC" with
#' \code{amcmc.control$burnin = "add-delete-swap"}), probability of using the
#' random-walk Metropolis proposal; otherwise use a random "flip" move
#' to propose swap a variable that is excluded with a variable in the model.
#' @param burnin.iterations Number of burnin iterations for the MCMC sampler; the
#' default is p*25 if not set by the user.  The burnin is not counted in the
#' frequencies of the models; the models visited are kept, and are used with
#' \code{postprob.method = "normalize.ML"} (for "AMCMC" and "MCMC+BAS", with
#' \code{keep.first.stage = TRUE}).  For "AMCMC" and "MCMC+BAS" the burnin comes
#' before the \code{train.iterations} and is not used to estimate the
#' proposal.  For "ASI" it is the burnin of Griffin et al. (2021), in which
#' the proposal is adapted with the Rao-Blackwellized conditional
#' probabilities; it is the total over the chains.
#' @param train.iterations For "MCMC+BAS", the number of iterations of the
#' MCMC stage after the burnin, which estimate the inclusion probabilities
#' (and for \code{tree.prob = "dependent"} the covariance of the indicators)
#' from which the BAS stage samples; the default is \code{n.models}, and 0
#' (with the independent tree) skips the MCMC stage.  For "AMCMC", the number
#' of adaptive iterations after the burnin and before the
#' \code{MCMC.iterations}, not counted in the frequencies (with importance
#' sampling, the last that adapt the proposal); the default is p*25.  Ignored with the other methods.  With
#' \code{postprob.method = "BFPS"} in benchmarks with p from 10 to 20 the error of
#' the inclusion probabilities fell by a factor of 3 to 10 from
#' \code{n.models / 2} to \code{2 * n.models} training iterations, with
#' little gain beyond; for small \code{n.models} the dependent tree needs of
#' the order of \code{2 * p^2} to estimate the covariance.
#' @param MCMC.iterations Number of iterations for the MCMC sampler; the
#' default is p*1000 if not set by the user.  With
#' \code{MCMC.iterations = 0} the probabilities are from the marginal
#' likelihoods of the models visited, as with
#' \code{postprob.method = "normalize.ML"}.
#' @param lambda the degrees of freedom of the inverse-Wishart prior of the
#' covariance of the indicators, for "AMCMC" and for "MCMC+BAS" with
#' \code{tree.prob = "dependent"}; the prior scale is
#' \eqn{(\lambda - n - 1)/4} times the identity, worth
#' \eqn{\lambda - n - 1} observations of a Bernoulli(1/2), with \eqn{n} the
#' number of variables sampled, so that \code{lambda} must be greater than
#' \eqn{n + 1}.  The prior shrinks the regressions of the proposal toward
#' independence (ridge regressions with ridge \eqn{(\lambda - n - 1)/4}).
#' The default is \eqn{65 n + 1} for "AMCMC" (a prior weight of
#' \eqn{64 n} observations: a weak prior lets a dependence learned from the
#' first models visited reinforce itself), or with \code{amcmc.control$active}
#' a prior weight of 64 times the size of the active set (the ridge
#' \eqn{16 \min(active, n)}: in proportion to the number of variables that
#' are dependent, not to \eqn{n}), and \eqn{n + 2} for "MCMC+BAS".
#' @param delta truncation parameter to prevent sampling probabilities to
#' degenerate to 0 or 1 prior to enumeration for sampling without replacement.
#' With "AMCMC" the conditional inclusion probabilities of the proposal are
#' kept between \code{delta} and \code{1 - delta}; its default there is
#' \code{min(0.025, 1/p)}, as with \code{delta} = 0.025 the coupled proposal
#' adds about \code{0.025 p} variables that are not in the posterior to each
#' proposal (12 for p = 500), and almost every proposal is rejected.
#' @param thin For "MCMC" or "MCMC+BAS", thin the MCMC chain every "thin" iterations; default is no
#' thinning.  For large p, thinning can be used to significantly reduce memory
#' requirements as models and associated summaries are saved only every thin iterations.  For thin = p, the  model and associated output are recorded every p iterations,
#' similar to the Gibbs sampler in SSVS.
#' @param renormalize `r lifecycle::badge("deprecated")` Use
#' \code{postprob.method}: \code{renormalize = TRUE} is
#' \code{postprob.method = "normalize.ML"} and \code{FALSE} is
#' \code{"MC.freq"}, the default for the MCMC samplers.
#' @param importance.sampling with \code{method = "AMCMC"}, sample the second
#' stage from the adaptive proposal with replacement, every draw kept
#' (importance sampling), rather than with the independent
#' Metropolis-Hastings algorithm; implied by the \code{postprob.method}s
#' that use \eqn{q}.  Only implemented for \code{method = "AMCMC"}; for
#' other methods it is ignored with a warning.
#' @param postprob.method the estimator of the posterior probabilities of
#' models, the marginal inclusion probabilities and the BMA quantities from
#' the models sampled, with \eqn{m_i = p(Y | M_i) p(M_i)}, \eqn{S} the
#' distinct models sampled, \eqn{q_i} the probability of drawing \eqn{M_i}
#' in the second stage and \eqn{C = \sum m_i} over all models:
#' \describe{
#' \item{"MC.freq"}{the frequencies of the models in the Markov chain after
#' the burnin: "MCMC", "ASI" and "AMCMC" without importance sampling (the
#' default for these)}
#' \item{"normalize.ML"}{the marginal likelihoods times the prior
#' probabilities of the models sampled, renormalized (Clyde and Ghosh,
#' 2012); the only estimator for "BAS" and "deterministic", and the default
#' for "MCMC+BAS"; also "MCMC", "ASI" and "AMCMC" without importance
#' sampling.  Compare with "MC.freq" with \code{\link{diagnostics}}}
#' \item{"HT"}{"AMCMC" with importance sampling (the default with
#' \code{importance.sampling = TRUE}): the Horvitz-Thompson ratio estimators,
#' with \eqn{T} draws with replacement and weights \eqn{m_i/\pi_i},
#' \eqn{\pi_i = 1 - (1 - q_i)^T}}
#' \item{"HH"}{"AMCMC" with importance sampling: Hansen-Hurwitz
#' (self-normalized importance sampling), with weights \eqn{n_i m_i / q_i}}
#' \item{"BFPS"}{"AMCMC" with importance sampling, or "MCMC+BAS": Bayesian
#' finite population sampling, the posterior mean under a super-population
#' model for the \eqn{m} of all models given those sampled (see
#' \code{bfps.model}): the probability of a sampled model is
#' \eqn{m_i / \hat{C}}, so that they sum to one less the estimated
#' probability of the models not sampled (\code{missing.mass});
#' marginal inclusion probabilities from the model stratified by
#' \eqn{\gamma_j}; and BMA weights (\code{postprobs.bma}) from the
#' prediction of \eqn{m_i h_i}.  For "MCMC+BAS", \eqn{q} is the probability
#' of the model under the tree at the end of the BAS stage: the product of
#' its independent Bernoulli sampling probabilities, or with
#' \code{force.heredity} the product over the variables of their
#' probabilities given the constraints (0 without a parent, 1 with a level of
#' the same factor), whose marginals are estimated by simulation (or of the
#' dependent tree, see \code{tree.prob}).  The design-based "HT" is not
#' available for "MCMC+BAS", as the inclusion probabilities are not known for
#' sampling without replacement from the tree; its form is BFPS with
#' \code{bfps.model = list(variance = "GS", size = "pi")}}
#' }
#' The estimators with \eqn{q} ("HT", "HH" and "BFPS") use the models drawn
#' from \eqn{q} in the second stage only (see \code{keep.first.stage}).
#' @param bfps.model with \code{postprob.method = "BFPS"}, the
#' super-population model, a list with \code{variance} and \code{size}: for
#' every model, \eqn{m_i = x_i \beta + x_i \epsilon_i} with
#' \eqn{\epsilon_i \sim N(0, \sigma^2 / v_i)} and a flat prior on
#' \eqn{\beta}, so that \eqn{\hat{C} = \sum_S m_i + X \hat\beta}, with
#' \eqn{\hat\beta = \sum_S v_i (m_i / x_i) / \sum_S v_i} and \eqn{X} the
#' total of \eqn{x} over the models not sampled.
#' \describe{
#' \item{size = "q"}{(default) \eqn{x_i = q_i}, with
#' \eqn{X = 1 - \sum_S q_i}}
#' \item{size = "pi"}{\eqn{x_i = 1 - \exp(-\tau q_i)}, Rosen's (1997)
#' approximation to the inclusion probabilities of sampling without
#' replacement (and, with \eqn{\tau = T}, those of \eqn{T} draws with
#' replacement), with \eqn{\tau} such that the total of \eqn{x} over the
#' models, \eqn{\sum_S x_i + \tau (1 - \sum_S q_i)}, is the number of models
#' sampled}
#' \item{variance = "Basu"}{(default) \eqn{v_i = 1} (Basu, 1971)}
#' \item{variance = "GS"}{\eqn{v_i = 1 - x_i} (Ghosh and Sinha, 1990)}
#' }
#' With \code{list(variance = "GS", size = "pi")}, \eqn{\hat{C} = \sum_S
#' m_i / x_i}, the Horvitz-Thompson form with \eqn{x} for the inclusion
#' probabilities, and the BMA weights are proportional to \eqn{m_i / x_i}.
#' With \code{size = "q"}, "GS" is close to "Basu" unless some \eqn{q_i} are
#' large.  Ignored with the other estimators.
#' @param keep.first.stage for the two-stage samplers, "AMCMC" and
#' "MCMC+BAS": keep the models of the first stage (the burnin and the
#' training iterations of the MCMC) for the estimates, or (FALSE) use only
#' the models of the second stage, so that the estimates are those of one
#' sampler.  Always FALSE with the estimators with \eqn{q} ("HT", "HH" and
#' "BFPS"), as the models of the first stage were not
#' drawn from \eqn{q}, which the first stage estimates.  The default (NULL)
#' is TRUE for "MCMC+BAS" with \code{postprob.method = "normalize.ML"} (as
#' before) and FALSE otherwise; TRUE for "AMCMC" with
#' \code{MCMC.iterations = 0}, which has no second stage.  With FALSE, the
#' first stage of "MCMC+BAS" runs all of its iterations, and the BAS stage
#' samples \code{n.models} models from a new tree, so that it may draw the
#' models of the first stage again (with TRUE, \code{n.models} is the total
#' of the two stages, and the BAS stage samples the models not visited by
#' the MCMC stage).  The models of the first stage not visited in the
#' second stage are dropped from the results.  Ignored with the other
#' methods.
#' @param tree.prob the sampling probabilities of the tree of models in the
#' BAS stage of \code{method = "MCMC+BAS"}: "independent" (default), the
#' product of independent Bernoulli probabilities, the marginal inclusion
#' probabilities estimated in the MCMC stage; or "dependent", the
#' conditional probability of each variable given those before it in the
#' tree, from the regressions of each indicator on the indicators before it
#' estimated from the MCMC stage (the proposal of "AMCMC", with
#' \code{lambda} and \code{delta}).  With "dependent", every \code{update}
#' models of the BAS stage the means and covariance of the indicators are
#' re-estimated, pooling with equal weight those of the MCMC stage and those
#' under the renormalized posterior probabilities of the models sampled (the
#' default \code{update} is every n.models / 10 models; use \code{update =
#' n.models + 1} for no updates).  The sampling probabilities \eqn{q} for
#' \code{postprob.method = "BFPS"} are those of the final dependent proposal, with its
#' marginals estimated by simulating from it (with \code{force.heredity},
#' a variable whose parent is missing has probability 0, so that \eqn{q} is
#' a distribution over the models that satisfy the constraints).  Ignored
#' with the other methods.
#' @param asi.control a list of settings for \code{method = "ASI"}, with the
#' defaults of the examples of Griffin et al. (2021): \code{nchains}, the
#' number of chains, which share the adaptation (default 25);
#' \code{tau}, the target acceptance rate of the adaptation of the scale
#' (default 0.25); \code{nu}, the initial expected number of variables
#' changed by a proposal (default 1); \code{adapt}, "always" (default) to
#' adapt throughout, or "burnin" to adapt in the burnin only, after which the
#' proposal is fixed; \code{start}, "prior" (default, as Griffin et al.) for
#' chains that start from models drawn with the prior inclusion probability,
#' or "initial" for chains that all start at \code{initial_model} (the null
#' model by default); and \code{RB}, TRUE to also average the
#' Rao-Blackwellized conditional probabilities after the burnin
#' (\code{probne0.RB}; an extension, not in Griffin et al., that costs the
#' marginal likelihoods of the p neighbouring models whenever a chain moves;
#' default FALSE).  With a prior inclusion probability of 0.5 (the default
#' beta-binomial(1, 1) or uniform priors) and many chains, a chain that
#' starts at a large model can be trapped there: the proposal drops most of
#' its variables at once, and the correction for the reverse move rejects
#' it; "initial" avoids this.  Ignored with the other methods.
#' @param parni.control a list of settings for \code{method = "PARNI"}, with
#' the defaults of the examples of Liang, Livingstone and Griffin (2022):
#' \code{nchains} (default 25); \code{kappa}, the estimates of the
#' inclusion probabilities are kept in [kappa, 1 - kappa] (default 0.001);
#' \code{omega.init} (default 0.5); \code{omega.adapt}, "kw" (default),
#' Kiefer-Wolfowitz on the expected jumping distance (half of the chains,
#' chosen at random each iteration, use a larger and half a smaller
#' \eqn{\omega}; at least two chains), "rm", Robbins-Monro to an acceptance
#' rate, or "fixed"; \code{omega.par}, the exponents of the steps (default
#' \code{c(-1, -0.5)} for "kw", and for "rm" the exponent and the target
#' acceptance rate, \code{c(-0.7, 0.65)}); \code{balance}, the balancing
#' function, "hastings" (default, \eqn{\min(1, r)}) or "barker"
#' (\eqn{r/(1+r)}); \code{RB}, TRUE to also average the Rao-Blackwellized
#' conditionals after the burnin (\code{probne0.RB}; default FALSE); and
#' \code{start}, "prior" (default) or "initial", as for ASI.  Ignored with
#' the other methods.
#' @param tgs.control a list of settings for \code{method = "TGS"}:
#' \code{k}, the weight of the uniform part of the choice of variable,
#' \eqn{\eta_j = c_j + k/p} (default 5, as Zanella and Roberts); \code{nchains},
#' the number of chains, run in turn and pooled (default 1;
#' \code{burnin.iterations} and \code{MCMC.iterations} are totals over the
#' chains); \code{keep.models}, FALSE to store only the chains' initial
#' models (for long runs that need only the inclusion probabilities;
#' default TRUE); and \code{start}, "prior" (default) or "initial", as for
#' ASI.  Ignored with the other methods.
#' @param amcmc.control a list of settings for \code{method = "AMCMC"}:
#' \code{zeta}, in [0, 1], the weight of the antithetic coupling of the
#' proposal with the current model (default 1; smaller values make smaller
#' moves); \code{eps}, the probability of a model drawn from the proposal
#' independently of the current model (default 0.05; 1 is the adaptive
#' independence sampler); \code{forget}, whether to halve the weight of the
#' models visited so far at iterations 16, 32, 64, ..., so that the
#' proposal forgets the start of the chain (default FALSE; with the
#' Rao-Blackwellized burnin it costs accuracy);
#' \code{reorder}, the fraction of the adaptive iterations in which the
#' variables of the proposal are reordered, the most certain first (default
#' 0.1; the adaptation must eventually stop reordering); and \code{RB},
#' whether in the burnin the mean of the proposal averages the
#' Rao-Blackwellized conditional probabilities of inclusion of each variable
#' given the others in the current model, as ASI does, rather than its
#' indicators (default TRUE; it keeps a short run from learning its own
#' early states); \code{RB.all}, TRUE (with \code{RB}) to average them
#' throughout the run
#' rather than in the burnin only, and to return the Rao-Blackwellized
#' estimates of the inclusion probabilities, \code{probne0.RB} (default
#' FALSE; it costs the marginal likelihoods of the neighbours of every new
#' model, about twice the time); and \code{center}, whether the sums of
#' squares of the models visited, from which the dependence of the proposal
#' is learned, are centred at the mean of the proposal (in the burnin the
#' Rao-Blackwellized one) rather than at the running mean of the models
#' (default TRUE); \code{defensive}, with importance sampling, the
#' probability that a model is drawn from a defensive component rather than
#' from the learned dependent proposal (a defensive mixture, which bounds
#' the importance weights of the models that the dependent proposal nearly
#' excludes; default 0; ignored without importance sampling); and
#' \code{defensive.delta}, the defensive component: the learned dependent
#' proposal with its conditional probabilities kept in
#' [\code{defensive.delta}, 1 - \code{defensive.delta}] rather than
#' [\code{delta}, 1 - \code{delta}] (heavier tails, the dependence kept;
#' default 0.1), or with 0 the independent Bernoulli proposal with the same
#' means; and \code{burnin}, the moves of the burnin iterations
#' (\code{burnin.iterations}): \code{"coupled"} (the default), the coupled
#' proposal from the start; \code{"add-delete-swap"}, the moves of
#' \code{method = "MCMC"} (with \code{prob.rw}); \code{"ASI"}, the
#' proposal of ASI (one chain: each indicator is flipped independently,
#' with the scale adapted to an acceptance rate of 0.25); or \code{"PARNI"},
#' the moves of \code{method = "PARNI"} (one chain, Hastings balancing,
#' with the means of the chain's proposal as the estimates of the inclusion
#' probabilities and omega adapted to an acceptance rate of 0.65; an
#' iteration costs a marginal likelihood for each variable of its
#' neighbourhood).  The proposal learns from the models of the burnin
#' whatever its moves, and the training iterations and the rest of the run
#' use the coupled proposal; \code{burnin.fraction}, in (0, 1], the fraction
#' of \code{burnin.iterations} (over the chains) that use the moves of
#' \code{burnin}, the rest of the burnin using each chain's coupled
#' proposal (default 1), so that a short burnin with ASI's or PARNI's moves
#' finds the region of high probability before the coupled proposal learns
#' its dependence; \code{parni.size} (default \code{Inf}), with
#' \code{burnin = "PARNI"}, the largest expected size of PARNI's
#' neighbourhood, and so the number of marginal likelihoods an iteration
#' costs: the probabilities of the neighbourhood are scaled down by a factor
#' that does not depend on the model, which keeps the move reversible; and
#' \code{local}, in [0, 1) (one for each of \code{local.moves}), the probability of a local move in place of the
#' coupled proposal at each iteration after the burnin (not with importance
#' sampling, whose draws are from the frozen proposal), so that the chain
#' still moves where the proposal puts little mass on the current model, and
#' the bias of a proposal that keeps learning from its own draws (a region
#' it favours is visited more, and so favoured more) is corrected by moves
#' that do not depend on it.  The default \code{NULL} is 0.1, and 0 with
#' importance sampling (where they would act in the training only, and made
#' the frozen proposal worse in tests).  Local moves pay off where the
#' posterior is spread over many correlated predictors (near-duplicate
#' spectra, polynomial and interaction terms), where the bias is largest.
#' With PARNI's moves (the default \code{local.moves}), 0.1 and 0.3 were
#' equally efficient on average over the nine tier-2 benchmark cases (p of
#' 41 to 103), about twice the efficiency of 0.3 with ASI's moves, and 0.1
#' lost less where the learned proposal is already good;
#' \code{local.moves}, the local moves: \code{"PARNI"} (the default), PARNI's
#' move as with \code{burnin = "PARNI"} (from the means of the learned
#' proposal, with omega continuing from the burnin's; it costs a marginal
#' likelihood for each variable of its neighbourhood, see
#' \code{parni.size}), \code{"ASI"}, ASI's
#' proposal from the means of the learned proposal (each indicator flipped
#' independently, more often the more uncertain its mean), with its own
#' scale adapted to an acceptance rate of 0.25, or \code{"add-delete-swap"},
#' the moves of \code{method = "MCMC"} (with \code{prob.rw}), which pick a
#' variable uniformly and so cost more where the proposal is already good;
#' or \code{c("PARNI", "ASI")}, both, with \code{local} one probability for
#' each (default 0.05 each; a single value is split equally);
#' \code{chains}, the number of chains
#' (default 2), which run in turn, so that the iterations are totals over
#' the chains, all from \code{initial_model}: in the burnin each chain
#' learns its own proposal, and at its end their moments are pooled, with
#' the spread between the chains, into a proposal that they share (and one
#' table of the models), so that a chain that has learned a poor region can
#' move to where another has been; \code{burnin} may then give the moves of
#' each chain (recycled); and \code{q0}, the mean of each chain's first
#' proposal, the same for every variable, in (0, 1), or \code{NA} for
#' \code{initprobs} (recycled; default \code{NA} with one chain, and with
#' several \code{c(NA, min(1/2, 10/p))}, so that the chains start broad and
#' sparse; chains with the same start learn the same region);
#' \code{batch}, the number of iterations between updates of the learned
#' covariance and its Cholesky factor: the counts of the models visited are
#' buffered and added to the sums of squares at once, and
#' the factor is computed again, so that the proposal, and the conditional
#' probabilities of the current model, stay fixed in between (default
#' \code{NULL}: \code{max(32, n)}, with \code{n} the number of variables
#' sampled; 1 updates the factor by a rank-one update at every iteration, as
#' in earlier versions, which costs several times as much per iteration for
#' 100 variables); \code{batch.growth}, b >= 0: after the first
#' \code{batch} iterations the updates come every \code{max(batch, b t)}
#' iterations at iteration t (and at the powers of 2), so that the cost of
#' computing the factor again, O(n^3), vanishes per iteration as the
#' adaptation settles (default 0: every \code{batch} iterations; not with
#' \code{active}); \code{delta.relative}, r >= 0: with r > 0 the
#' conditional probabilities of the coupled proposal are bounded to
#' [d_j, 1 - d_j], d_j = min(\code{delta}, r min(m_j, 1 - m_j)), with m_j
#' the proposal's mean of variable j, rather than to [\code{delta}, 1 -
#' \code{delta}], so that a variable almost always in (or out of) the model
#' is not flipped with probability \code{delta} in every proposal (default
#' \code{NULL}: 0.5 with \code{active}, else 4, so that the bound is
#' smaller than \code{delta} only for the variables whose mean is below
#' \code{delta}/4; 0 is the bound \code{delta});
#' \code{adapt}, \code{"always"} (the default) to adapt the proposal
#' throughout the run, or \code{"train"} to fix it after the burnin and
#' training iterations, so that the rest of the run is a Metropolis-Hastings
#' chain with a fixed kernel (the coupled proposal last computed; models
#' still in the buffer of a batched update are not added);
#' and \code{chain.tol}, with several chains, the largest
#' difference between the chains in the inclusion probabilities of their
#' proposals at the end of the burnin above which a warning is given
#' (default 1, no warning; the differences are returned as
#' \code{amcmc.chain.diff}); \code{active}, the hybrid proposal for large
#' p: \code{NULL} (the default; every variable dependent) or the largest
#' number of variables in the active set, the variables that are dependent
#' under the proposal.  The burnin uses an independent proposal (no sums of
#' squares are kept); at its end the active set is fixed, the variables
#' whose proposal mean is at least \code{active.tol} (default 0.01), at most
#' \code{active} of them with the largest means, and put first in the order;
#' the covariance is then learned on the active set only, and the other
#' variables keep independent conditional probabilities, their means (as in
#' ASI), so that an iteration costs O(k^2 + p) for an active set of k
#' variables; \code{active.update}, TRUE to choose the active set again at
#' each refactor at a power of 2 (a variable that enters starts with no
#' covariance with the others).  With \code{active}, the defaults of
#' \code{burnin} and \code{q0} are \code{"ASI"} and \code{min(1/2, 10/p)}
#' for every chain: with strongly correlated predictors the coupled burnin
#' from \code{initprobs} can add a whole correlated block at once and stay
#' there; and the local moves (PARNI's or ASI's), like the coupled proposal,
#' flip every variable from its mean, not only those of the active set: use
#' a \code{local} of about 0.3 when many correlated predictors share the
#' posterior mass, and 0 when a few predictors among many matter.  The active set is the hybrid's means of saving time at large p;
#' with p of about 100 the full proposal was the more efficient (1.8 times
#' ASI's efficiency, against 1.0 to 1.5 with \code{active = 25}).  The
#' active set is returned as \code{amcmc.active}, and the proposal means at
#' the end of the burnin as \code{amcmc.active.mean}.  Not with
#' \code{batch = 1} or \code{importance.sampling = TRUE}.  Ignored with
#' the other methods.
#' @param FPS deprecated; use \code{postprob.method} ("none" is
#' \code{"normalize.ML"} and "Bayes_HT" is \code{"BFPS"} for
#' \code{method = "MCMC+BAS"}).
#' @param estimator `r lifecycle::badge("deprecated")` Use
#' \code{postprob.method}: "renormalized" is "normalize.ML"; "BFPS" and
#' "Bayes_Basu" are "BFPS"; and "Bayes_HT" is "BFPS" with
#' \code{bfps.model = list(variance = "GS", size = "pi")}.
#' @param force.heredity Logical variable to include higher order interactions only if
#' the lower order terms they contain are included, with the columns of a term
#' included together (all levels of a factor), and to include the columns of
#' \code{poly(x, degree)} by degree: degree 2 only with degree 1, also in
#' interactions such as \code{poly(x, 2):z} (a multivariate polynomial
#' \code{poly(x, z, degree = 2)} is included as a whole, and a term such as
#' \code{I(x^2)} is a separate term with no constraint).  An interaction
#' \code{x:z} of a variable whose main effect is \code{poly(x, d)} requires
#' its degree-1 column, so that \code{y ~ poly(x, 2) + poly(z, 2) + x:z}
#' (a response surface) has the squares and the product only with the
#' linear terms.  (With a factor \code{g}, R codes \code{g:x} with every level of
#' \code{g} when \code{x} is not a term itself, a column more than the model
#' needs, aliased with the linear term.)  Terms in
#' \code{include.always} are included with the terms they require (with a warning
#' if these were not in \code{include.always}).  Supported with \code{method = "BAS"},
#' \code{"MCMC"}, \code{"MCMC+BAS"}, \code{"AMCMC"}, \code{"ASI"} and
#' \code{"PARNI"}, but not \code{"deterministic"}, where it is ignored with a
#' warning.
#' The MCMC proposals add, drop or swap whole terms (a factor, or one degree of
#' \code{poly()}).  For \code{"AMCMC"} the models that break the constraints
#' have prior probability 0: its coupled proposal orders the columns so that a
#' term comes after the terms it requires, and then draws a term only with
#' them and the columns of a factor together (with the hybrid, \code{active},
#' a term in the active set whose parent is not is drawn freely, and rejected
#' if it breaks the constraints); its local moves of PARNI and ASI flip columns
#' independently and are rejected when they break them, and its add-delete-swap
#' moves move whole terms.  ASI's proposals that break them are rejected
#' (see \code{method}).  Not with \code{importance.sampling = TRUE} for
#' \code{"AMCMC"} (an error).  The number of models allocated is the number that
#' satisfy the constraints and include the terms in \code{include.always}, at most
#' \code{n.models}; it is counted from the same constraints that the samplers use.
#' Without the constraints, \code{k} predictors with all their interactions have
#' \code{2^(2^k - 1)} models; with them there are far fewer (the Dedekind numbers,
#' 7,828,353 for \code{y ~ x1*x2*x3*x4*x5*x6}, rather than \code{2^63}).
#' Default is FALSE.
#' @param pivot Logical variable to allow pivoting of columns when obtaining the
#' OLS estimates of a model so that models that are not full rank can be fit.
#' Defaults to TRUE.
#' Currently coefficients that are not estimable are set to zero.  Use caution with
#' interpreting BMA estimates of parameters.
#' @param tol 1e-7 as
#' @param GROW deprecated: the output vectors are always growable (the
#' samplers with output vectors of fixed size were removed in 2.2.0, after
#' checks that the two gave the same results).
#' @param expand variable to control how much to grow the output vectors
#' if the number of unique models exceeds their current size.
#' The default is 1.25 times, which allows vectors to grow by 25 percent.
#' @param n.models.init Initial size of the output vectors of the MCMC
#' samplers, which grow as needed (see \code{expand}). The
#' default is \code{n.models = 2500}.
#' @param bigmem Logical variable to indicate that there is access to
#' large amounts of memory (physical or virtual) for enumeration
#' with large model spaces, e.g. > 2^25. default; used in determining rank of 
#' X^TX in Cholesky decomposition with pivoting.
#' @param MCMC.cache Memory limit in megabytes (default 100) for keeping the
#' log marginal likelihoods of models that the \code{"MCMC"},
#' \code{"AMCMC"}, \code{"ASI"} and \code{"PARNI"} samplers fit but do not
#' store (proposals that are rejected, or accepted but not kept because of
#' thinning; for AMCMC the neighbours of the current model in its
#' Rao-Blackwellized burnin; for ASI the models one variable away from a
#' chain's model, for its conditional inclusion probabilities; for PARNI the
#' models of the neighbourhood of a move), so that a model proposed again is
#' not refit.  Such a model that is later accepted is
#' refit to obtain its coefficients and standard errors.  The models are kept
#' in a hash table as a bit set with the log marginal likelihood,
#' \code{8 * ceiling(p/64) + 12} bytes in a table that is at most half full,
#' so the default holds about 370,000 models when \code{p = 1000} and 2.6
#' million when \code{p <= 64}; after that, models that are not stored are
#' refit when proposed again.  The sampler also uses the table
#' to find the models that are stored (in addition to the limit), in place
#' of the tree used by \code{method = "BAS"}, which took up to \code{p}
#' nodes of about 56 bytes per model.  The results do not depend on the
#' cache; \code{MCMC.cache = 0} turns it off.
#' @param coefficients Logical (default TRUE): store the MLEs and their
#' standard errors (\code{mle} and \code{mle.se}) of every model.  With
#' \code{FALSE} only the summaries of each model are stored (log marginal
#' likelihood, shrinkage, R2 and MSE, rank and size, prior and posterior
#' probabilities), which reduces the memory for large model spaces by
#' about two thirds (GitHub issue #20); \code{coef()}, \code{predict()},
#' \code{fitted()} and \code{confint()} then compute the coefficients of the
#' models they use, by default the top models with posterior probability
#' 0.999 (at most 10000), unless \code{n.models} or \code{top} is given.
#'
#' @return \code{bas} returns an object of class \code{bas}
#'
#' An object of class \code{bas} is a list containing at least the following
#' components:
#'
#' \item{postprob}{the posterior probabilities of the models selected}
#' \item{priorprobs}{the prior probabilities of the models selected, which
#' underflow to 0 for large p (use \code{logprior})}
#' \item{logprior}{the log of the prior probabilities of the models selected}
#' \item{postprob.method}{the estimator of the probabilities of the models
#' (see the argument)}
#' \item{keep.first.stage}{with "AMCMC" and "MCMC+BAS", whether the models
#' of the first stage are kept (see the argument)}
#' \item{bfps.model}{with \code{postprob.method = "BFPS"}, the
#' super-population model (see the argument)}
#' \item{postprobs.bma}{with \code{postprob.method = "BFPS"}, the weights of the models for BMA (\code{coef}, \code{predict}),
#' which include the prediction for the models not sampled; \code{postprobs}
#' are then the posterior probabilities of the sampled models, which sum to
#' one less \code{missing.mass}}
#' \item{probne0.RB}{with \code{method = "ASI"} and \code{asi.control =
#' list(RB = TRUE)}, or \code{method = "AMCMC"} and \code{amcmc.control =
#' list(RB.all = TRUE)}, the Rao-Blackwellized estimates of the marginal
#' inclusion probabilities, the averages over the iterations counted of the
#' conditional probabilities of each variable given the others}
#' \item{accept, zeta}{with \code{method = "ASI"}, the acceptance rate of the
#' proposals that changed the model, and the final scale of the proposal}
#' \item{ess, n.singular}{with \code{method = "TGS"}, the effective sample
#' size of the weights, \eqn{(\sum w)^2/\sum w^2}, and the number of
#' iterations at a model with a singular \eqn{X'X}}
#' \item{accept, omega, n.evals, esjd}{with \code{method = "PARNI"}, the mean
#' acceptance probability of the proposals that changed the model, the final
#' \eqn{\omega}, the number of marginal likelihoods computed, and the mean
#' after the burnin of the acceptance probability times the number of
#' variables changed}
#' \item{amcmc.chain.diff}{with \code{method = "AMCMC"}, how far apart the
#' chains are at the end of the burnin, when their proposals are pooled: the
#' largest (\code{max}) and the root mean square (\code{rms}) over the
#' variables of the range between the chains of the inclusion probabilities
#' of their proposals (\code{NA} with one chain or no burnin)}
#' \item{amcmc.active}{with \code{method = "AMCMC"} and
#' \code{amcmc.control$active}, the names of the variables in the active set
#' of the hybrid proposal, the most certain first}
#' \item{n.Unique}{with \code{method = "MCMC+BAS"}, the number of models from
#' the MCMC stage (the first \code{n.Unique} models, or with
#' \code{keep.first.stage = FALSE} the number dropped)}
#' \item{tree.prob}{with \code{method = "MCMC+BAS"}, the sampling probabilities
#' of the tree (see the argument)}
#' \item{logC}{the log of the estimate of the normalizing constant, the sum
#' over all models of the marginal likelihood times the prior probability}
#' \item{missing.mass}{the estimated posterior probability of the models not
#' sampled}
#' \item{Pq}{the marginal probabilities of including each variable under the
#' proposal (estimated by the average of its conditional probabilities over
#' the draws for "AMCMC"; the sampling probabilities for "MCMC+BAS")}
#' \item{namesx}{the names of the variables}
#' \item{R2}{R2 values for the
#' models}
#' \item{logmarg}{values of the log of the marginal likelihood for the
#' models.  This is equivalent to the log Bayes Factor for comparing
#' each model to a base model with intercept only.}
#' \item{n.vars}{total number of independent variables in the full
#' model, including the intercept}
#' \item{size}{the number of independent
#' variables in each of the models, includes the intercept}
#'  \item{rank}{the rank of the design matrix; if `pivot = FALSE`, this is the same as size
#'  as no checking of rank is conducted.}
#' \item{which}{a list
#' of lists with one list per model with variables that are included in the
#' model}
#' \item{probne0}{the posterior probability that each variable is
#' non-zero computed using the renormalized marginal likelihoods of sampled
#' models.  This may be biased if the number of sampled models is much smaller
#' than the total number of models. Unbiased estimates may be obtained using
#' method "MCMC".}
#' \item{mle}{list of lists with one list per model giving the
#' MLE (OLS) estimate of each (nonzero) coefficient for each model. NOTE: The
#' intercept is the mean of Y as each column of X has been centered by
#' subtracting its mean; \code{NULL} with \code{coefficients = FALSE}.}
#' \item{mle.se}{list of lists with one list per model
#' giving the MLE (OLS) standard error of each coefficient for each model; \code{NULL} with \code{coefficients = FALSE}.}
#' \item{prior}{the name of the prior that created the BMA object}
#' \item{alpha}{value of hyperparameter in coefficient prior used to create the BMA
#' object. }
#' \item{modelprior}{the prior distribution on models that created the
#' BMA object}
#' \item{Y}{response}
#' \item{X}{matrix of predictors}
#' \item{mean.x}{vector of means for each column of X (used in
#' \code{\link{predict.bas}})}
#' \item{include.always}{indices of variables that are forced into the model}
#'
#' The function \code{\link{summary.bas}}, is used to print a summary of the
#' results. The function \code{\link{plot.bas}} is used to plot posterior
#' distributions for the coefficients and \code{\link{image.bas}} provides an
#' image of the distribution over models.  Posterior summaries of coefficients
#' can be extracted using \code{\link{coefficients.bas}}.  Fitted values and
#' predictions can be obtained using the S3 functions \code{\link{fitted.bas}}
#' and \code{\link{predict.bas}}.  BAS objects may be updated to use a
#' different prior (without rerunning the sampler) using the function
#' \code{\link{update.bas}}. For MCMC sampling \code{\link{diagnostics}} can be used
#' to assess whether the MCMC has run long enough so that the posterior probabilities
#' are stable. For more details see the associated demos and vignette.
#' @author Merlise Clyde (\email{clyde@@duke.edu}) and Michael Littman
#' @seealso \code{\link{summary.bas}}, \code{\link{coefficients.bas}},
#' \code{\link{print.bas}}, \code{\link{predict.bas}}, \code{\link{fitted.bas}}
#' \code{\link{plot.bas}}, \code{\link{image.bas}}, \code{\link{eplogprob}},
#' \code{\link{update.bas}}
#' @references Clyde, M. Ghosh, J. and Littman, M. (2010) Bayesian Adaptive
#' Sampling for Variable Selection and Model Averaging. Journal of
#' Computational Graphics and Statistics.  20:80-101 \cr
#' \doi{10.1198/jcgs.2010.09049}
#'
#' Clyde, M. and Ghosh. J. (2012) Finite population estimators in stochastic search variable selection.
#' Biometrika, 99 (4), 981-988. \doi{10.1093/biomet/ass040}
#'
#' Griffin, J. E., Latuszynski, K. G. and Steel, M. F. J. (2021) In search of
#' lost mixing time: adaptive Markov chain Monte Carlo schemes for Bayesian
#' variable selection with very large p.  Biometrika, 108 (1), 53-69.
#' \doi{10.1093/biomet/asaa055}
#'
#' Liang, X., Livingstone, S. and Griffin, J. (2022) Adaptive random
#' neighbourhood informed Markov chain Monte Carlo for high-dimensional
#' Bayesian variable selection.  Statistics and Computing, 32 (5), 84.
#' \doi{10.1007/s11222-022-10137-8}
#'
#' Clyde, M. and George, E. I. (2004) Model Uncertainty. Statist. Sci., 19,
#' 81-94. \cr \doi{10.1214/088342304000000035}
#'
#' Clyde, M. (1999) Bayesian Model Averaging and Model Search Strategies (with
#' discussion). In Bayesian Statistics 6. J.M. Bernardo, A.P. Dawid, J.O.
#' Berger, and A.F.M. Smith eds. Oxford University Press, pages 157-185.
#'
#' Hoeting, J. A., Madigan, D., Raftery, A. E. and Volinsky, C. T. (1999)
#' Bayesian model averaging: a tutorial (with discussion). Statist. Sci., 14,
#' 382-401. \cr
#' \doi{10.1214/ss/1009212519}
#'
#' Liang, F., Paulo, R., Molina, G., Clyde, M. and Berger, J.O. (2008) Mixtures
#' of g-priors for Bayesian Variable Selection. Journal of the American
#' Statistical Association.  103:410-423.  \cr
#' \doi{10.1198/016214507000001337}
#' 
#' Porwal, A. and Raftery, A. E. (2022) Comparing methods for statistical inference with model uncertainty
#' PNAS 119 (16) e2120737119
#' \doi{10.1073/pnas.2120737119} 
#'
#' Zellner, A. (1986) On assessing prior distributions and Bayesian regression
#' analysis with g-prior distributions. In Bayesian Inference and Decision
#' Techniques: Essays in Honor of Bruno de Finetti, pp. 233-243.
#' North-Holland/Elsevier.
#'
#' Zellner, A. and Siow, A. (1980) Posterior odds ratios for selected
#' regression hypotheses. In Bayesian Statistics: Proceedings of the First
#' International Meeting held in Valencia (Spain), pp. 585-603.
#'
#' Rouder, J. N., Speckman, P. L., Sun, D., Morey, R. D., and Iverson, G.
#' (2009). Bayesian t-tests for accepting and rejecting the null hypothesis.
#' Psychonomic Bulletin & Review, 16, 225-237
#'
#' Rouder, J. N., Morey, R. D., Speckman, P. L., Province, J. M., (2012)
#' Default Bayes Factors for ANOVA Designs. Journal of Mathematical Psychology.
#' 56.  p. 356-374.
#' @keywords regression
#' @family bas methods
#' @examples
#'
#' library(MASS)
#' data(UScrime)
#' 
#' # pivot=FALSE is faster, but should only be used in full rank case
#' # default is pivot = TRUE
#' crime.bic <- bas.lm(log(y) ~ log(M) + So + log(Ed) +
#'   log(Po1) + log(Po2) +
#'   log(LF) + log(M.F) + log(Pop) + log(NW) +
#'   log(U1) + log(U2) + log(GDP) + log(Ineq) +
#'   log(Prob) + log(Time),
#'   data = UScrime, n.models = 2^15, prior = "BIC",
#'   modelprior = beta.binomial(1, 1),
#'   initprobs = "eplogp", pivot = FALSE
#' )
#'
#'
#' # use MCMC rather than enumeration
#' crime.mcmc <- bas.lm(log(y) ~ log(M) + So + log(Ed) +
#'   log(Po1) + log(Po2) +
#'   log(LF) + log(M.F) + log(Pop) + log(NW) +
#'   log(U1) + log(U2) + log(GDP) + log(Ineq) +
#'  log(Prob) + log(Time),
#'   data = UScrime,
#'   method = "MCMC",
#'   MCMC.iterations = 20000, prior = "BIC",
#'   modelprior = beta.binomial(1, 1),
#'   initprobs = "eplogp", pivot = FALSE
#' )
#'
#' summary(crime.bic)
#' plot(crime.bic)
#' image(crime.bic, subset = -1)
#'
#' # example with two-way interactions and hierarchical constraints
#' data(ToothGrowth)
#' ToothGrowth$dose <- factor(ToothGrowth$dose)
#' levels(ToothGrowth$dose) <- c("Low", "Medium", "High")
#' TG.bas <- bas.lm(len ~ supp * dose,
#'   data = ToothGrowth,
#'   modelprior = uniform(), method = "BAS",
#'   force.heredity = TRUE
#' )
#' summary(TG.bas)
#' image(TG.bas)
#' # initial_model: start sampling at a given model, e.g. restart MCMC at the
#' # highest probability model from an earlier run.  The model is a 0/1 vector
#' # with an entry for each column of the design matrix (the intercept first).
#' data(Hald)
#' hald.mcmc <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "MCMC",
#'   MCMC.iterations = 1000)
#' hald.hpm <- as.numeric(0:(hald.mcmc$n.vars - 1) %in%
#'   hald.mcmc$which[[which.max(hald.mcmc$postprobs)]])
#' hald.restart <- bas.lm(Y ~ ., data = Hald, prior = "BIC", method = "MCMC",
#'   MCMC.iterations = 1000, initial_model = hald.hpm)
#'
#' # fit a single model with n.models = 1 (see also extract_model)
#' hald.x1x2 <- bas.lm(Y ~ ., data = Hald, prior = "BIC", n.models = 1,
#'   initial_model = c(1, 1, 1, 0, 0))
#' coef(hald.x1x2)
#'
#' # method = "deterministic" does not use initial_model: models are enumerated
#' # in order of their probability under initprobs, starting with the model
#' # with the variables that have initprobs greater than 0.5
#' hald.det <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
#'   method = "deterministic", n.models = 4,
#'   initprobs = c(1, 0.9, 0.8, 0.2, 0.4))
#' hald.det$which
#'
#' 
#' # don't run the following due to time limits on CRAN 
#' 
#' \dontrun{
#' 
#' # exmple with non-full rank case
#'
#' loc <- system.file("testdata", package = "BAS")
#' d <- read.csv(paste(loc, "JASP-testdata.csv", sep = "/"))
#' fullModelFormula <- as.formula("contNormal ~  contGamma * contExpon +
#'                                 contGamma * contcor1 + contExpon * contcor1")
#'
#' # should trigger a warning (default is to use pivoting, so use pivot=FALSE 
#' # only for full rank case)
#' 
#'  out = bas.lm(fullModelFormula,
#'               data = d,
#'               alpha = 0.125316,
#'               prior = "JZS",
#'               weights = facFifty, force.heredity = FALSE, pivot = FALSE)
#'
#'
#' # use pivot = TRUE to fit non-full rank case  (default)
#' # This is slower but safer
#'
#' out =  bas.lm(fullModelFormula,
#'               data = d,
#'               alpha = 0.125316,
#'               prior = "JZS",
#'               weights = facFifty, force.heredity = FALSE, pivot = TRUE)
#' }
#' # more complete demo's
#' demo(BAS.hald)
#' \dontrun{
#' demo(BAS.USCrime)
#' }
#'
#' @rdname bas.lm
#' @keywords regression
#' @family BAS methods
#' @concept BMA
#' @concept variable selection
#' @export
bas.lm <- function(formula,
                   data,
                   subset,
                   weights,
                   contrasts=NULL,
                   na.action = "na.omit",
                   n.models = NULL,
                   prior = "JZS",
                   alpha = NULL,
                   modelprior = beta.binomial(1, 1),
                   initprobs = "Uniform",
                   include.always = ~1,
                   method = "BAS",
                   update = NULL,
                   bestmodel = deprecated(),
                   initial_model = NULL,
                   prob.local = 0.0,
                   prob.rw = 0.5,
                   burnin.iterations = NULL,
                   train.iterations = NULL,
                   MCMC.iterations = NULL,
                   lambda = NULL,
                   delta = 0.025,
                   thin = 1,
                   renormalize = deprecated(),
                   importance.sampling = FALSE,
                   postprob.method = NULL,
                   keep.first.stage = NULL,
                   bfps.model = NULL,
                   tree.prob = c("independent", "dependent"),
                   asi.control = list(),
                   parni.control = list(),
                   tgs.control = list(),
                   amcmc.control = list(),
                   FPS = NULL,
                   force.heredity = FALSE,
                   pivot = TRUE,
                   tol = 1e-7,
                   GROW = deprecated(),
                   expand = 1.25,
                   n.models.init = 2500,
                   bigmem = FALSE,
                   MCMC.cache = 100,
                   coefficients = TRUE,
                   estimator = deprecated()) {
  if (!(is.logical(coefficients) && length(coefficients) == 1 &&
        !is.na(coefficients))) {
    stop("coefficients must be TRUE or FALSE")
  }
  if (!(is.numeric(MCMC.cache) && length(MCMC.cache) == 1 &&
        !is.na(MCMC.cache) && MCMC.cache >= 0)) {
    stop("MCMC.cache must be a non-negative number (megabytes)")
  }
  num.updates <- 10
  call <- match.call()
  # the ridge priors as objects (ridge_fixed(), ridge_half_cauchy()): their
  # name, hyperparameter and scaled.X
  scaled.X <- TRUE
  if (inherits(prior, "prior")) {
    if (!(prior$family %in% c("ridge_fixed", "ridge_half_cauchy", "ridge_hyper_g"))) {
      stop("bas.lm() takes the priors ridge_fixed(), ridge_half_cauchy() and ridge_hyper_g() ",
           "as objects; give the others by name (for example prior = \"JZS\")")
    }
    if (!is.null(alpha)) {
      stop("alpha is given by the prior object ", prior$family, "()")
    }
    alpha <- prior$hyper
    scaled.X <- prior$hyper.parameters$scaled.X
    prior <- prior$class
  }
  priormethods <- c(
    "g-prior",
    "hyper-g",
    "hyper-g-laplace",
    "hyper-g-n",
    "AIC",
    "BIC",
    "ZS-null",
    "ZS-full",
    "EB-local",
    "EB-global",
    "JZS",
    "ridge-fixed",
    "ridge-half-cauchy",
    "ridge-hyper-g"
  )

  if (is.null(prior) | !(prior %in% priormethods)) {
    stop(paste(
      "prior ",
      prior,
      "is not one of ",
      paste(priormethods, collapse = ", ")
    ))
  }

  if (prior == "ZS-null") {
    lifecycle::deprecate_soft(
      "2.2.0", I('bas.lm(prior = "ZS-null")'), I('bas.lm(prior = "JZS")'),
      details = paste(
        "The Laplace approximation used for \"ZS-null\" can be inaccurate;",
        "\"JZS\" uses numerical integration and is now the default."
      )
    )
  }

  if (prior == "hyper-g-laplace") {
    lifecycle::deprecate_soft(
      "2.2.0", I('bas.lm(prior = "hyper-g-laplace")'), I('bas.lm(prior = "hyper-g")'),
      details = paste(
        "The Laplace approximation used for \"hyper-g-laplace\" can be inaccurate;",
        "\"hyper-g\" is exact, using the Gauss hypergeometric function or",
        "numerical integration."
      )
    )
  }

  if (!(method %in% c("BAS", "deterministic", "MCMC", "MCMC+BAS", "AMCMC", "ASI", "PARNI",
                      "TGS"))) {
    stop(paste("No available sampling method:", method))
  }

  # GitHub issue #42: the model used to start sampling is 'initial_model';
  # 'bestmodel' is the old name, deprecated in BAS 2.2.0.  The variable
  # bestmodel is used below.
  if (lifecycle::is_present(bestmodel)) {
    lifecycle::deprecate_soft("2.2.0", "bas.lm(bestmodel)", "bas.lm(initial_model)")
  } else {
    bestmodel <- NULL
  }
  bestmodel <- .initial.model(initial_model, bestmodel, method)

  # GitHub issue #107: a single model (n.models = 1) is fit with
  # method = "BAS", which handles initial_model, include.always and
  # force.heredity, as repeated MCMC sampling at a single model adds no
  # information about the model.
  # PLACEHOLDER: if MCMC is later used to sample other parameters (e.g.
  # hyperparameters) given the model, handle the single-model case here
  # instead of switching methods.
  single.model <- !is.null(n.models) && n.models == 1
  if (single.model && method %in% c("MCMC", "MCMC+BAS", "AMCMC", "ASI", "PARNI", "TGS")) {
    method <- "BAS"
    call$method <- "BAS"   # so that methods for the object use the BAS output
    importance.sampling <- FALSE  # only used with method = "AMCMC"
  }

  # GitHub issue #110: importance sampling is only implemented for
  # method = "AMCMC".  The other samplers do not return importance sampling
  # probabilities (BAS gives the initial model a sampling probability of 0,
  # MCMC gives every model 0), so the models with zero sampling probability
  # were dropped after sampling.
  if (importance.sampling && method != "AMCMC") {
    warning("importance.sampling is only used with method = \"AMCMC\" and ",
            "is ignored for method = \"", method, "\"", call. = FALSE)
    importance.sampling <- FALSE
  }

  # the estimators of the probabilities of models, and the models of the
  # first stage of AMCMC and MCMC+BAS (R/postprob_method.R)
  pp <- .postprob.setup("bas.lm", method, postprob.method, estimator,
                        renormalize, FPS, importance.sampling, keep.first.stage,
                        bfps.model)
  postprob.method <- pp$postprob.method
  bfps.model <- pp$bfps.model
  importance.sampling <- pp$importance.sampling
  keep.first.stage <- pp$keep.first.stage
  tree.prob <- match.arg(tree.prob)
  asi <- .asi.control(asi.control)
  parni <- .parni.control(parni.control)
  tgs <- .tgs.control(tgs.control)
  amc <- .amcmc.control(amcmc.control, isTRUE(importance.sampling))
  if (method == "AMCMC" && !is.null(amc$active) && isTRUE(importance.sampling)) {
    stop("amcmc.control$active is not implemented with importance.sampling = TRUE")
  }
  # with a prior on g in the ridge priors the conditional inclusion
  # probabilities use g at its posterior mode in each model (a plug-in):
  # fine for training the proposal of AMCMC, not as estimates
  if (prior %in% c("ridge-half-cauchy", "ridge-hyper-g") &&
      ((method == "ASI" && asi$RB) || (method == "PARNI" && parni$RB) ||
       (method == "AMCMC" && amc$RB.all) || method == "TGS")) {
    if (method == "TGS")
      stop("method = \"TGS\" is not available with prior = \"", prior, "\"")
    stop("the Rao-Blackwellized estimates (asi.control$RB, parni.control$RB, ",
         "amcmc.control$RB.all) ",
         "are not available with prior = \"", prior, "\"")
  }
  if (length(amcmc.control) > 0 && method != "AMCMC") {
    warning("amcmc.control is only used with method = \"AMCMC\"; it is ignored",
            call. = FALSE)
  }
  if (length(asi.control) > 0 && method != "ASI") {
    warning("asi.control is only used with method = \"ASI\"; it is ignored",
            call. = FALSE)
  }
  if (length(tgs.control) > 0 && method != "TGS") {
    warning("tgs.control is only used with method = \"TGS\"; it is ignored",
            call. = FALSE)
  }
  if (length(parni.control) > 0 && method != "PARNI") {
    warning("parni.control is only used with method = \"PARNI\"; it is ignored",
            call. = FALSE)
  }
  if (tree.prob == "dependent" && method != "MCMC+BAS") {
    warning("tree.prob is only used with method = \"MCMC+BAS\"; it is ignored",
            call. = FALSE)
  }
  # the code of the estimator in C (compute_FPS_estimates(): 1 HT, 2 HH,
  # 4 to 7 BFPS, 0 for MC.freq or normalize.ML)
  estimator.code <- pp$code
  q.based <- postprob.method %in% .q.postprob.methods
 
  if (lifecycle::is_present(GROW)) {
    lifecycle::deprecate_soft("2.2.0", "bas.lm(GROW)",
                              details = "The output vectors are always growable.")
  }
  
 
  # from lm
  mfall <- match.call(expand.dots = FALSE)
  m <- match(
    c(
      "formula", "data", "subset", "weights", "na.action",
      "offset"
    ),
    names(mfall),
    0L
  )
  mf <- mfall[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())


  # data = model.frame(formula, data, na.action=na.action, weights=weights)
  n.NA <- length(attr(mf, "na.action"))

  if (n.NA > 0) {
    warning(paste(
      "dropping ", as.character(n.NA),
      "rows due to missing data"
    ))
  }

  Y <- model.response(mf, "numeric")
  mt <- attr(mf, "terms")
  X <- model.matrix(mt, mf, contrasts)

  # X = model.matrix(formula, mf)


  Xorg <- X
  namesx <- dimnames(X)[[2]]
  namesx[1] <- "Intercept"
  n <- dim(X)[1]

  if (n == 0) {stop("Sample size is zero; check data and subset arguments")}

  weights <- as.vector(model.weights(mf))
  if (is.null(weights)) {
    weights <- rep(1, n)
  }

  # should not be reached: model.frame() already gives an error when the
  # weights are not the same length as the response
  if (length(weights) != n) { # nocov start
    stop(simpleError(paste(
      "weights are of length ", length(weights), "not of length ", n
    )))
  } # nocov end

  # GitHub issue #111: observations with zero weight do not contribute to the
  # likelihood, so they are dropped for fitting and the sample size n (used
  # for the degrees of freedom and for priors that depend on n, such as BIC
  # and g = n) is the number of observations with positive weights, as in
  # lm().  All observations are kept in the object (X, Y, weights) so that
  # fitted values are available for every observation.
  if (any(is.na(weights)) || any(weights < 0)) {
    stop("missing or negative weights not allowed")
  }
  Yorg <- Y
  weights.org <- weights
  positive <- weights > 0
  if (!any(positive)) {
    stop("all weights are zero")
  }
  if (!all(positive)) {
    X <- X[positive, , drop = FALSE]
    Y <- Y[positive]
    weights <- weights[positive]
    n <- sum(positive)
  }

  mean.x <- apply(X[, -1, drop = F], 2, weighted.mean, w = weights)
  ones <- X[, 1]
  X <- cbind(ones, sweep(X[, -1, drop = FALSE], 2, mean.x))
  p <- dim(X)[2] # with intercept
  # the ridge priors with scaled.X: the centred predictors divided by their
  # weighted root mean squares, so that each has x'Wx = sum(w) and g = 1 is
  # a unit-information prior on each coefficient; the coefficients are put
  # back on the scale of X after sampling
  scale.x <- NULL
  if (.is.ridge(prior) && scaled.X) {
    scale.x <- .ridge.scale(X, weights)
    X[, -1] <- sweep(X[, -1, drop = FALSE], 2, scale.x, FUN = "/")
  }

  if (!inherits(modelprior, "prior") )  stop("modelprior should be an object of class prior,  uniform(),  beta.binomial(), etc")

  if (n <= p) {
    if (modelprior$family == "Uniform" ||
      modelprior$family == "Bernoulli") {
      warning(
        "Uniform prior (Bernoulli)  distribution on the Model Space are not 
        recommended for p > n; please consider using tr.beta.binomial or power.prior instead"
      )
    }
    if (!is.null(n.models)) n.models = min(2^n, n.models)
  }
  if (!is.numeric(initprobs)) {
    if (n <= p && initprobs == "eplogp") {
      stop(
        "Full model is not full rank so cannot use the eplogp bound to create 
        starting sampling probabilities, use 'marg-eplogp' 
        for fitting marginal models or specify directly\n"
      )
    }
    initprobs <- switch(
      initprobs,
      "eplogp" = eplogprob(lm(Y ~ X - 1)),
      "marg-eplogp" = eplogprob.marg(Y, X),
      "uniform" = c(1.0, rep(.5, p - 1)),
      "Uniform" = c(1.0, rep(.5, p - 1))
    )
  }
  if (length(initprobs) == (p - 1)) {
    initprobs <- c(1.0, initprobs)
  }
  keep <- 1
  # set up variables to always include
  if ("include.always" %in% names(mfall)) {
    minc <-
      match(c("include.always", "data", "subset"), names(mfall), 0L)
    mfinc <- mfall[c(1L, minc)]
    mfinc$drop.unused.levels <- TRUE
    names(mfinc)[2] <- "formula"
    mfinc[[1L]] <- quote(stats::model.frame)
    mfinc <- eval(mfinc, parent.frame())
    mtinc <- attr(mfinc, "terms")
    X.always <- model.matrix(mtinc, mfinc, contrasts)

    keep <- c(1L, match(colnames(X.always)[-1], colnames(X)))
    initprobs[keep] <- 1.0
    if (ncol(X.always) == ncol(X)) {
      # just one model with all variables forced in
      # use method='BAS" as deterministic and MCMC fail in this context
      method <- "BAS"
    }
  }


  if (is.null(n.models)) {
    n.models <- min(2^p, 2^16)
    if (method %in% c("MCMC", "ASI", "PARNI", "TGS")) n.models <- min(n.models, n.models.init)
    # AMCMC: a floor on the conditionals that does not grow with p
  if (method == "AMCMC" && missing(delta)) delta <- min(0.025, 1 / max(1, p - 1))
  if (method == "AMCMC" & !importance.sampling)  n.models = min(n.models, n.models.init) 

  }
  if (is.null(MCMC.iterations)) {
    MCMC.iterations <- as.integer(p * 1000)
  }
  if (is.null(burnin.iterations)){
    burnin.iterations <- as.integer(p * 25)
    }
  # AMCMC with MCMC.iterations = 0 has no second stage: the models of the
  # first stage are kept (by default)
  if (method == "AMCMC" && MCMC.iterations == 0 && !keep.first.stage) {
    if (q.based || pp$keep.explicit) {
      stop("method = \"AMCMC\" with MCMC.iterations = 0 has no second stage: ",
           "use keep.first.stage = TRUE with postprob.method = \"normalize.ML\"",
           call. = FALSE)
    }
    keep.first.stage <- TRUE
  }
  # the iterations of the MCMC stage of MCMC+BAS, or of the local MCMC of
  # AMCMC, after the burnin that estimate the importance sampling or
  # proposal distribution
  if (method %in% c("MCMC+BAS", "AMCMC")) {
    if (is.null(train.iterations)) {
      train.iterations <- if (method == "MCMC+BAS") n.models else p * 25
    }
    # MCMC+BAS with the independent tree may skip the MCMC stage (BAS)
    min.train <- if (method == "MCMC+BAS" && tree.prob == "independent") 0 else 1
    if (!(is.numeric(train.iterations) && length(train.iterations) == 1 &&
          !is.na(train.iterations) && train.iterations >= min.train)) {
      stop(if (min.train == 0) "train.iterations must be a non-negative integer" else
        paste0("train.iterations must be a positive integer with method = \"", method,
               "\"", if (method == "MCMC+BAS") " and tree.prob = \"dependent\"" else ""))
    }
    train.iterations <- as.integer(min(train.iterations, .Machine$integer.max))
  } else {
    if (!is.null(train.iterations)) {
      warning("train.iterations is only used with method = \"MCMC+BAS\" or \"AMCMC\"; it is ignored",
              call. = FALSE)
    }
    train.iterations <- 0L
  }
  # maximum size of the output for the MCMC samplers: each iteration adds
  # at most one new model to bestmodel, and there are at most 2^p models
  # (ASI and PARNI: K chains each run ceiling(iterations / K) steps, after
  # storing their K initial models)
  n.models.max <- if (single.model) 1L else if (method %in% c("ASI", "PARNI", "TGS")) {
    K <- switch(method, ASI = asi$nchains, PARNI = parni$nchains, TGS = tgs$nchains)
    as.integer(min(2^p, K * (ceiling(as.numeric(burnin.iterations) / K) +
                               ceiling(as.numeric(MCMC.iterations) / K) + 1),
                   .Machine$integer.max))
  } else
    as.integer(min(2^p, as.numeric(burnin.iterations) + as.numeric(train.iterations) +
                     as.numeric(MCMC.iterations) + 1,
                   .Machine$integer.max))


  int <- TRUE # assume that an intercept is always included

  # large p: the samplers MCMC, ASI and AMCMC keep X'X lazily (its columns as
  # they are needed) when the dense p x p matrices would take more than
  # getOption("BAS.xtx.mb", 512) MB; ZS-full needs the full model's R^2
  if (prior == "ZS-full" && n > p && method %in% c("MCMC", "ASI", "PARNI", "TGS", "AMCMC") &&
      16 * as.numeric(p)^2 > getOption("BAS.xtx.mb", 512) * 2^20) {
    stop("prior = \"ZS-full\" is not available with p this large; ",
         "use \"ZS-null\" or \"JZS\"", call. = FALSE)
  }

  method.num <- switch(
    prior,
    "g-prior" = 0,
    "hyper-g" = 1,
    "EB-local" = 2,
    "BIC" = 3,
    "ZS-null" = 4,
    "ZS-full" = 5,
    "hyper-g-laplace" = 6,
    "AIC" = 7,
    "EB-global" = 2,
    "hyper-g-n" = 8,
    "JZS" = 9,
    "ridge-fixed" = 10,
    "ridge-half-cauchy" = 11,
    "ridge-hyper-g" = 12
  )

  if (is.null(alpha)) {
    alpha <- switch(
      prior,
      "g-prior" = n,
      "hyper-g" = 3,
      "EB-local" = 2,
      "BIC" = n,
      "ZS-null" = 1,
      "ZS-full" = n,
      "hyper-g-laplace" = 3,
      "AIC" = 0,
      "EB-global" = 2,
      "hyper-g-n" = 3,
      "JZS" = 1,
      "ridge-fixed" = 1,
      "ridge-half-cauchy" = 1,
      "ridge-hyper-g" = 3,
      NULL # nocov: should not be reached, as prior has been checked above
    )
  }
  
  
 
  # shouldn't be able to get here
  if (is.null(alpha)) {
    stop("Error in BAS code, please report on GitHub") # nocov
  }
  .check.alpha(prior, alpha)
  

  parents <- matrix(1, 1, 1)
  # not implemented for the deterministic (top k) search (GitHub issue #20);
  # MCMC+BAS keeps the constraint in the updates of the tree, and AMCMC and
  # ASI give the models that break it prior probability 0 (their proposals of
  # them are rejected)
  if (force.heredity && method == "deterministic") {
    warning("force.heredity is not implemented for method = '", method,
            "' and is ignored")
    force.heredity <- FALSE
  }
  if (force.heredity && method == "AMCMC" && isTRUE(importance.sampling)) {
    # AMCMC's proposal gives the models that break heredity positive
    # probability; BFPS would count that mass as unsampled
    stop("force.heredity is not implemented for method = 'AMCMC' with ",
         "importance.sampling = TRUE")
  }
  if (force.heredity) {
    parents <- make.parents.of.interactions(mf, data)

    # check to see if really necessary
    if (sum(parents) == nrow(parents)) {
      parents <- matrix(1, 1, 1)
      force.heredity <- FALSE
    }
  }
  # wTGS flips one column at a time: the columns of a factor, which under
  # heredity enter and leave the model together, could never move
  if (force.heredity && method == "TGS" &&
      any(parents == 1 & t(parents) == 1 & row(parents) != col(parents))) {
    stop("method = 'TGS' with force.heredity flips one column at a time: ",
         "it cannot move the columns of a factor, which enter the model together")
  }
  

  if (force.heredity) {
    # terms always included need the terms they require (with only the
    # forced term, the initial model failed the check and was reset to the
    # null model, so the forced term was dropped)
    keep.all <- heredity.closure(keep, parents)
    if (length(keep.all) > length(keep)) {
      warning("include.always: also including ",
              paste(colnames(parents)[setdiff(keep.all, keep)], collapse = ", "),
              ", required by the terms always included (force.heredity = TRUE)")
      keep <- keep.all
      initprobs[keep] <- 1.0
    }
    # the number of models that satisfy the heredity constraint, with the
    # terms always included, at most n.models
    n.models <- count.heredity.parents(parents, keep, n.models)
  }


  prob <- normalize.initprobs.lm(initprobs, p)

  if (is.null(bestmodel)) {
    bestmodel = as.integer(prob)
  }

  bestmodel[keep] <- 1
  


  if (force.heredity) {
    update <- NULL # do not update tree  FIXME LATER
    if (prob.heredity(bestmodel, parents) == 0) {
      warning("initial_model violates heredity conditions; resetting to null model")
      bestmodel <- c(1, rep(0, p - 1))
    }
    #    initprobs=c(1, seq(.95, .55, length=(p-1) ))
  }


  bestmodel = as.integer(bestmodel)
  n.models <- normalize.n.models(n.models, p, prob,
                                  method, bigmem)

  modelprior <- normalize.modelprior(modelprior, p)


  if (is.null(update)) {
    if (force.heredity) {  # do not update tree for BAS
      update <- n.models + 1}
    else {
      if (n.models == 2^(p - 1)) {
        update <- n.models + 1
      } else {
        (update <- n.models / num.updates)
      }}
  }

  Yvec <- as.numeric(Y)
  n.models <- as.integer(n.models)
  # MCMC+BAS without the models of the first stage: the BAS stage samples
  # n.models models, after at most burnin + train + 1 models of the MCMC
  # stage (and at most 2^p in all, as the BAS stage may draw those again)
  n.alloc <- if (method == "MCMC+BAS" && !keep.first.stage) {
    as.integer(min(as.numeric(n.models) + as.numeric(burnin.iterations) +
                     as.numeric(train.iterations) + 1, 2^p, .Machine$integer.max))
  } else n.models
  modeldim <- as.integer(rep(0, n.alloc))

  if (is.null(lambda)) lambda = 0.0  # set default in C code

 
  #  sampleprobs = as.double(rep(0.0, n.models))
  # with coefficients = FALSE the samplers do not store the MLEs and their
  # standard errors (GitHub issue #20); restored on exit, also on an error
  old.store <- .Call(C_set_store_coef, coefficients)
  on.exit(.Call(C_set_store_coef, old.store), add = TRUE)
  result <- switch(
    method,
    "BAS" = .Call(
      C_sampleworep_grow,
      Yvec,
      X,
      sqrt(weights),
      prob,
      n.models = as.integer(n.models),
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      update = as.integer(update),
      Rbestmodel = as.integer(bestmodel),
      plocal = as.numeric(prob.local),
      Rparents = parents,
      Rpivot = pivot,
      Rtol = tol,
      PACKAGE = "BAS"
    ),
    "MCMC+BAS" = .Call(
      C_mcmcbas,
      Yvec,
      X,
      sqrt(weights),
      prob,
      modeldim,
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      update = as.integer(update),
      Rbestmodel = as.integer(bestmodel),
      plocal = as.numeric(1.0 - prob.rw),
      as.integer(burnin.iterations),
      as.integer(train.iterations),   # the training iterations of the MCMC stage
      as.numeric(lambda),
      as.numeric(delta),
      Rthin = as.integer(thin),
      Rparents = parents,
      Rpivot = pivot,
      Rtol = tol,
      RFPS = as.integer(estimator.code),
      Rtreeprob = as.integer(tree.prob == "dependent"),
      Rdrop = as.integer(!keep.first.stage),
      RnStage2 = n.models
    ),
    "MCMC" = .Call(
      C_mcmc_grow,
      Yvec,
      X,
      sqrt(weights),
      prob,
      nModels = as.integer(n.models),
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      update = as.integer(update),
      Rbestmodel = as.integer(bestmodel),
      plocal = as.numeric(1.0 - prob.rw),
      as.integer(burnin.iterations),
      as.integer(MCMC.iterations),
      as.numeric(lambda),
      as.numeric(delta),
      Rthin = as.integer(thin),
      Rparents = parents,
      Rpivot = pivot,
      Rtol = tol,
      Rexpand = as.numeric(expand),
      RnModelsMax = as.integer(n.models.max),
      RcacheMB = as.numeric(MCMC.cache)
    ),
    "AMCMC" = .Call(
      C_amcmc_grow,
      Yvec,
      X,
      sqrt(weights),
      prob,
      RnModels = as.integer(n.models),
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      update = as.integer(update),
      Rbestmodel = as.integer(bestmodel),
      Rcontrol = as.numeric(c(amc$zeta, amc$eps, amc$forget, amc$reorder, amc$RB,
                             amc$RB.all, amc$center, amc$defensive,
                             amc$defensive.delta, amc$burnin.code[1],
                             1.0 - prob.rw, sum(amc$local), amc$chains,
                             .amcmc.q0(amc, p), amc$burnin.code, amc$batch,
                             if (is.null(amc$active)) 0 else amc$active,
                             amc$active.tol, amc$active.update, amc$batch.growth,
                             amc$delta.relative, amc$adapt == "train",
                             if (length(amc$local.moves) == 2) 3 else
                               match(amc$local.moves, c("add-delete-swap", "ASI", "PARNI")) - 1,
                             amc$burnin.fraction,
                             amc$parni.size,
                             # with both PARNI's and ASI's moves, the share of PARNI's
                             if (sum(amc$local) > 0)
                               sum(amc$local[amc$local.moves == "PARNI"]) / sum(amc$local) else 0)),
      as.integer(burnin.iterations),
      as.integer(MCMC.iterations),
      as.numeric(lambda),
      as.numeric(delta),
      Rthin = as.integer(thin),
      Rparents = parents,
      Rpivot = pivot,
      Rtol = tol,
      RIS = as.integer(estimator.code),
      Rexpand = expand,
      RnModelsMax = as.integer(n.models.max),
      as.integer(train.iterations),
      Rdrop = as.integer(!keep.first.stage),
      RcacheMB = as.numeric(MCMC.cache)
    ),
    "ASI" = .Call(
      C_asi_lm,
      Yvec,
      X,
      sqrt(weights),
      prob,
      RnModels = as.integer(n.models),
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      Rbestmodel = as.integer(bestmodel),
      as.integer(burnin.iterations),
      as.integer(MCMC.iterations),
      Rthin = as.integer(thin),
      Rpivot = pivot,
      Rtol = tol,
      Rexpand = as.numeric(expand),
      RnModelsMax = as.integer(n.models.max),
      RcacheMB = as.numeric(MCMC.cache),
      Rnchains = as.integer(asi$nchains),
      Rtau = as.numeric(asi$tau),
      Rnu = as.numeric(asi$nu),
      Radapt = as.integer(asi$adapt == "always"),
      RRB = as.integer(asi$RB),
      Rstart = as.integer(asi$start == "initial"),
      Rparents = parents
    ),
    "PARNI" = .Call(
      C_parni_lm,
      Yvec,
      X,
      sqrt(weights),
      prob,
      RnModels = as.integer(n.models),
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      Rbestmodel = as.integer(bestmodel),
      as.integer(burnin.iterations),
      as.integer(MCMC.iterations),
      Rthin = as.integer(thin),
      Rpivot = pivot,
      Rtol = tol,
      Rexpand = as.numeric(expand),
      RnModelsMax = as.integer(n.models.max),
      RcacheMB = as.numeric(MCMC.cache),
      Rnchains = as.integer(parni$nchains),
      Rkappa = as.numeric(parni$kappa),
      Romega = as.numeric(parni$omega.init),
      RomegaAdapt = as.integer(match(parni$omega.adapt, c("fixed", "kw", "rm")) - 1L),
      RomegaPar = as.numeric(parni$omega.par),
      Rbarker = as.integer(parni$balance == "barker"),
      RRB = as.integer(parni$RB),
      Rstart = as.integer(parni$start == "initial"),
      Rparents = parents
    ),
    "TGS" = .Call(
      C_tgs_lm,
      Yvec,
      X,
      sqrt(weights),
      prob,
      RnModels = as.integer(n.models),
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      Rbestmodel = as.integer(bestmodel),
      as.integer(burnin.iterations),
      as.integer(MCMC.iterations),
      Rthin = as.integer(thin),
      Rpivot = pivot,
      Rtol = tol,
      Rexpand = as.numeric(expand),
      RnModelsMax = as.integer(n.models.max),
      RcacheMB = as.numeric(MCMC.cache),
      Rnchains = as.integer(tgs$nchains),
      Rk = as.numeric(tgs$k),
      Rkeep = as.integer(tgs$keep.models),
      Rstart = as.integer(tgs$start == "initial"),
      Rparents = parents
    ),
    "deterministic" = .Call(
      C_deterministic,
      Yvec,
      X,
      sqrt(weights),
      prob,
      modeldim,
      incint = as.integer(int),
      alpha = as.numeric(alpha),
      method = as.integer(method.num),
      modelprior = modelprior,
      Rpivot = pivot,
      Rtol = tol
    )
  )
  if (!coefficients) {
    result$mle <- NULL
    result$mle.se <- NULL
  }
  result$scale.x <- scale.x
  if (method == "AMCMC") {
    # the active set of the hybrid proposal
    if (!is.null(amc$active)) {
      result$amcmc.active <- namesx[attr(result, "active")]
      attr(result, "active") <- NULL
      result$amcmc.active.mean <- attr(result, "active.mean")
      attr(result, "active.mean") <- NULL
    }
    # how far apart the chains were when their proposals were pooled
    d <- attr(result, "chain.diff")
    attr(result, "chain.diff") <- NULL
    result$amcmc.chain.diff <- c(max = d[1], rms = d[2])
    if (amc$chains > 1 && is.finite(d[1]) && d[1] > amc$chain.tol) {
      warning(sprintf(paste0("the %d chains of AMCMC disagree at the end of the burnin ",
                             "(inclusion probabilities of their proposals up to %.2f apart, ",
                             "amcmc.control$chain.tol = %.2f): the burnin may be too short"),
                      amc$chains, d[1], amc$chain.tol), call. = FALSE)
    }
  }
  if (!is.null(scale.x) && coefficients) {
    un <- .ridge.unscale(result$mle, result$mle.se, result$which, scale.x)
    result$mle <- un$mle
    result$mle.se <- un$mle.se
  }
  # to compute the coefficients again when they are not stored (refit.R)
  result$fit.control <- list(pivot = pivot, tol = tol)
  result$rank_deficient <- FALSE
  if (any(is.na(result$logmarg))) {
    warning(
      "log marginals and posterior probabilities contain NA's.  Consider re-running with the option `pivot=TRUE` if there are models that are not full rank"
    )
    result$rank_deficient <- TRUE
  }
  if (any(result$rank != result$size)) {
    result$rank_deficient <- TRUE
  }
  # the C code returns the log prior probabilities of the models, as the
  # probabilities underflow to 0 for large p (2^-p for the uniform prior)
  result$logprior <- result$priorprobs
  result$priorprobs <- exp(result$logprior)
  result$n.models <- length(result$postprobs)
  result$namesx <- namesx
  result$n <- length(Yvec)
  result$prior <- prior
  result$modelprior <- modelprior
  result$alpha <- alpha
  result$probne0.RN <- result$probne0
  result$postprobs.RN <- result$postprobs
  # the estimators with q (NULL otherwise)
  for (comp in c("postprobs.bma", "logC", "missing.mass", "Pq", "probne0.RB")) {
    if (comp %in% names(result) && is.null(result[[comp]])) result[[comp]] <- NULL
  }
  result$postprob.method <- postprob.method
  result$bfps.model <- bfps.model
  if (method %in% c("AMCMC", "MCMC+BAS")) result$keep.first.stage <- keep.first.stage
  if (method == "MCMC+BAS") result$tree.prob <- tree.prob
  result$include.always <- keep
  # for summaries by term under force.heredity (term.groups(), summary.R)
  if (force.heredity) {
    result$parents <- parents
    result$assign <- attr(Xorg, "assign")
  }
  # prior weights are needed for standard errors in predict (issue #52);
  # all observations, including any with zero weight (issue #111)
  result$weights <- weights.org

 
  # github issue #74. drop models with zero prior probability; the models
  # of the first stage that are not kept (keep.first.stage = FALSE) have log
  # prior -Inf from the samplers
  keep.models <- is.finite(result$logprior)


  if (any(!keep.models)) {
 #   keep.models = result$priorprobs != 0
    result$mle = result$mle[keep.models]
    result$mle.se = result$mle.se[keep.models]
    result$mse = result$mse[keep.models]
    result$which = result$which[keep.models]
    result$freq = result$freq[keep.models]
    result$shrinkage = result$shrinkage[keep.models]
    result$R2 = result$R2[keep.models]
    result$logmarg = result$logmarg[keep.models]
    result$size = result$size[keep.models]
    result$rank = result$rank[keep.models]
    result$sampleprobs = result$sampleprobs[keep.models]
    result$postprobs = result$postprobs[subset = keep.models]
    result$postprobs.RN = result$postprobs.RN[subset = keep.models]
    result$priorprobs = result$priorprobs[subset = keep.models]
    result$logprior = result$logprior[subset = keep.models]
    if (!is.null(result$postprobs.bma)) {
      result$postprobs.bma = result$postprobs.bma[subset = keep.models]
    }
    result$n.models = length(result$postprobs)
  }
  # with an estimator with q, the renormalized estimates are those of the
  # sampled models (they were the estimator's)
  if (q.based) {
    result$postprobs.RN <- .renormalize.postprobs(result$logmarg, result$logprior)
    result$probne0.RN <- as.vector(result$postprobs.RN %*%
                                     which.matrix(result$which, p))
  }
  
  use.freq <- postprob.method == "MC.freq"
  if (method == "TGS") {
    # the weighted (importance) estimates: the Rao-Blackwellized inclusion
    # probabilities, and the weights of the models in freq
    result$n.models <- length(result$postprobs)
    result$postprobs.MCMC <- if (sum(result$freq) > 0) result$freq / sum(result$freq) else
      rep(NA_real_, length(result$freq))
    if (use.freq) {
      result$probne0 <- result$probne0.RB
      result$postprobs <- result$postprobs.MCMC
    }
  } else if (method %in% c("MCMC", "AMCMC", "ASI", "PARNI")) {
    # number of unique models kept above (n.Unique counts any models that
    # were dropped, so that df below had the wrong length; issue #110)
    result$n.models <- length(result$postprobs)
    # MCMC.iterations = 0: the burnin is not counted, so there are no
    # frequencies to estimate the probabilities from; they are from the
    # marginal likelihoods of the models visited (normalize.ML)
    if (sum(result$freq) == 0) {
      use.freq <- FALSE
      result$probne0.MCMC <- rep(NA_real_, length(result$probne0.MCMC))
      result$postprobs.MCMC <- rep(NA_real_, length(result$freq))
    } else {
      result$postprobs.MCMC <- result$freq / sum(result$freq)
    }

    if (use.freq) {
      result$probne0 <- result$probne0.MCMC
      result$postprobs <- result$postprobs.MCMC
    }
  }

  df <- rep(n - 1, result$n.models)
  if (prior == "AIC" |
    prior == "BIC" | prior == "IC") {
    df <- df - result$rank + 1
  }
  result$df <- df
  result$n.vars <- p
  result$Y <- as.numeric(Yorg)
  result$X <- Xorg
  result$mean.x <- mean.x
  result$call <- call

  # from the model matrix before centering or subsetting, which drop the
  # attribute: predictions with newdata used the default contrasts
  result$contrasts <- attr(Xorg, "contrasts")
  result$xlevels <- .getXlevels(mt, mf)
  result$terms <- mt
  result$model <- mf

  class(result) <- c("bas")
  if (prior == "EB-global") {
    result <- EB.global(result)
  }
  .warn.perfect.fit(result)
  return(result)
}

# settings of the coupled proposal of AMCMC (method = "AMCMC")
.amcmc.control <- function(control, IS = FALSE) {
  if (!is.list(control)) stop("amcmc.control must be a list")
  defaults <- list(zeta = 1, eps = 0.05, forget = FALSE, reorder = 0.1, RB = TRUE,
                   RB.all = FALSE, center = TRUE, defensive = 0,
                   defensive.delta = 0.1, burnin = "coupled", local = NULL,
                   local.moves = "PARNI",
                   chains = 2L, q0 = NULL, chain.tol = 1, batch = NULL,
                   active = NULL, active.tol = 0.01, active.update = FALSE,
                   batch.growth = 0, delta.relative = NULL, adapt = "always",
                   burnin.fraction = 1, parni.size = Inf)
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0) {
    stop("unknown components of amcmc.control: ", paste(unknown, collapse = ", "))
  }
  # the hybrid: ASI's kernel in the burnin unless asked otherwise (the
  # coupled burnin can add a whole correlated block at once and stay there)
  if (!is.null(control$active) && is.null(control$burnin)) defaults$burnin <- "ASI"
  out <- utils::modifyList(defaults, control)
  in01 <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 0 && x <= 1
  if (!in01(out$zeta)) stop("amcmc.control$zeta must be in [0, 1]")
  if (!in01(out$eps)) stop("amcmc.control$eps must be in [0, 1]")
  if (!in01(out$reorder)) stop("amcmc.control$reorder must be in [0, 1]")
  if (!in01(out$defensive)) stop("amcmc.control$defensive must be in [0, 1]")
  if (!in01(out$chain.tol)) stop("amcmc.control$chain.tol must be in [0, 1]")
  # local moves: by default with the full proposal only, and not with
  # importance sampling (see the documentation)
  if (!(is.character(out$local.moves) && length(out$local.moves) == 1 &&
        out$local.moves %in% c("add-delete-swap", "ASI", "PARNI")) &&
      !(is.character(out$local.moves) && length(out$local.moves) == 2 &&
        setequal(out$local.moves, c("ASI", "PARNI")))) {
    stop("amcmc.control$local.moves must be \"add-delete-swap\", \"ASI\", \"PARNI\" or c(\"PARNI\", \"ASI\")")
  }
  # local: one probability, or one for each kind of local move (with both
  # PARNI's and ASI's: default 0.05 each)
  if (is.null(out$local))
    out$local <- if (IS) 0 else rep(0.1 / length(out$local.moves), length(out$local.moves))
  if (!(is.numeric(out$local) && length(out$local) %in% c(1, length(out$local.moves)) &&
        !anyNA(out$local) && all(out$local >= 0) && sum(out$local) < 1)) {
    stop("amcmc.control$local must be in [0, 1), one for each of local.moves (their sum in [0, 1))")
  }
  if (length(out$local) == 1 && length(out$local.moves) == 2)
    out$local <- rep(out$local / 2, 2)
  if (!(in01(out$defensive.delta) && out$defensive.delta < 0.5)) {
    stop("amcmc.control$defensive.delta must be in [0, 0.5)")
  }
  if (!(is.numeric(out$chains) && length(out$chains) == 1 && !is.na(out$chains) &&
        out$chains >= 1 && out$chains == round(out$chains))) {
    stop("amcmc.control$chains must be a positive integer")
  }
  out$chains <- as.integer(out$chains)
  if (!is.null(out$active) &&
      !(is.numeric(out$active) && length(out$active) == 1 && !is.na(out$active) &&
        out$active >= 1 && out$active == round(out$active))) {
    stop("amcmc.control$active must be NULL or a positive integer")
  }
  if (!(is.numeric(out$active.tol) && length(out$active.tol) == 1 &&
        !is.na(out$active.tol) && out$active.tol >= 0 && out$active.tol < 1)) {
    stop("amcmc.control$active.tol must be in [0, 1)")
  }
  if (!is.null(out$active) && identical(as.numeric(out[["batch"]]), 1)) {
    stop("amcmc.control$active needs batched adaptation (batch > 1)")
  }
  if (is.null(out[["batch"]])) {
    out[["batch"]] <- 0L   # C: max(32, the number of variables sampled)
  } else if (!(is.numeric(out[["batch"]]) && length(out[["batch"]]) == 1 && !is.na(out[["batch"]]) &&
               out[["batch"]] >= 1 && out[["batch"]] == round(out[["batch"]]))) {
    stop("amcmc.control$batch must be NULL or a positive integer")
  }
  if (!(is.numeric(out$batch.growth) && length(out$batch.growth) == 1 &&
        !is.na(out$batch.growth) && out$batch.growth >= 0)) {
    stop("amcmc.control$batch.growth must be a number >= 0")
  }
  if (!is.null(out$active) && out$batch.growth > 0) {
    stop("amcmc.control$batch.growth is not used with active")
  }
  # the relative bound: by default with the hybrid only
  if (is.null(out$delta.relative)) out$delta.relative <- if (is.null(out$active)) 4 else 0.5
  if (!(is.numeric(out$delta.relative) && length(out$delta.relative) == 1 &&
        !is.na(out$delta.relative) && out$delta.relative >= 0 && is.finite(out$delta.relative))) {
    stop("amcmc.control$delta.relative must be a finite number >= 0")
  }
  if (!(is.character(out$adapt) && length(out$adapt) == 1 &&
        out$adapt %in% c("always", "train"))) {
    stop("amcmc.control$adapt must be \"always\" or \"train\"")
  }
  if (!(in01(out$burnin.fraction) && out$burnin.fraction > 0)) {
    stop("amcmc.control$burnin.fraction must be in (0, 1]")
  }
  if (!(is.numeric(out$parni.size) && length(out$parni.size) == 1 &&
        !is.na(out$parni.size) && out$parni.size > 0)) {
    stop("amcmc.control$parni.size must be a positive number")
  }
  kernels <- c("coupled", "add-delete-swap", "ASI", "PARNI")
  if (!(is.character(out$burnin) && length(out$burnin) >= 1 &&
        length(out$burnin) <= out$chains && all(out$burnin %in% kernels))) {
    stop("amcmc.control$burnin must be one of ", paste0('"', kernels, '"', collapse = ", "),
         " (or one for each chain)")
  }
  out$burnin.code <- rep_len(match(out$burnin, kernels) - 1, out$chains)
  if (!is.null(out$q0) &&
      !(is.numeric(out$q0) || all(is.na(out$q0))) ||
      length(out$q0) > out$chains ||
      any(!is.na(out$q0) & !(out$q0 > 0 & out$q0 < 1))) {
    stop("amcmc.control$q0 must be NULL, or one value in (0, 1) or NA for each chain")
  }
  for (nm in c("forget", "RB", "RB.all", "center", "active.update")) {
    if (!(is.logical(out[[nm]]) && length(out[[nm]]) == 1 && !is.na(out[[nm]]))) {
      stop("amcmc.control$", nm, " must be TRUE or FALSE")
    }
  }
  out
}

# q_0 of each chain of AMCMC, for C: the mean of its first proposal for
# every variable, -1 for the initial inclusion probabilities (initprobs).
# The default with several chains alternates initprobs and min(1/2, 10/p),
# a first proposal of about 10 variables, so that the chains start broad
# and sparse.
.amcmc.q0 <- function(amc, p) {
  K <- amc$chains
  q0 <- if (is.null(amc$q0)) {
    # the hybrid: every chain sparse (initprobs, from the marginal
    # regressions, are high for a whole correlated block)
    if (!is.null(amc$active)) min(0.5, 10 / max(1, p - 1))
    else if (K > 1) c(NA, min(0.5, 10 / max(1, p - 1))) else NA
  } else amc$q0
  q0 <- rep_len(as.numeric(q0), K)
  q0[is.na(q0)] <- -1
  q0
}

# settings of the PARNI sampler (method = "PARNI"): the defaults of the
# examples of Liang, Livingstone and Griffin (2022)
.parni.control <- function(control) {
  if (!is.list(control)) stop("parni.control must be a list")
  defaults <- list(nchains = 25L, kappa = 0.001, omega.init = 0.5,
                   omega.adapt = "kw", omega.par = NULL, balance = "hastings",
                   RB = FALSE, start = "prior")
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0) {
    stop("unknown components of parni.control: ", paste(unknown, collapse = ", "))
  }
  out <- utils::modifyList(defaults, control, keep.null = TRUE)
  is1 <- function(x, set) is.character(x) && length(x) == 1 && x %in% set
  if (!(is.numeric(out$nchains) && length(out$nchains) == 1 && out$nchains >= 1)) {
    stop("parni.control$nchains must be a positive integer")
  }
  if (!(is.numeric(out$kappa) && length(out$kappa) == 1 && out$kappa >= 0 &&
        out$kappa < 0.5)) {
    stop("parni.control$kappa must be in [0, 0.5)")
  }
  if (!(is.numeric(out$omega.init) && length(out$omega.init) == 1 &&
        out$omega.init > 0 && out$omega.init < 1)) {
    stop("parni.control$omega.init must be in (0, 1)")
  }
  if (!is1(out$omega.adapt, c("kw", "rm", "fixed"))) {
    stop("parni.control$omega.adapt must be \"kw\", \"rm\" or \"fixed\"")
  }
  if (is.null(out$omega.par)) {
    out$omega.par <- switch(out$omega.adapt, kw = c(-1, -0.5), rm = c(-0.7, 0.65),
                            fixed = c(0, 0))
  }
  if (!(is.numeric(out$omega.par) && length(out$omega.par) == 2)) {
    stop("parni.control$omega.par must be a numeric vector of length 2")
  }
  if (out$omega.adapt == "kw" && out$nchains < 2) {
    stop("parni.control$omega.adapt = \"kw\" needs at least two chains")
  }
  if (!is1(out$balance, c("hastings", "barker"))) {
    stop("parni.control$balance must be \"hastings\" or \"barker\"")
  }
  if (!is1(out$start, c("prior", "initial"))) {
    stop("parni.control$start must be \"prior\" or \"initial\"")
  }
  if (!(is.logical(out$RB) && length(out$RB) == 1 && !is.na(out$RB))) {
    stop("parni.control$RB must be TRUE or FALSE")
  }
  out$nchains <- as.integer(out$nchains)
  out
}

# settings of weighted tempered Gibbs sampling (method = "TGS"): k = 5 as
# Zanella and Roberts (2019)
.tgs.control <- function(control) {
  if (!is.list(control)) stop("tgs.control must be a list")
  defaults <- list(k = 5, nchains = 1L, keep.models = TRUE, start = "prior")
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0) {
    stop("unknown components of tgs.control: ", paste(unknown, collapse = ", "))
  }
  out <- utils::modifyList(defaults, control)
  if (!(is.numeric(out$k) && length(out$k) == 1 && !is.na(out$k) && out$k > 0)) {
    stop("tgs.control$k must be positive")
  }
  if (!(is.numeric(out$nchains) && length(out$nchains) == 1 && !is.na(out$nchains) &&
        out$nchains >= 1)) {
    stop("tgs.control$nchains must be a positive integer")
  }
  if (!(is.logical(out$keep.models) && length(out$keep.models) == 1 &&
        !is.na(out$keep.models))) {
    stop("tgs.control$keep.models must be TRUE or FALSE")
  }
  if (!(is.character(out$start) && length(out$start) == 1 &&
        out$start %in% c("prior", "initial"))) {
    stop("tgs.control$start must be \"prior\" or \"initial\"")
  }
  out$nchains <- as.integer(out$nchains)
  out
}

# settings of the ASI sampler (method = "ASI")
.asi.control <- function(control) {
  if (!is.list(control)) stop("asi.control must be a list")
  defaults <- list(nchains = 25L, tau = 0.25, nu = 1, adapt = "always", RB = FALSE,
                   start = "prior")
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0) {
    stop("unknown components of asi.control: ", paste(unknown, collapse = ", "))
  }
  out <- utils::modifyList(defaults, control)
  if (!(is.numeric(out$nchains) && length(out$nchains) == 1 && out$nchains >= 1)) {
    stop("asi.control$nchains must be a positive integer")
  }
  if (!(is.numeric(out$tau) && length(out$tau) == 1 && out$tau > 0 && out$tau < 1)) {
    stop("asi.control$tau must be in (0, 1)")
  }
  if (!(is.numeric(out$nu) && length(out$nu) == 1 && out$nu > 0)) {
    stop("asi.control$nu must be positive")
  }
  if (!(is.character(out$adapt) && length(out$adapt) == 1 &&
        out$adapt %in% c("always", "burnin"))) {
    stop("asi.control$adapt must be \"always\" or \"burnin\"")
  }
  if (!(is.character(out$start) && length(out$start) == 1 &&
        out$start %in% c("prior", "initial"))) {
    stop("asi.control$start must be \"prior\" or \"initial\"")
  }
  if (!(is.logical(out$RB) && length(out$RB) == 1 && !is.na(out$RB))) {
    stop("asi.control$RB must be TRUE or FALSE")
  }
  out$nchains <- as.integer(out$nchains)
  out
}
