# Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html
#
#' Bayesian Adaptive Sampling Without Replacement for Variable Selection in
#' Generalized Linear Models
#'
#' Sample with or without replacement from a posterior distribution on GLMs
#'
#' BAS provides several search algorithms to find high probability models for
#' use in Bayesian Model Averaging or Bayesian model selection. For p less than
#' 20-25, BAS can enumerate all models depending on memory availability, for
#' larger p, BAS samples without replacement using random or deterministic
#' sampling. The Bayesian Adaptive Sampling algorithm of Clyde, Ghosh, Littman
#' (2010) samples models without replacement using the initial sampling
#' probabilities, and will optionally update the sampling probabilities every
#' "update" models using the estimated marginal inclusion probabilities. BAS
#' uses different methods to obtain the \code{initprobs}, which may impact the
#' results in high-dimensional problems. The deterministic sampler provides a
#' list of the top models in order of an approximation of independence using
#' the provided \code{initprobs}.  This may be effective after running the
#' other algorithms to identify high probability models and works well if the
#' correlations of variables are small to modest.  The priors on coefficients
#' are mixtures of g-priors that provide approximations to the power prior.
#'
#' @param formula generalized linear model formula for the full model with all
#' predictors, Y ~ X.  All code assumes that an intercept will be included in
#' each model.
#' @param family a description of the error distribution and link function for
#' exponential family; currently only `binomial()` with the logistic link,
#' `poisson()`, `quasipoisson()` and `Gamma()` with the log link, and
#' `gaussian()` with the identity link are available, as is the negative
#' binomial with the log link, \code{\link{negbin}()} (or
#' `MASS::negative.binomial(theta)`).
#'
#' The unknown dispersion \eqn{\phi} of the `Gamma()`, `quasipoisson()`
#' and `gaussian()` families is integrated out under the
#' reference prior \eqn{p(\phi) \propto 1/\phi}, with the g-prior
#' \eqn{\beta | g, \phi \sim N(0, g \phi I^{-1})} for the information
#' \eqn{I} at unit dispersion.  With the saddlepoint (extended
#' quasi-likelihood) form of the likelihood, which is exact for the
#' Gaussian family and the definition of the likelihood for the
#' quasi-Poisson family, this gives the marginal likelihood
#' \deqn{p(Y | M, g) \propto I_\alpha^{-1/2} (1 + g)^{-p/2}
#'   (D + Q/(1 + g))^{-(n-1)/2},}
#' where \eqn{D} is the deviance and \eqn{Q} the Wald statistic at unit
#' dispersion; for the Gaussian family this is the marginal likelihood of
#' Liang et al. (2008) used by \code{\link{bas.lm}}.  For the Gamma
#' family the exact likelihood is used: the saddlepoint form drops the
#' term \eqn{-\sum_i \phi/(12 w_i)} (and higher-order terms) of Stirling's
#' series for \eqn{\log\Gamma(w_i/\phi)}, which understates the log Bayes
#' factors by about \eqn{n(\phi_0 - \phi_M)/12} (1 to 1.5 for n = 60 and
#' shape 4).  The exact correction \eqn{c(A) = \log E(e^{R(\phi)})}, with
#' \eqn{A = D + Q/(1 + g)} and \eqn{\phi} from its posterior under the
#' saddlepoint form, is computed by adaptive Gauss-Hermite quadrature; it is
#' exact for the g-prior and local EB, and expanded to second order in
#' \eqn{A} for the mixtures of g-priors, with errors in the log marginal
#' likelihood of about \eqn{10^{-6}} for n = 60 and \eqn{5 \times 10^{-4}}
#' or less for n = 15.  This adds about 5 to 50 percent to the time of a
#' Gamma fit with the mixtures of g-priors, for which fitting the GLM for
#' each model dominates; the
#' empirical Bayes families, which maximize over \eqn{\phi} for each model,
#' can take up to three times as long for the tCCH priors (hyper-g/n,
#' robust, intrinsic) that require numerical integration.  With the families
#' `Gamma_EB()`, `quasipoisson_EB()` and `gaussian_EB()`, \eqn{\phi} is the empirical Bayes (marginal maximum likelihood)
#' estimate for each model, maximizing the marginal likelihood with g
#' integrated out and the exact log-likelihood at \eqn{\phi}.  The AIC,
#' BIC and test-based Bayes factor priors use the log-likelihood at the
#' plug-in estimate \eqn{D/\sum w} of the dispersion with either
#' choice.  Previously the dispersion of the `Gamma()` family was always
#' the plug-in estimate (GitHub issue #106).  See
#' \code{\link{overdispersion_families}} for the families `Gamma_EB()` etc., and
#' the negative binomial.
#'  For the `Gamma()`,
#' `quasipoisson()` and `gaussian()` families the dispersion is unknown (see
#' below).  `quasipoisson()` uses the Poisson fit with the
#' extended quasi-likelihood of Nelder and Pregibon (1987) as the likelihood,
#' which is also that of the negative binomial model with variance
#' \eqn{\phi\mu}, for over-dispersed counts (GitHub issue #15).  The
#' `gaussian()` family gives the same marginal likelihoods as
#' \code{\link{bas.lm}} with the corresponding priors.
#' @param data data frame
#' @param weights optional vector of weights to be used in the fitting process.
#' May be missing in which case weights are 1. Weights must be non-negative; observations with zero weight are not
#' used in fitting (so they do not count in the sample size used by priors such
#' as \code{bic.prior}), as in \code{glm}, but are kept in the object for
#' fitted values.
#' @param subset subset of data used in fitting
#' @param contrasts an optional list. See the contrasts.arg of `model.matrix.default()`.
#' @param offset a priori known component to be included in the linear
#' predictor; by default 0.
#' @param na.action a function which indicates what should happen when the data
#' contain NAs. The default is "na.omit".
#' @param n.models number of unique models to keep. If NULL, BAS will attempt
#' to enumerate unless p > 35 or method="MCMC". For any of methods using MCMC
#' algorithms that sample with replacement, sampling will stop when the number
#' of iterations exceeds 'MCMC.iterations'. With method="MCMC+BAS",
#' 'n.models' is the total of the two stages, or with
#' 'keep.first.stage = FALSE' the number of models of the BAS stage.
#' With method="MCMC", the output
#' is increased as needed to store all of the
#' unique models sampled. With 'n.models = 1' the single model ('bestmodel'
#' if given) is fit with method="BAS", as repeated MCMC sampling at one model
#' adds no information. On exit
#' 'n.models' is updated to reflect the unique number of models that have been
#' sampled.
#' @param betaprior Prior on coefficients for model coefficients (except
#' intercept).  Options include 
#' \code{\link{g.prior}}, 
#' \code{\link{CCH}},
#' \code{\link{robust}}, 
#' \code{\link{intrinsic}}, 
#' \code{\link{beta.prime}},
#' \code{\link{EB.local}}, 
#' \code{\link{AIC}}, and 
#' \code{\link{BIC}}.
#' @param modelprior Family of prior distribution on the models.  Choices
#' include \code{\link{uniform}}, \code{\link{Bernoulli}},
#' \code{\link{beta.binomial}}, truncated Beta-Binomial,
#' \code{\link{tr.beta.binomial}}, and truncated power family
#' \code{\link{tr.power.prior}}.
#' @param initprobs vector of length p with the initial inclusion probabilities
#' used for sampling without replacement (the intercept will be included with
#' probability one and does not need to be added here) or a character string
#' giving the method used to construct the sampling probabilities if "Uniform"
#' each predictor variable is equally likely to be sampled (equivalent to
#' random sampling without replacement). If "eplogp", use the
#' \code{\link{eplogprob}} function to approximate the Bayes factor using
#' p-values to find initial marginal inclusion probabilities and sample
#' without replacement using these inclusion probabilities, which may be
#' updated using estimates of the marginal inclusion probabilities. "eplogp"
#' assumes that MLEs from the full model exist; for problems where that is not
#' the case or 'p' is large, initial sampling probabilities may be obtained
#' using \code{\link{eplogprob.marg}} which fits a model to each predictor
#' separately.  To run a Markov Chain to provide initial
#' estimates of marginal inclusion probabilities, use method="MCMC+BAS" below.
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
#' method="BAS" uses Bayesian Adaptive Sampling (without replacement) using the
#' sampling probabilities given in initprobs and updates using the marginal
#' inclusion probabilities to direct the search/sample; method="MCMC" combines
#' a random walk Metropolis Hastings (as in MC3 of Raftery et al 1997) with a
#' random swap of a variable included with a variable that is currently
#' excluded (see Clyde, Ghosh, and Littman (2010) for details);
#' method="MCMC+BAS" runs an initial MCMC as above (a burnin of
#' \code{burnin.iterations}, then \code{train.iterations}) to calculate marginal
#' inclusion probabilities and then samples without replacement as in BAS;
#' method = "deterministic" runs a deterministic sampler using the initial
#' probabilities (no updating); this is recommended for fast enumeration or if a
#' model of independence is a good approximation to the joint posterior
#' distribution of the model indicators.  For BAS, the sampling probabilities
#' can be updated as more models are sampled. (see 'update' below).  We
#' recommend "MCMC+BAS" or "MCMC" for high dimensional problems.
#' @param update number of iterations between potential updates of the sampling
#' probabilities in the "BAS" method or the BAS stage of "MCMC+BAS" (with
#' \code{tree.prob = "dependent"}, see \code{tree.prob}). If NULL do not update, otherwise the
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
#' With \code{method = "BAS"} the initial model is the first model sampled, so
#' \code{n.models = 1} fits just that model, and with the MCMC methods it is the
#' starting state of the Markov chain, e.g. to restart sampling at the highest
#' probability model from an earlier run. With \code{n.models = 1} the MCMC
#' methods fit just the initial model using \code{method = "BAS"}).  It is never
#' used with \code{method = "deterministic"}, which enumerates models in order of
#' their probability under \code{initprobs}: the first model includes the
#' variables with \code{initprobs} greater than 0.5, and a warning is given if
#' \code{initial_model} is supplied.  With \code{force.heredity = TRUE} an
#' initial model that violates the heredity constraints is replaced by the null
#' model.  See \code{\link{extract_model}} to fit a single model such as the
#' median probability model.
#' @param prob.rw For any of the MCMC methods, probability of using the
#' random-walk proposal; otherwise use a random "flip" move to propose a new
#' model.
#' @param burnin.iterations Number of burnin iterations for the MCMC
#' sampler; the default is p*25 if not set by the user.  The burnin is not
#' counted in the frequencies of the models; the models visited are kept, and
#' are used with \code{postprob.method = "normalize.ML"} (for "MCMC+BAS",
#' with \code{keep.first.stage = TRUE}).  For "MCMC+BAS" the burnin comes
#' before the \code{train.iterations} and is not used to estimate the
#' inclusion probabilities from which the BAS stage samples.
#' @param train.iterations For "MCMC+BAS", the number of iterations of the
#' MCMC stage after the burnin, which estimate the inclusion probabilities
#' from which the BAS stage samples; the default is \code{n.models}, and 0
#' skips the MCMC stage after the burnin.  Ignored with the other methods.
#' @param MCMC.iterations Number of MCMC iterations for sampling using any of the MCMC
#' options; should be greater than 'n.models'. By default 1000*p.  With
#' \code{MCMC.iterations = 0} the probabilities are from the marginal
#' likelihoods of the models visited, as with
#' \code{postprob.method = "normalize.ML"}.
#' Not used with "MCMC+BAS", whose MCMC stage is \code{burnin.iterations}
#' followed by \code{train.iterations}.
#' @param thin For "MCMC" or "MCMC+BAS", thin the MCMC chain every "thin"
#' iterations after the burnin; default is no thinning.  For large p, thinning can be used to significantly reduce memory
#' requirements as models and associated summaries are saved only every thin 
#' iterations.  For thin = p, the  model and associated output are recorded 
#' every p iterations,similar to the Gibbs sampler in SSVS.
#' @param control a list of parameters that control convergence in the fitting
#' process.  See the documentation for \code{glm.control()}
#' @param laplace `r lifecycle::badge("deprecated")` no longer used.  The
#' Laplace approximation to the integral over g could be inaccurate (errors of
#' up to 136 in the log marginal likelihood) and was not faster; the integrals
#' are now computed accurately by a series or numerical integration.
#' @param renormalize `r lifecycle::badge("deprecated")` Use
#' \code{postprob.method}: \code{renormalize = TRUE} is
#' \code{postprob.method = "normalize.ML"} and \code{FALSE} is
#' \code{"MC.freq"}, the default for "MCMC".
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
#' \code{"MCMC"} and \code{"MCMC+BAS"}, but not \code{"deterministic"} (or
#' \code{"AMCMC"} in \code{bas.lm}), where it is ignored with a warning.
#' The MCMC proposals add, drop or swap whole terms (a factor, or one degree of
#' \code{poly()}).  The number of models allocated is the number that
#' satisfy the constraints and include the terms in \code{include.always}, at most
#' \code{n.models}; it is counted from the same constraints that the samplers use.
#' Without the constraints, \code{k} predictors with all their interactions have
#' \code{2^(2^k - 1)} models; with them there are far fewer (the Dedekind numbers,
#' 7,828,353 for \code{y ~ x1*x2*x3*x4*x5*x6}, rather than \code{2^63}).
#' Default is FALSE.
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
#' with large model spaces, e.g. > 2^25.
#' @param MCMC.cache Memory limit in megabytes (default 100) for keeping the
#' log marginal likelihoods of models that the \code{"MCMC"} and
#' \code{"MCMC+BAS"} samplers fit but do not store (proposals that are
#' rejected, or accepted but not kept because of thinning), so that a model
#' proposed again is not refit.  Such a model that is later accepted is
#' refit to obtain its coefficients and standard errors.  The models are kept
#' in a hash table as a bit set with the log marginal likelihood,
#' \code{8 * ceiling(p/64) + 12} bytes in a table that is at most half full,
#' so the default holds about 370,000 models when \code{p = 1000} and 2.6
#' million when \code{p <= 64}; after that, models that are not stored are
#' refit when proposed again.  The \code{"MCMC"} sampler also uses the table
#' to find the models that are stored (in addition to the limit), in place
#' of the tree used by \code{method = "BAS"}, which took up to \code{p}
#' nodes of about 56 bytes per model.  The results do not depend on the
#' cache; \code{MCMC.cache = 0} turns it off.
#' @param coefficients Logical (default TRUE): store the MLEs and their
#' standard errors (\code{mle} and \code{mle.se}) of every model.  With
#' \code{FALSE} only the summaries of each model are stored (log marginal
#' likelihood, shrinkage, deviance, rank and size, prior and posterior
#' probabilities), which reduces the memory for large model spaces by
#' about two thirds (GitHub issue #20); \code{coef()}, \code{predict()},
#' \code{fitted()} and \code{confint()} then compute the coefficients of the
#' models they use, by default the top models with posterior probability
#' 0.999 (at most 10000), unless \code{n.models} or \code{top} is given.
#' @param postprob.method the estimator of the posterior probabilities of
#' models, the marginal inclusion probabilities and the BMA quantities from
#' the models sampled, as in \code{\link{bas.lm}}, with
#' \eqn{m_i = p(Y | M_i) p(M_i)} and \eqn{q_i} the probability of drawing
#' \eqn{M_i} in the BAS stage of "MCMC+BAS":
#' \describe{
#' \item{"MC.freq"}{"MCMC" (the default): the frequencies of the models in
#' the Markov chain after the burnin}
#' \item{"normalize.ML"}{the marginal likelihoods times the prior
#' probabilities of the models sampled, renormalized; the only estimator for
#' "BAS" and "deterministic", and the default for "MCMC+BAS"}
#' \item{"BFPS"}{"MCMC+BAS": Bayesian finite population sampling, the
#' posterior mean under a super-population model for the \eqn{m} of all
#' models given those sampled (see \code{bfps.model}), with \eqn{q} the
#' probabilities of the tree at the end of the BAS stage: the product of
#' its independent Bernoulli sampling probabilities, or with
#' \code{force.heredity} the product over the variables of their
#' probabilities given the constraints (0 without a parent, 1 with a level
#' of the same factor), whose marginals are estimated by simulation (or of
#' the dependent tree, see \code{tree.prob}); only the models of the BAS
#' stage are used (\code{keep.first.stage = FALSE}).  Not available with
#' \code{betaprior = Jeffreys()}, which drops the null model after
#' sampling}
#' }
#' @param bfps.model with \code{postprob.method = "BFPS"}, the
#' super-population model, a list with \code{variance} ("Basu", the
#' default, or "GS") and \code{size} ("q", the default, or "pi"), as in
#' \code{\link{bas.lm}}.
#' @param keep.first.stage for "MCMC+BAS", keep the models of the MCMC stage
#' (the burnin and the training iterations) for the estimates, or (FALSE)
#' use only the models of the BAS stage, so that the estimates are those of
#' one sampler (see \code{\link{bas.lm}}).  Always FALSE with
#' \code{postprob.method = "BFPS"}, as the models of the MCMC stage were
#' not drawn from \eqn{q}.  The default (NULL) is TRUE with
#' \code{postprob.method = "normalize.ML"}, as before.  With FALSE, the MCMC
#' stage runs all of its iterations and the BAS stage samples
#' \code{n.models} models from a new tree, so that it may draw the models of
#' the MCMC stage again; with TRUE, \code{n.models} is the total of the two
#' stages.  Ignored with the other methods.
#' @param estimator `r lifecycle::badge("deprecated")` Use
#' \code{postprob.method}: "renormalized" is "normalize.ML", and "BFPS" is
#' "BFPS".
#' @param tree.prob the sampling probabilities of the tree of models in the
#' BAS stage of \code{method = "MCMC+BAS"}, as in \code{\link{bas.lm}}:
#' "independent" (default), the product of independent Bernoulli
#' probabilities, the marginal inclusion probabilities estimated in the MCMC
#' stage; or "dependent", the conditional probability of each variable given
#' those before it in the tree, from the regressions of each indicator on the
#' indicators before it estimated from the training iterations of the MCMC
#' stage (with \code{lambda} and \code{delta}; \code{train.iterations} must
#' be at least 1).  With "dependent", every \code{update} models of the BAS
#' stage the means and covariance of the indicators are re-estimated, pooling
#' with equal weight those of the MCMC stage and those under the renormalized
#' posterior probabilities of the models sampled (the default \code{update}
#' is every n.models / 10 models; use \code{update = n.models + 1} for no
#' updates).  The sampling probabilities \eqn{q} for \code{postprob.method =
#' "BFPS"} are those of the final dependent proposal, with its marginals
#' estimated by simulating from it (with \code{force.heredity}, a variable
#' whose parent is missing has probability 0, so that \eqn{q} is a
#' distribution over the models that satisfy the constraints).  Ignored with
#' the other methods.
#' @param lambda for \code{tree.prob = "dependent"}, the prior degrees of
#' freedom of the inverse-Wishart prior on the covariance of the indicators,
#' which keeps the estimate positive definite; the default is p + 2.
#' @param delta for \code{tree.prob = "dependent"}, the conditional inclusion
#' probabilities of the tree are kept between \code{delta} and \code{1 -
#' delta} (default 0.025).
#' @return \code{bas.glm} returns an object of class \code{basglm}
#'
#' An object of class \code{basglm} is a list containing at least the following
#' components:
#'
#' \item{postprobs}{the posterior probabilities of the models selected}
#' \item{priorprobs}{the prior probabilities of the models selected, which
#' underflow to 0 for large p (use \code{logprior})}
#' \item{logprior}{the log of the prior probabilities of the models selected}
#' \item{logmarg}{values of the log of the marginal likelihood for the models}
#' \item{n.vars}{total number of independent variables in the full model,
#' including the intercept} 
#' \item{size}{the number of independent variables in
#' each of the models, includes the intercept} 
#' \item{which}{a list of lists
#' with one list per model with variables that are included in the model}
#' \item{probne0}{the posterior probability that each variable is non-zero}
#' \item{mle}{list of lists with one list per model giving the GLM
#' estimate of each (nonzero) coefficient for each model; \code{NULL} with \code{coefficients = FALSE}.}
#' \item{mle.se}{list of
#' lists with one list per model giving the GLM standard error of each
#' coefficient for each model; \code{NULL} with \code{coefficients = FALSE}.}
#' \item{deviance}{the GLM deviance for each model}
#' \item{dispersion}{for the `Gamma()`, `quasipoisson()` and `gaussian()`
#' families, the
#' estimate of the dispersion for each model: with
#' the fully Bayes families, the scale \eqn{E(D + Q u | Y, M)/(n - 1)} of
#' its posterior distribution, with \eqn{u = 1/(1 + g)}, which is used with
#' \eqn{n - 1} degrees of freedom for predictions (for the Gaussian family
#' this is the estimate used by \code{\link{bas.lm}}; the posterior mean is
#' \eqn{(n - 1)/(n - 3)} times this); with the `_EB` families, the
#' empirical Bayes estimate; \code{NA} for the AIC, BIC and test-based
#' priors.  \code{NULL} for the binomial and Poisson families.}
#' \item{theta}{for the negative binomial family, \eqn{\theta} for each
#' model (fixed, estimated or the posterior mode; see
#' \code{\link{overdispersion_families}})}
#' \item{modelprior}{the prior distribution on models that created the BMA 
#' object} 
#' \item{Q}{the Q statistic for each model used in the marginal
#' likelihood approximation} 
#' \item{Y}{response} 
#' \item{X}{matrix of predictors}
#' \item{family}{family object from the original call} 
#' \item{betaprior}{family object for prior on coefficients, including
#'  hyperparameters}
#' \item{modelprior}{family object for prior on the models}
#' \item{include.always}{indices of variables that are forced into the model}
#' \item{freq}{with the MCMC methods, the number of times each model was
#' visited after the burnin (every \code{thin} iterations); for
#' "MCMC+BAS", in the training iterations of the MCMC stage}
#' \item{probs.MCMC}{with \code{method = "MCMC+BAS"}, the inclusion
#' probabilities estimated from the training iterations of the MCMC stage}
#' \item{sampleprobs}{with \code{method = "MCMC+BAS"}, the probability
#' \eqn{q} of each model under the sampling probabilities of the tree at the
#' end of the BAS stage}
#' \item{n.Unique}{with \code{method = "MCMC+BAS"}, the number of models from
#' the MCMC stage (the first \code{n.Unique} models, or with
#' \code{keep.first.stage = FALSE} the number dropped)}
#' \item{tree.prob}{with \code{method = "MCMC+BAS"}, the sampling probabilities
#' of the tree (see the argument)}
#' \item{postprob.method}{the estimator of the probabilities of the models
#' (see the argument)}
#' \item{keep.first.stage}{with "MCMC+BAS", whether the models of the MCMC
#' stage are kept (see the argument)}
#' \item{bfps.model}{with \code{postprob.method = "BFPS"}, the
#' super-population model (see the argument)}
#' \item{postprobs.bma}{with "BFPS", the weights of the models
#' for BMA (\code{coef}, \code{predict}), which include the prediction for
#' the models not sampled; \code{postprobs} are then the posterior
#' probabilities of the sampled models, which sum to one less
#' \code{missing.mass}}
#' \item{logC}{with "BFPS", the log of the estimate of the normalizing
#' constant, the sum over all models of the marginal likelihood times the
#' prior probability}
#' \item{missing.mass}{with "BFPS", the estimated posterior probability of
#' the models not sampled}
#' \item{Pq}{with "BFPS", the marginal probabilities of including each
#' variable under the sampling probabilities}
#' @author Merlise Clyde (\email{clyde@@duke.edu}), Quanli Wang and Yingbo
#' Li
#' @references Li, Y. and Clyde, M. (2018) Mixtures of g-priors in Generalized
#' Linear Models. 
#' Journal of the American Statistical Association. 113:1828-1845 \cr
#' \doi{10.1080/01621459.2018.1469992} \cr
#' Clyde, M. Ghosh, J. and Littman, M. (2010) Bayesian Adaptive Sampling for
#' Variable Selection and Model Averaging. Journal of Computational Graphics
#' and Statistics.  20:80-101 \cr
#' \doi{10.1198/jcgs.2010.09049} \cr
#' Raftery, A.E, Madigan, D. and Hoeting, J.A. (1997) Bayesian Model Averaging
#' for Linear Regression Models. Journal of the American Statistical
#' Association.
#' @keywords GLM regression
#' @examples
#'
#' library(MASS)
#' data(Pima.tr)
#'
#'
#' # enumeration  with default method="BAS"
#' pima.cch = bas.glm(type ~ ., data=Pima.tr, n.models= 2^7,
#'               method="BAS",
#'               betaprior=CCH(a=1, b=532/2, s=0), family=binomial(),
#'               modelprior=beta.binomial(1,1))
#'
#' summary(pima.cch)
#' image(pima.cch)
#'
#' # Note MCMC.iterations are set to 2500 for illustration purposes due to time
#' # limitations for running examples on CRAN servers.
#' # Please check convergence diagnostics and run longer in practice
#'
#' pima.robust = bas.glm(type ~ ., data=Pima.tr, n.models= 2^7,
#'               method="MCMC", MCMC.iterations=2500,
#'               betaprior=robust(), family=binomial(),
#'               modelprior=beta.binomial(1,1))
#'
#' pima.BIC = bas.glm(type ~ ., data=Pima.tr, n.models= 2^7,
#'               method="MCMC+BAS", train.iterations=2500,
#'               betaprior=bic.prior(), family=binomial(),
#'               modelprior=uniform())
#' # start the MCMC sampler at a given model with initial_model, a 0/1 vector
#' # with an entry for each column of the design matrix (the intercept first)
#' pima.start = bas.glm(type ~ ., data=Pima.tr, method="MCMC",
#'               MCMC.iterations=2500, betaprior=bic.prior(), family=binomial(),
#'               modelprior=uniform(),
#'               initial_model=c(1, 1, 1, 0, 0, 1, 1, 1))

#' # Poisson example
#' if(requireNamespace("glmbb", quietly=TRUE)) {
#'   data(crabs, package='glmbb')
#'   #short run for illustration
#'   crabs.bas = bas.glm(satell ~ color*spine*width + weight, data=crabs,
#'                       family=poisson(),
#'                       betaprior=EB.local(), modelprior=uniform(),
#'                       method="MCMC", n.models=2^10, MCMC.iterations=2500,
#'                       prob.rw=.95)
#'   
#'  # Gamma example
#'  if(requireNamespace("faraway", quietly=TRUE)) {
#'     data(wafer, package='faraway')
#'                       
#'     wafer_bas = bas.glm(resist~ ., data=wafer,  include.always = ~ .,
#'                         betaprior = bic.prior() ,
#'                         family = Gamma(link = "log"))
#'   }
#' }
#' @concept BMA
#' @concept variable selection
#' @family BMA functions
#' @rdname bas.glm
#' @export
bas.glm <- function(formula, family = binomial(link = "logit"),
                    data, weights, subset, contrasts=NULL, offset, na.action = "na.omit",
                    n.models = NULL,
                    betaprior = CCH(alpha = .5, beta = as.numeric(nrow(data)), s = 0),
                    modelprior = beta.binomial(1, 1),
                    initprobs = "Uniform",
                    include.always = ~1,
                    method = "MCMC",
                    update = NULL,
                    bestmodel = deprecated(),
                    initial_model = NULL,
                    prob.rw = 0.5,
                    burnin.iterations = NULL, train.iterations = NULL,
                    MCMC.iterations = NULL, thin = 1,
                    control = glm.control(), laplace = deprecated(), renormalize = deprecated(),
                    force.heredity = FALSE, GROW = deprecated(), expand = 1.25, n.models.init = 2500,
                    bigmem = FALSE, MCMC.cache = 100,
                    coefficients = TRUE,
                    postprob.method = NULL,
                    keep.first.stage = NULL,
                    bfps.model = NULL,
                    tree.prob = c("independent", "dependent"),
                    lambda = NULL, delta = 0.025,
                    estimator = deprecated()) {
  num.updates <- 10
  call <- match.call()

  if (is.character(family)) {
    family <- get(family, mode = "function", envir = parent.frame())
  }
  
  if (is.function(family)) {
    family <- family()
  }
  if (!(is.logical(coefficients) && length(coefficients) == 1 &&
        !is.na(coefficients))) {
    stop("coefficients must be TRUE or FALSE")
  }
  if (!(is.numeric(MCMC.cache) && length(MCMC.cache) == 1 &&
        !is.na(MCMC.cache) && MCMC.cache >= 0)) {
    stop("MCMC.cache must be a non-negative number (megabytes)")
  }
  # negative binomial (GitHub issue #15): MASS::negative.binomial(theta) is
  # the NB2 model with theta fixed
  family <- .as.negbin(family)

  .check.glm.family(family, c("binomial", "poisson", "quasipoisson", "Gamma",
                               "gaussian", "negbin"))
  # GitHub issues #15 and #106: families with a overdispersion parameter, the
  # dispersion or the negative binomial theta, which is integrated out
  # ("FB") or estimated by empirical Bayes ("EB").  The choice is the
  # 'bas.dispersion' component of the family (see overdispersion_families), which
  # the C code reads: "FB" by default for the overdispersion families of stats,
  # "EB" for negbin() with theta to estimate.
  has.dispersion <- family$family %in% c("Gamma", "gaussian", "quasipoisson")
  has.theta <- identical(family$family, "negbin") && is.na(family$theta)
  if (has.dispersion || has.theta) {
    if (is.null(family$bas.dispersion)) {
      family$bas.dispersion <- if (has.theta) "EB" else "FB"
    }
    family$bas.dispersion <- match.arg(family$bas.dispersion, c("FB", "EB"))
  } else {
    family$bas.dispersion <- NULL
  }

  if (missing(data)) {
    data <- environment(formula)
  }
  
  if (!inherits(modelprior, "prior")) stop("modelprior should be an object of class prior,  uniform(),  beta.binomial(), etc")

  if (!(method %in% c("BAS", "deterministic", "MCMC", "MCMC+BAS"))) {
    stop(paste("No available sampling method:", method))
  }

  # GitHub issue #42: the model used to start sampling is 'initial_model';
  # 'bestmodel' is the old name, deprecated in BAS 2.2.0.  The variable
  # bestmodel is used below.
  if (lifecycle::is_present(bestmodel)) {
    lifecycle::deprecate_soft("2.2.0", "bas.glm(bestmodel)", "bas.glm(initial_model)")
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
  if (single.model && method %in% c("MCMC", "MCMC+BAS")) {
    method <- "BAS"
    call$method <- "BAS"   # so that methods for the object use the BAS output
  }

  # the estimators of the probabilities of models, the models of the first
  # stage of MCMC+BAS (R/postprob_method.R), and the sampling probabilities
  # of its tree (as in bas.lm())
  pp <- .postprob.setup("bas.glm", method, postprob.method, estimator,
                        renormalize, keep.first.stage = keep.first.stage,
                        bfps.model = bfps.model)
  postprob.method <- pp$postprob.method
  bfps.model <- pp$bfps.model
  keep.first.stage <- pp$keep.first.stage
  q.based <- postprob.method %in% .q.postprob.methods
  if (q.based && betaprior$family == "Jeffreys") {
    stop("postprob.method = \"", postprob.method, "\" is not available with ",
         "betaprior = Jeffreys(), which drops the null model after sampling",
         call. = FALSE)
  }
  tree.prob <- match.arg(tree.prob)
  if (tree.prob == "dependent" && method != "MCMC+BAS") {
    warning("tree.prob is only used with method = \"MCMC+BAS\"; it is ignored",
            call. = FALSE)
  }
  if (!(is.numeric(thin) && length(thin) == 1 && !is.na(thin) && thin >= 1)) {
    stop("thin must be a positive integer")
  }
  

  mfall <- match.call(expand.dots = FALSE)
  m <- match(c(
    "formula", "data", "subset", "weights", "na.action",
    "etastart", "mustart", "offset"
  ), names(mfall), 0L)
  mf <- mfall[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  n.NA <- length(attr(mf, "na.action"))

  if (n.NA > 0) {
    warning(paste(
      "dropping ", as.character(n.NA),
      "rows due to missing data"
    ))
  }

  Y <- model.response(mf, type = "any")

  mt <- attr(mf, "terms")
  X <- model.matrix(mt, mf, contrasts)
  # X = model.matrix(formula, mf)
  #    Y = glm.obj$y
  #    X = glm.obj$x
  namesx <- dimnames(X)[[2]]
  namesx[1] <- "Intercept"
  p <- dim(X)[2]
  nobs <- dim(X)[1]

  if (nobs == 0) {stop("Sample size is zero; check data and subset arguments")}
  #   weights = as.vector(model.weights(mf))

  weights <- as.vector(model.weights(mf))
  if (is.null(weights)) {
    weights <- rep(1, nobs)
  }

  offset <- model.offset(mf)
  if (is.null(offset)) offset <- rep(0, nobs)

  # GitHub issue #111: observations with zero weight do not contribute to the
  # likelihood, so they are dropped for fitting and the sample size (used for
  # the degrees of freedom and for priors that depend on n, such as BIC,
  # robust and hyper-g/n) is the number of observations with positive
  # weights, as in glm().  All observations are kept in the object (X, Y,
  # weights, offset) so that fitted values are available for every
  # observation.
  if (any(is.na(weights)) || any(weights < 0)) {
    stop("missing or negative weights not allowed")
  }
  Yorg <- Y
  Xorg <- X
  weights.org <- weights
  offset.org <- offset
  positive <- weights > 0
  if (!any(positive)) {
    stop("all weights are zero")
  }
  if (!all(positive)) {
    Y <- if (is.matrix(Y)) Y[positive, , drop = FALSE] else Y[positive]
    X <- X[positive, , drop = FALSE]
    weights <- weights[positive]
    offset <- offset[positive]
    nobs <- sum(positive)
  }

  # null model with the same weights and offset as the other models
  # (GitHub issue #112); previously the weights were omitted, so that R2 and
  # loglik_null were unweighted
  # (for the negative binomial with theta estimated, the MLE of the mean of
  # the null model is the Poisson MLE, and theta is estimated below)
  null.model <- glm(Y ~ 1,
                    offset = offset,
                    weights = weights,
                    family = if (identical(family$family, "negbin") &&
                                 is.na(family$theta)) poisson() else family)

  null.deviance <- null.model$deviance
  # log-likelihood of the null model on the same scale as the
  # log-likelihoods computed in C for the other models (issue #112);
  # previously -0.5 * null.deviance, which is the log-likelihood only for a
  # binary response
  loglik_null <- .glm.loglik(Y, weights, null.model$fitted.values,
                             null.deviance, family)
  if (identical(family$family, "negbin")) {
    null.deviance <- attr(loglik_null, "deviance")
    loglik_null <- as.numeric(loglik_null)
  }
 



  if (!is.numeric(initprobs)) {
    if (nobs <= p && initprobs == "eplogp") {
      stop(
        "Full model is not full rank so cannot use the eplogp bound to create starting sampling probabilities, perhpas use 'marg-eplogp' for fiting marginal models\n"
      )
    }
    initprobs <- switch(
      initprobs,
      "eplogp" = eplogprob(glm(Y ~ X - 1,
                               family = family, weights = weights,
                               offset = offset)),
      # correlations with a numeric response: a factor gave an error in
      # cor(); for a two column binomial response, the proportions
      "marg-eplogp" = eplogprob.marg(
        if (is.factor(Y)) as.numeric(Y != levels(Y)[1])
        else if (is.matrix(Y)) Y[, 1] / pmax(rowSums(Y), 1)
        else as.numeric(Y), X),
      "uniform" = c(1.0, rep(.5, p - 1)),
      "Uniform" = c(1.0, rep(.5, p - 1))
    )
  }
  if (length(initprobs) == (p - 1)) {
    initprobs <- c(1.0, initprobs)
  }

  # set up variables to always include
  keep <- 1
  if ("include.always" %in% names(mfall)) {
    minc <- match(c("include.always", "data", "subset"), names(mfall), 0L)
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

  parents <- matrix(1, 1, 1)
  # not implemented for the deterministic (top k) search (GitHub issue #20);
  # MCMC+BAS keeps the constraint in the updates of the tree
  if (force.heredity && method == "deterministic") {
    warning("force.heredity is not implemented for method = 'deterministic' ",
            "and is ignored")
    force.heredity <- FALSE
  }
  if (force.heredity) {
    parents <- make.parents.of.interactions(mf, data)

    # check to see if really necessary
    if (sum(parents) == nrow(parents)) {
      parents <- matrix(1, 1, 1)
      force.heredity <- FALSE
    }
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
  }

  prob <- normalize.initprobs.lm(initprobs, p)

  if (is.null(bestmodel)) {
    #    bestmodel = as.integer(initprobs)
    bestmodel <- c(1, rep(0, p - 1))
  }
  bestmodel[keep] <- 1
  if (force.heredity) {
    update <- NULL # do not update tree  FIXME LATER
    if (prob.heredity(bestmodel, parents) == 0) {
      warning("initial_model violates heredity conditions; resetting to null model.  Please check include.always and initial_model")
      bestmodel <- c(1, rep(0, p - 1))
    }
#    initprobs <- c(1, seq(.95, .55, length = (p - 1))) # keep same order
  }

  bestmodel <- as.integer(bestmodel)


  if (lifecycle::is_present(GROW)) {
    lifecycle::deprecate_soft("2.2.0", "bas.glm(GROW)",
                              details = "The output vectors are always growable.")
  }
  

  if (is.null(n.models)) {
    n.models <- min(2^p, 2^16)
    if (method == "MCMC")  n.models = min(n.models, n.models.init) 
    # FIXME add n.models.init as argument rather than specify here
  }
  if (force.heredity) {
    # the number of models that satisfy the heredity constraint, with the
    # terms always included, at most n.models
    n.models <- count.heredity.parents(parents, keep, n.models)
  }
  if (is.null(MCMC.iterations)) {
    MCMC.iterations <- as.integer(p * 1000)
  }
  if (is.null(burnin.iterations)){
    burnin.iterations <- as.integer(p * 25)
  }
  # the iterations of the MCMC stage of MCMC+BAS, after the burnin, that
  # estimate the inclusion probabilities from which the BAS stage samples
  if (method == "MCMC+BAS") {
    if (is.null(train.iterations)) train.iterations <- n.models
    # the independent tree may skip the training (BAS); the dependent tree
    # is estimated from it
    min.train <- if (tree.prob == "independent") 0 else 1
    if (!(is.numeric(train.iterations) && length(train.iterations) == 1 &&
          !is.na(train.iterations) && train.iterations >= min.train)) {
      stop(if (min.train == 0) "train.iterations must be a non-negative integer" else
        "train.iterations must be a positive integer with method = \"MCMC+BAS\" and tree.prob = \"dependent\"")
    }
    train.iterations <- as.integer(min(train.iterations, .Machine$integer.max))
  } else {
    if (!is.null(train.iterations)) {
      warning("train.iterations is only used with method = \"MCMC+BAS\"; it is ignored",
              call. = FALSE)
    }
    train.iterations <- 0L
  }
  # maximum size of the output for the MCMC samplers: each iteration adds
  # at most one new model to bestmodel, and there are at most 2^p models
  n.models.max <- if (single.model) 1L else
    as.integer(min(2^p, as.numeric(burnin.iterations) + as.numeric(MCMC.iterations) + 1,
                   .Machine$integer.max))
  
  
  n.models <- as.integer(normalize.n.models(n.models, p, prob, method, bigmem))

  modelprior <- normalize.modelprior(modelprior, p)


  # MCMC+BAS without the models of the first stage: the BAS stage samples
  # n.models models, after at most burnin + train + 1 models of the MCMC
  # stage (and at most 2^p in all, as the BAS stage may draw those again)
  n.alloc <- if (method == "MCMC+BAS" && !keep.first.stage) {
    as.integer(min(as.numeric(n.models) + as.numeric(burnin.iterations) +
                     as.numeric(train.iterations) + 1, 2^p, .Machine$integer.max))
  } else n.models
  modeldim <- as.integer(rep(0, n.alloc))





  #print(MCMC.iterations)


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





  #  check on priors
  
  if (lifecycle::is_present(laplace)) {
    lifecycle::deprecate_soft(
      "2.2.0", "bas.glm(laplace)",
      details = paste(
        "The integrals over g are now computed accurately by a series or",
        "numerical integration, which is as fast as the Laplace",
        "approximation, so `laplace` is ignored."
      )
    )
  }
  laplace <- FALSE

  if (!inherits(betaprior, "prior")) stop("prior on coeeficients must be an object of type 'prior'")
  

  betaprior$hyper.parameters$loglik_null <- loglik_null
  #  	browser()

  if (betaprior$family %in% c("ridge_fixed", "ridge_half_cauchy", "ridge_hyper_g")) {
    stop("the ridge priors are available only in bas.lm()")
  }
  if (betaprior$family == "BIC" & is.null(betaprior$n)) {
    betaprior <- bic.prior(as.numeric(nobs))
  }


  if (betaprior$family == "hyper-g/n" & is.null(betaprior$n)) {
    betaprior$hyper.parameters$theta <- 1 / nobs
    betaprior$n <- nobs
  }
  if (betaprior$family == "robust" & is.null(betaprior$n)) betaprior <- robust(as.numeric(nobs))

  if (betaprior$family == "intrinsic" & is.null(betaprior$n)) {
      betaprior$hyper.parameters$n <- as.numeric(nobs)
  }

  if (betaprior$family == "betaprime" & is.null(betaprior$hyper.parameters$n)) {
    betaprior$hyper.parameters$n <- as.numeric(nobs)
  }
  # the C code reads the hyperparameters as doubles; previously integer
  # values, such as CCH(0.5, nrow(data)), gave the error "REAL() can only be
  # applied to a 'numeric', not a 'integer'"
  betaprior$hyper.parameters <- lapply(
    betaprior$hyper.parameters,
    function(x) if (is.integer(x)) as.numeric(x) else x
  )

  # call this to coerce response as needed for glm
 
  y = Y
  etastart <- mustart <- start <- NULL  # used by gaussian()$initialize
  eval(family$initialize)
  storage.mode(y) <- "double"
  # response and prior weights for all observations, coerced in the same
  # way, to store in the object (issue #111)
  if (all(positive)) {
    y.all <- y
    weights.all <- weights
  } else {
    coerced <- local({
      y <- Yorg
      weights <- weights.org
      nobs <- length(weights)
      etastart <- mustart <- start <- NULL  # used by gaussian()$initialize
      eval(family$initialize)
      storage.mode(y) <- "double"
      list(y = y, weights = weights)
    })
    y.all <- coerced$y
    weights.all <- coerced$weights
  }
  
  # with coefficients = FALSE the samplers do not store the MLEs and their
  # standard errors (GitHub issue #20); restored on exit, also on an error
  old.store <- .Call(C_set_store_coef, coefficients)
  on.exit(.Call(C_set_store_coef, old.store), add = TRUE)
  result <- switch(method,
    "MCMC" = .Call(C_glm_mcmc_grow,
                   RY = y, X = X,
                   Roffset = as.numeric(offset),
                   Rweights = as.numeric(weights),
                   Rprobinit = prob,
                   RnModels = as.integer(n.models),
                   modelprior = modelprior,
                   betaprior = betaprior,
                   Rbestmodel = bestmodel,
                   plocal = as.numeric(1.0 - prob.rw),
                   BURNIN_Iterations = as.integer(burnin.iterations),
                   MCMC_Iteration = as.integer(MCMC.iterations),
                   Rthin = as.integer(thin),
                   family = family, Rcontrol = control,
                   Rlaplace = as.integer(laplace),
                   Rparents = parents, Rexpand = as.numeric(expand),
                   RnModelsMax = as.integer(n.models.max),
                   RcacheMB = as.numeric(MCMC.cache)
    ),
    "BAS" = .Call(C_glm_sampleworep_grow,
      RY = y, X = X,
      Roffset = as.numeric(offset),
      Rweights = as.numeric(weights),
      Rprobinit = prob,
      RnModels = as.integer(n.models),
      modelprior = modelprior,
      betaprior = betaprior,
      Rbestmodel = bestmodel,
      plocal = as.numeric(1.0 - prob.rw),
      family = family, Rcontrol = control,
      Rupdate = as.integer(update),
      Rlaplace = as.integer(laplace),
      Rparents = parents
    ),
    "MCMC+BAS" = .Call(C_glm_mcmcbas,
      RY = y,
      X = X,
      Roffset = as.numeric(offset),
      Rweights = as.numeric(weights),
      Rprobinit = prob,
      Rmodeldim = modeldim,
      modelprior = modelprior,
      betaprior = betaprior,
      Rbestmodel = bestmodel,
      plocal = as.numeric(1.0 - prob.rw),
      BURNIN_Iterations = as.integer(burnin.iterations),
      TRAIN_Iterations = as.integer(train.iterations),
      family = family, Rcontrol = control,
      Rupdate = as.integer(update), Rlaplace = as.integer(laplace),
      Rparents = parents, RcacheMB = as.numeric(MCMC.cache),
      Rthin = as.integer(thin),
      LAMBDA = as.numeric(if (is.null(lambda)) 0.0 else lambda), # 0: p + 2 in C
      DELTA = as.numeric(delta),
      RFPS = as.integer(pp$code),
      Rtreeprob = as.integer(tree.prob == "dependent"),
      Rdrop = as.integer(!keep.first.stage),
      RnStage2 = as.integer(n.models)
    ),
    "deterministic" = .Call(C_glm_deterministic,
      RY = y, X = X,
      Roffset = as.numeric(offset),
      Rweights = as.numeric(weights),
      Rprobinit = prob,
      Rmodeldim = modeldim,
      modelprior = modelprior,
      betaprior = betaprior,
      family = family,
      Rcontrol = control,
      Rlaplace = as.integer(laplace)
    )
  )


  if (!coefficients) {
    result$mle <- NULL
    result$mle.se <- NULL
  }
  # to compute the coefficients again when they are not stored (refit.R)
  result$fit.control <- list(control = control, laplace = laplace)
  result$namesx <- namesx
  result$n <- nrow(X)
  result$modelprior <- modelprior
  result$probne0[keep]  <- 1.0
  result$probne0.RN <- result$probne0
  result$postprobs.RN <- result$postprobs
  result$family <- family
  result$betaprior <- betaprior
  result$modelprior <- modelprior

  result$n.models <- length(result$postprobs)
  # the estimators with q (NULL otherwise)
  for (comp in c("postprobs.bma", "logC", "missing.mass", "Pq")) {
    if (comp %in% names(result) && is.null(result[[comp]])) result[[comp]] <- NULL
  }
  result$postprob.method <- postprob.method
  result$bfps.model <- bfps.model
  if (method == "MCMC+BAS") result$keep.first.stage <- keep.first.stage
  if (method == "MCMC+BAS") result$tree.prob <- tree.prob
  result$include.always <- keep
  # for summaries by term under force.heredity (term.groups(), summary.R)
  if (force.heredity) {
    result$parents <- parents
    result$assign <- attr(Xorg, "assign")
  }


  # the C code returns the dispersion in the R2 component (GitHub issue
  # #106): the posterior mean of the dispersion for each model, its EB
  # estimate, or, for AIC, BIC and the test-based Bayes factors, the moment
  # estimate; NULL for the binomial and Poisson families
  result$dispersion <- if (has.dispersion) result$R2 else NULL
  # for the negative binomial the same component carries theta, fixed or
  # estimated for each model (GitHub issue #15)
  result$theta <- if (identical(family$family, "negbin")) result$R2 else NULL

  df <- rep(nobs - 1, result$n.models)

  if (betaprior$class == "IC") df <- df - result$size + 1
  
  result$df <- df
  result$R2 <- 1.0 - result$deviance/null.deviance
  result$n.vars <- p
  # all observations, including any with zero weight (issue #111)
  result$Y <- y.all
  result$X <- Xorg
  result$weights <- weights.all
  # offset is needed to recover the IRLS weights in predict (issue #52)
  result$offset <- as.numeric(offset.org)
  result$call <- call
  result$terms <- mt
  # from the model matrix before centering or subsetting, which drop the
  # attribute: predictions with newdata used the default contrasts
  result$contrasts <- attr(Xorg, "contrasts")
  result$xlevels <- .getXlevels(mt, mf)
  result$model <- mf

  # the C code returns the log prior probabilities of the models, as the
  # probabilities underflow to 0 for large p (2^-p for the uniform prior)
  result$logprior <- result$priorprobs
  result$priorprobs <- exp(result$logprior)

  # drop null model if it is present
  if (betaprior$family == "Jeffreys" & (min(result$size) == 1)) result <- .drop.null.bas(result)
  
  # github issue #74. drop models with zero prior probability
  
  drop.models = is.finite(result$logprior)
  if (any(!drop.models)) {
    
    result$mle = result$mle[drop.models]
    result$mle.se = result$mle.se[drop.models]
    result$mse = result$mse[drop.models]
    result$which = result$which[drop.models]
    result$freq = result$freq[drop.models]
    result$shrinkage = result$shrinkage[drop.models]
    result$R2 = result$R2[drop.models]
    if (!is.null(result$dispersion)) result$dispersion = result$dispersion[drop.models]
    if (!is.null(result$theta)) result$theta = result$theta[drop.models]
    result$logmarg = result$logmarg[drop.models]
    result$df = result$df[drop.models]
    result$size = result$size[drop.models]
    result$Q = result$Q[drop.models]
    # (deviance and intercept were not subset, so that the intercepts of
    # the models after a dropped one were shifted)
    result$deviance = result$deviance[drop.models]
    result$intercept = result$intercept[drop.models]
    result$rank = result$rank[drop.models]
    result$sampleprobs = result$sampleprobs[drop.models]
    result$postprobs = result$postprobs[subset = drop.models]
    result$postprobs.RN = result$postprobs.RN[subset = drop.models]
    result$priorprobs = result$priorprobs[subset = drop.models]
    result$logprior = result$logprior[subset = drop.models]
    if (!is.null(result$postprobs.bma)) {
      result$postprobs.bma = result$postprobs.bma[subset = drop.models]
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

  if (method == "MCMC") {
    # MCMC.iterations = 0: the burnin is not counted, so there are no
    # frequencies to estimate the probabilities from; they are from the
    # marginal likelihoods of the models visited (normalize.ML)
    use.freq <- postprob.method == "MC.freq"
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

  class(result) <- c("basglm", "bas")
  return(result)
}

# the families and links implemented in C (family.c)
.check.glm.family <- function(family, families) {
  if (!(family$family %in% families)) {
    stop(paste("family ", family$family, "not implemented"))
  }
  links <- c(binomial = "logit", poisson = "log", quasipoisson = "log",
             negbin = "log", Gamma = "log", gaussian = "identity")
  if (family$link != links[[family$family]]) {
    stop("Only ", links[[family$family]], " link is implemented for ",
         family$family, " family currently")
  }
  invisible(family)
}

# log-likelihood of the negative binomial (NB2) at theta, or maximized over
# theta if theta is NA, with the deviance and theta as attributes
.negbin.loglik <- function(y, w, mu, theta) {
  ll <- function(th) sum(w * stats::dnbinom(y, size = th, mu = mu, log = TRUE))
  if (is.na(theta)) {
    opt <- stats::optimize(function(lt) ll(exp(lt)), c(log(1e-3), log(1e6)),
                           maximum = TRUE, tol = 1e-8)
    theta <- exp(opt$maximum)
  }
  dev <- sum(.negbin.dev.resids(y, mu, w, theta))
  structure(ll(theta), deviance = dev, theta = theta)
}

.negbin.dev.resids <- function(y, mu, wt, theta) {
  2 * wt * (y * log(pmax(1, y) / mu) -
              (y + theta) * log((y + theta) / (mu + theta)))
}

# MASS::negative.binomial(theta) becomes the NB2 family with theta fixed
.as.negbin <- function(family) {
  if (is.character(family$family) &&
      grepl("^Negative Binomial\\(", family$family)) {
    if (!identical(family$link, "log")) {
      stop("only the log link is implemented for the negative binomial")
    }
    theta <- get(".Theta", envir = environment(family$variance))
    family <- .negbin.family(as.numeric(theta))
  }
  family
}

# variance function of a family, with theta for the negative binomial (a
# vector of theta for each row of mu if mu is a matrix with a row for each
# model)
.family.variance <- function(family, mu, theta = NULL) {
  if (identical(family$family, "negbin")) {
    if (is.matrix(mu) && length(theta) == nrow(mu)) {
      return(mu + sweep(mu^2, 1, theta, "/"))
    }
    return(mu + mu^2 / theta)
  }
  family$variance(mu)
}

# Drop the null model from Jeffrey's prior

.drop.null.bas <- function(object) {
  n.models <- object$n.models


    p <- object$size
    drop <- (1:n.models)[p == 1]
    logmarg <- object$logmarg[-drop]
    logprior <- .logprior(object)[-drop]

    postprobs <- .renormalize.postprobs(logmarg, logprior)
    which <- which.matrix(object$which[-drop], object$n.var)

    object$probne0 <- as.vector(postprobs %*% which)
    object$postprobs <- postprobs

    method <- eval(object$call$method)
    if (method == "MCMC+BAS" | method == "MCMC") {
      object$freq <- object$freq[-drop]
      object$probne0.MCMC <- as.vector(object$freq %*% which)/sum(object$freq)
    }

    object$logprior <- logprior
    object$priorprobs <- exp(logprior)
    if (!is.null(object$sampleprobs)) object$sampleprobs <- object$sampleprobs[-drop]
    object$which <- object$which[-drop]
    object$logmarg <- logmarg
    object$deviance <- object$deviance[-drop]
    object$intercept <- object$intercept[-drop]
    object$size <- object$size[-drop]
    object$Q <- object$Q[-drop]
    object$R2 <- object$R2[-drop]
    if (!is.null(object$dispersion)) object$dispersion <- object$dispersion[-drop]
    if (!is.null(object$theta)) object$theta <- object$theta[-drop]
    object$mle <- object$mle[-drop]
    object$mle.se <- object$mle.se[-drop]
    object$shrinkage <- object$shrinkage[-drop]
    object$n.models <- n.models - 1
    object$df <- object$df[-drop]
  return(object)
}

# log prior probabilities of the models of a bas object (objects from versions
# before they were kept have only the probabilities, which may underflow)
.logprior <- function(object) {
  if (!is.null(object$logprior)) object$logprior else log(object$priorprobs)
}

.renormalize.postprobs <- function(logmarg, logprior) {
  probs <- logmarg + logprior
  probs <- exp(probs - max(probs[is.finite(probs)]))
  probs <- probs / sum(probs)
  return(probs)
}


# Log-likelihood of a GLM with fitted means mu, computed as in the C
# functions binomial_loglik, poisson_loglik and gamma_loglik in family.c, so
# that it is comparable with the log-likelihoods of the models fit in C
# (GitHub issue #112).  Y and weights are coerced by the family's initialize
# expression as in bas.glm (e.g. a binomial matrix response becomes
# proportions with the number of trials in the weights).
.glm.loglik <- function(Y, weights, mu, deviance, family) {
  coerced <- local({
    y <- Y
    nobs <- length(weights)
    etastart <- mustart <- start <- NULL  # used by gaussian()$initialize
    eval(family$initialize)
    list(y = as.double(y), weights = weights)
  })
  y <- coerced$y
  w <- coerced$weights
  switch(family$family,
    binomial = sum(w * (y * log(mu / (1 - mu)) + log(1 - mu))),
    poisson = sum(w * stats::dpois(y, mu, log = TRUE)),
    # the extended quasi-likelihood, as quasipoisson_loglik in family.c
    quasipoisson = {
      disp <- deviance / sum(w)
      sum(-0.5 * log(2 * pi * disp * (y + 1 / 6) / w)) - deviance / (2 * disp)
    },
    # as in gamma_loglik in family.c and the aic function of Gamma(), with
    # dispersion deviance / sum(w) (GitHub issue #113)
    Gamma = {
      disp <- deviance / sum(w)
      sum(w * stats::dgamma(y, shape = 1 / disp, scale = mu * disp,
                            log = TRUE))
    },
    # as negbin_loglik in family.c; theta is estimated by maximum likelihood
    # if it is not fixed, and the deviance at theta is returned as an
    # attribute
    negbin = .negbin.loglik(y, w, mu, family$theta),
    # as in gaussian_loglik in family.c
    gaussian = {
      disp <- deviance / sum(w)
      sum(stats::dnorm(y, mu, sqrt(disp / w), log = TRUE))
    },
    -0.5 * deviance # nocov (bas.glm() checks the family)
  )
}
