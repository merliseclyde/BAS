# FPS Estimators
#
# Reference implementations in R of the estimators of the posterior
# probabilities of models from a sample of models, computed in C by
# compute_FPS_estimates() (src/model_probabilities.c); used to check the C
# code in the tests.  See the estimator argument of bas.lm().

compute_sample_probs_Bayes_HT = function(object) {
  models <- which.matrix(object$which, object$n.vars)
  probs <- object$probne0
  exp(models %*% log(probs) + (1 - models)%*% log(1 - probs))
}

# log(sum(exp(x))) without overflow
.log.sum.exp <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

# estimator: "HT", "HH", "Bayes_HT", "Bayes_Basu" (as in bas.lm());
# logq: log probability of drawing each model (-Inf if not drawn);
# n.draws: the number of draws T; Pq: the marginals P_q(gamma_j = 1) of
# the proposal.  Returns the model probabilities (postprobs), the BMA
# weights (postprobs.bma, for the Bayes estimators), the marginal
# inclusion probabilities (probne0), log C and the missing mass.
# kfixed: the first kfixed models are a certainty stratum (the models
# visited in the MCMC stage of MCMC+BAS), which were not drawn from q: they
# are in the sums over the sample but not in the means of m / q of
# Bayes_Basu.
.fps.estimates <- function(estimator, logmarg, logprior, logq, freq,
                           which, p, n.draws, Pq, kfixed = 0) {
  G <- which.matrix(which, p)
  lw <- logmarg + logprior
  S <- is.finite(logq) & is.finite(lw)
  n <- sum(S)
  lw.S <- lw[S]
  lq <- logq[S]
  # the models drawn from q (all, if none are)
  D <- (seq_along(lw) > kfixed)[S]
  if (!any(D)) D[] <- TRUE
  nb <- sum(D)
  logSm <- .log.sum.exp(lw.S)
  log.pi <- ifelse(lq + log(n.draws) < -32, lq + log(n.draws),
                   log(-expm1(n.draws * log1p(-exp(lq)))))
  postprobs <- bma <- rep(0, length(lw))
  if (estimator %in% c("HT", "Bayes_HT")) {
    lwt <- lw.S - log.pi
    logC <- .log.sum.exp(lwt)
    w <- exp(lwt - logC)
  } else if (estimator == "HH") {
    lwt <- log(freq[S]) + lw.S - lq
    logW <- .log.sum.exp(lwt)
    logC <- logW - log(n.draws)
    w <- exp(lwt - logW)
  } else {
    logB <- .log.sum.exp((lw.S - lq)[D]) - log(nb)
    rem <- max(0, 1 - sum(exp(lq)))
    logC <- if (rem > 0) .log.sum.exp(c(logSm, logB + log(rem))) else logSm
    w <- exp(lw.S - logC) +
      if (rem > 0) D * exp(lw.S - lq - log(nb) + log(rem) - logC) else 0
  }
  if (estimator %in% c("HT", "HH")) {
    postprobs[S] <- w
    probne0 <- pmin(1, as.vector(postprobs %*% G))
  } else {
    postprobs[S] <- exp(lw.S - logC)
    bma[S] <- w
    if (estimator == "Bayes_HT") {
      probne0 <- pmin(1, as.vector(bma %*% G))
    } else {
      # stratified by gamma_j
      GS <- G[S, , drop = FALSE] == 1
      q <- exp(lq)
      logB.all <- logB
      probne0 <- vapply(seq_len(p), function(j) {
        g <- GS[, j]
        b1 <- if (any(g & D)) .log.sum.exp((lw.S - lq)[g & D]) - log(sum(g & D)) else logB.all
        b0 <- if (any(!g & D)) .log.sum.exp((lw.S - lq)[!g & D]) - log(sum(!g & D)) else logB.all
        rem <- max(0, 1 - sum(q))
        R1 <- min(max(0, Pq[j] - sum(q[g])), rem)
        R0 <- rem - R1
        lnum <- .log.sum.exp(c(lw.S[g], if (R1 > 0) b1 + log(R1)))
        lden <- .log.sum.exp(c(lnum, lw.S[!g], if (R0 > 0) b0 + log(R0)))
        if (is.finite(lnum)) exp(lnum - lden) else 0
      }, 0)
    }
  }
  list(postprobs = postprobs,
       postprobs.bma = if (estimator %in% c("Bayes_HT", "Bayes_Basu")) bma,
       probne0 = probne0, logC = logC, missing.mass = -expm1(logSm - logC))
}
