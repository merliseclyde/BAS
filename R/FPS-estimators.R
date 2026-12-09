# FPS Estimators
#
# Reference implementations in R of the estimators of the posterior
# probabilities of models from a sample of models, computed in C by
# compute_FPS_estimates() (src/model_probabilities.c); used to check the C
# code in the tests.  See the postprob.method and bfps.model arguments of
# bas.lm().

# log(sum(exp(x))) without overflow
.log.sum.exp <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(-Inf)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

# log(1 - exp(x)), x < 0
.log1mexp <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))

# log of the size 1 - exp(-tau q) of bfps.model$size = "pi"
.log.size.pi <- function(logtau, logq) {
  lt <- logtau + logq
  ifelse(lt < -32, lt, .log1mexp(-exp(lt)))
}

# log tau with sum_S (1 - exp(-tau q)) + tau R = n: the root is in
# [n, n / R] (the left side is at most tau)
.solve.log.tau <- function(logq, R) {
  n <- length(logq)
  f <- function(lt) sum(exp(.log.size.pi(lt, logq))) + exp(lt) * R - n
  lo <- log(n)
  hi <- log(n) - log(R)
  if (hi - lo < 1e-13) return(lo)
  uniroot(f, c(lo, hi), tol = 1e-13)$root
}

# estimator: "HT", "HH" or "BFPS" (postprob.method of bas.lm()), with
# bfps.model variance ("Basu" or "GS") and size ("q" or "pi");
# logq: log probability of drawing each model (-Inf if not drawn);
# n.draws: the number of draws T (HT, HH); Pq: the marginals
# P_q(gamma_j = 1) of the proposal.  Returns the model probabilities
# (postprobs), the BMA weights (postprobs.bma, for BFPS), the marginal
# inclusion probabilities (probne0), log C and the missing mass.  The
# models are those drawn from q (S, logq finite).
.fps.estimates <- function(estimator, logmarg, logprior, logq, freq,
                           which, p, n.draws, Pq, variance = "Basu",
                           size = "q") {
  G <- which.matrix(which, p)
  lw <- logmarg + logprior
  S <- is.finite(logq) & is.finite(lw)
  n <- sum(S)
  lw.S <- lw[S]
  lq <- logq[S]
  logSm <- .log.sum.exp(lw.S)
  postprobs <- bma <- rep(0, length(lw))
  if (estimator %in% c("HT", "HH")) {
    if (estimator == "HT") {
      log.pi <- ifelse(lq + log(n.draws) < -32, lq + log(n.draws),
                       log(-expm1(n.draws * log1p(-exp(lq)))))
      lwt <- lw.S - log.pi
      logC <- .log.sum.exp(lwt)
    } else {
      lwt <- log(freq[S]) + lw.S - lq
      logC <- .log.sum.exp(lwt) - log(n.draws)
    }
    postprobs[S] <- exp(lwt - .log.sum.exp(lwt))
    return(list(postprobs = postprobs, postprobs.bma = NULL,
                probne0 = pmin(1, as.vector(postprobs %*% G)), logC = logC,
                missing.mass = -expm1(logSm - logC)))
  }
  # BFPS: m = x beta + x e, var(e) = sigma^2 / v; the unsampled total of
  # x is s R
  R <- max(0, 1 - sum(exp(lq)))
  gs <- variance == "GS"
  logs <- 0
  if (size == "q") {
    lx <- lq
    lv <- if (gs) .log1mexp(lq) else rep(0, n)
  } else if (R > 0) {
    logs <- .solve.log.tau(lq, R)
    lx <- .log.size.pi(logs, lq)
    lv <- if (gs) -exp(logs + lq) else rep(0, n)
  } else {
    lx <- rep(0, n)
    lv <- if (gs) rep(-Inf, n) else rep(0, n)
  }
  logV <- .log.sum.exp(lv)
  logB <- .log.sum.exp(lv + lw.S - lx) - logV
  logX <- if (R > 0) logs + log(R) else -Inf
  extra <- R > 0 && is.finite(logV)
  logC <- if (extra) .log.sum.exp(c(logSm, logX + logB)) else logSm
  postprobs[S] <- exp(lw.S - logC)
  bma[S] <- postprobs[S] +
    if (extra) exp(logX + lv - logV + lw.S - lx - logC) else 0
  # PIPs: stratified by gamma_j
  GS <- G[S, , drop = FALSE] == 1
  q <- exp(lq)
  probne0 <- vapply(seq_len(p), function(j) {
    g <- GS[, j]
    b <- function(k) if (any(k)) .log.sum.exp((lv + lw.S - lx)[k]) - .log.sum.exp(lv[k]) else logB
    b1 <- b(g)
    b0 <- b(!g)
    R1 <- min(max(0, Pq[j] - sum(q[g])), R)
    R0 <- R - R1
    lnum <- .log.sum.exp(c(lw.S[g], if (R1 > 0 && is.finite(b1)) logs + log(R1) + b1))
    lden <- .log.sum.exp(c(lnum, lw.S[!g], if (R0 > 0 && is.finite(b0)) logs + log(R0) + b0))
    if (is.finite(lnum)) exp(lnum - lden) else 0
  }, 0)
  list(postprobs = postprobs, postprobs.bma = bma, probne0 = probne0,
       logC = logC, missing.mass = -expm1(logSm - logC))
}
