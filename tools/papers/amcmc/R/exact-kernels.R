# Exact transition matrices of model-space samplers on small problems
# (p <= 10): ASI (product proposal), the independence sampler of AMCMC
# (dependent Bernoulli proposal), and the coupled dependent-Bernoulli
# proposals of the paper, all as one construction: a sequential coupling of
# the conditionals of a proposal distribution q, accepted with the ratio of
# the weights w = pi / q (the kernels are q-reversible).
#
# States are the 2^p models, gamma_j = bit (p - j) of the index s, so that
# variable 1 is the most significant bit.  Everything is exact: stationary
# distribution, spectral gap, ESJD, and asymptotic variances (from the
# fundamental matrix), so no ESS estimation is needed.

all_models <- function(p) {
  G <- as.matrix(expand.grid(rep(list(0:1), p)))[, p:1, drop = FALSE]
  dimnames(G) <- NULL
  G
}

model_index <- function(G) drop(G %*% 2^((ncol(G) - 1):0)) + 1

# The posterior over all 2^p models of bas.lm (enumeration), without the
# intercept; ... is passed to bas.lm (prior, modelprior).
enum_posterior <- function(formula, data, ...) {
  fit <- BAS::bas.lm(formula, data = data, method = "BAS", n.models = 2^20, ...)
  p <- fit$n.vars - 1
  stopifnot(fit$n.models == 2^p)
  W <- BAS::which.matrix(fit$which, fit$n.vars)[, -1, drop = FALSE]
  lp <- fit$logmarg + fit$logprior
  post <- numeric(2^p)
  post[model_index(W)] <- exp(lp - max(lp))
  list(post = post / sum(post), G = all_models(p), names = fit$namesx[-1])
}

# A target given directly by its (unnormalized) log probabilities.
make_target <- function(logpost) {
  p <- log2(length(logpost))
  w <- exp(logpost - max(logpost))
  list(post = w / sum(w), G = all_models(p), names = paste0("x", 1:p))
}

pips <- function(tg) drop(crossprod(tg$G, tg$post))

# The dependent Bernoulli proposal of AMCMC with the moments of the target
# (the population version of its training stage): for the k-th variable in
# 'order', P(gamma_k = 1 | gamma_<k) = mu_k + beta_k'(gamma_<k - mu_<k), the
# linear regression of gamma_k on the variables before it, clipped to
# [delta, 1 - delta].  With independent = TRUE, the product of the PIPs
# (ASI's proposal family), with ASI's floor kappa.  Returns, for every state
# s and variable k, the conditional probability given the prefix of s
# (P1[s, k]), and log q.
proposal_q <- function(tg, order = NULL, delta = 0.025, independent = FALSE,
                       kappa = 0.001) {
  G <- tg$G
  p <- ncol(G)
  mu <- pips(tg)
  if (is.null(order)) order <- order(-abs(qlogis(pmin(pmax(mu, 1e-12), 1 - 1e-12))))
  P1 <- matrix(0, nrow(G), p)
  if (independent) {
    pt <- kappa + (1 - 2 * kappa) * mu
    for (k in 1:p) P1[, k] <- pt[k]
  } else {
    S <- crossprod(G * sqrt(tg$post)) - tcrossprod(mu)
    for (r in seq_along(order)) {
      k <- order[r]
      pr <- rep(mu[k], nrow(G))
      if (r > 1) {
        b <- order[1:(r - 1)]
        beta <- solve(S[b, b, drop = FALSE] + 1e-10 * diag(length(b)), S[b, k])
        pr <- pr + drop(sweep(G[, b, drop = FALSE], 2, mu[b]) %*% beta)
      }
      P1[, k] <- pmin(pmax(pr, delta), 1 - delta)
    }
  }
  logq <- rowSums(log(ifelse(G == 1, P1, 1 - P1)))
  list(P1 = P1, logq = logq, order = order)
}

# The proposal kernel: the coupling, for each variable, of
# Bern(P1[s, k]) and Bern(P1[t, k]), a mixture of the comonotone (C),
# independent (I) and counter-monotone (A, antithetic) couplings with
# weights 'mix' = c(C, I, A); K(s, t) = prod_k J_k(g_sk, g_tk) / q_k(g_sk).
# With a product q, mix = c(1 - zeta, 0, zeta) is ASI's line-segment
# proposal and c(0, 1, 0) the independent proposal; with a dependent q,
# c(0, 1, 0) is the independence sampler of AMCMC.
proposal_kernel <- function(tg, q, mix = c(0, 1, 0)) {
  G <- tg$G
  N <- nrow(G)
  K <- matrix(1, N, N)
  for (k in seq_len(ncol(G))) {
    pa <- matrix(q$P1[, k], N, N)
    pb <- t(pa)
    x <- matrix(G[, k], N, N)
    y <- t(x)
    j10 <- mix[1] * pmax(0, pa - pb) + mix[2] * pa * (1 - pb) + mix[3] * pmin(pa, 1 - pb)
    j01 <- mix[1] * pmax(0, pb - pa) + mix[2] * (1 - pa) * pb + mix[3] * pmin(1 - pa, pb)
    j11 <- pa - j10
    j00 <- 1 - pa - j01
    J <- ifelse(x == 1, ifelse(y == 1, j11, j10), ifelse(y == 1, j01, j00))
    K <- K * J / ifelse(x == 1, pa, 1 - pa)
  }
  K
}

# Metropolis-Hastings with target tg$post: K is q-reversible, so the
# acceptance probability is min(1, w(t) / w(s)), w = pi / q.
mh_kernel <- function(tg, q, K) {
  stopifnot(max(abs(rowSums(K) - 1)) < 1e-10)
  Fq <- exp(q$logq) * K
  stopifnot(max(abs(Fq - t(Fq))) < 1e-12)          # q-reversible
  lw <- log(tg$post) - q$logq
  alpha <- pmin(1, exp(outer(lw, lw, function(a, b) b - a)))
  alpha[!is.finite(alpha)] <- 0
  P <- K * alpha
  diag(P) <- 0
  diag(P) <- 1 - rowSums(P)
  list(P = P, K = K, alpha = alpha)
}

# Exact summaries of a kernel: acceptance (the mean acceptance probability
# of a proposal, as ASI adapts to), move rate, ESJD, spectral gap, and
# integrated autocorrelation times IF = sigma^2_f / Var(f) for the PIPs and
# for the indicators of the 'ntop' most probable models (IF < 1 is
# antithetic).
kernel_summary <- function(tg, mk, ntop = 10) {
  P <- mk$P
  pi <- tg$post
  N <- length(pi)
  G <- tg$G
  stopifnot(max(abs(drop(pi %*% P) - pi)) < 1e-10)
  acc <- sum(pi * rowSums(mk$K * mk$alpha))
  move <- 1 - sum(pi * diag(P))
  H <- outer(rowSums(G), rowSums(G), "+") - 2 * tcrossprod(G)  # Hamming distance
  esjd <- sum(pi * rowSums(P * H))
  d <- sqrt(pi)
  ev <- eigen(d * P %*% diag(1 / d), symmetric = FALSE, only.values = TRUE)$values
  ev <- sort(Re(ev), decreasing = TRUE)
  gap <- 1 - ev[2]
  abs_gap <- 1 - max(abs(ev[-1]))
  # a reducible or periodic kernel (e.g. ASI with zeta = 1 on a symmetric
  # target, which proposes only the complement) has infinite IF
  Z <- tryCatch(solve(diag(N) - P + matrix(pi, N, N, byrow = TRUE)),
                error = function(e) NULL)
  IF <- function(f) {
    if (is.null(Z) || abs_gap < 1e-10) return(Inf)
    fb <- f - sum(pi * f)
    v <- sum(pi * fb^2)
    if (v < 1e-14) return(NA)
    (2 * sum(pi * fb * drop(Z %*% fb)) - v) / v
  }
  if_pip <- apply(G, 2, IF)
  top <- order(-pi)[1:min(ntop, N)]
  if_mod <- sapply(top, function(s) IF(as.numeric(seq_len(N) == s)))
  c(acc = acc, move = move, esjd = esjd, gap = gap, abs_gap = abs_gap,
    IF_pip = mean(if_pip, na.rm = TRUE), IF_pip_max = max(if_pip, na.rm = TRUE),
    IF_model = mean(if_mod, na.rm = TRUE), IF_model_max = max(if_mod, na.rm = TRUE))
}

# The samplers compared: ASI (product q, line segment, zeta), the AMCMC
# independence sampler (dependent q, independent coupling), and the
# coupled dependent proposal (dependent q, line segment in zeta).
sampler <- function(tg, type = c("ASI", "AMCMC", "AMCMC-zeta", "AMCMC-random"),
                    zeta = 1, delta = 0.025, order = NULL, nz = 20) {
  type <- match.arg(type)
  q <- proposal_q(tg, order = order, delta = delta, independent = type == "ASI")
  if (type == "AMCMC-random") return(random_zeta_kernel(tg, q, zeta, nz))
  mix <- if (type == "AMCMC") c(0, 1, 0) else c(1 - zeta, 0, zeta)
  mh_kernel(tg, q, proposal_kernel(tg, q, mix))
}

# The coupled proposal with zeta drawn afresh at each iteration from
# Uniform(0, zmax) (midpoint rule with nz points).  Every component is
# q-reversible with the same acceptance, so the Metropolis-Hastings kernel of
# the mixture is the mixture of the kernels.  Returned with K = 1 and
# alpha = the mixture of K * alpha, which is all kernel_summary() uses.
random_zeta_kernel <- function(tg, q, zmax = 1, nz = 20) {
  zs <- zmax * (seq_len(nz) - 0.5) / nz
  P <- 0
  KA <- 0
  for (z in zs) {
    mk <- mh_kernel(tg, q, proposal_kernel(tg, q, c(1 - z, 0, z)))
    P <- P + mk$P / nz
    KA <- KA + mk$K * mk$alpha / nz
  }
  list(P = P, K = 1, alpha = KA)
}

# zeta for which the mean acceptance probability is tau (as ASI's
# Robbins-Monro recursion targets), on a grid.
tune_zeta <- function(tg, type, tau = 0.234, grid = seq(0.02, 1, by = 0.02), ...) {
  acc <- sapply(grid, function(z) kernel_summary(tg, sampler(tg, type, z, ...))[["acc"]])
  grid[which.min(abs(acc - tau))]
}
