# Prototype, in R, of the adaptive samplers of Section 5 (Algorithm 2) on a
# target given by its table of probabilities (p <= 12), so that the
# algorithms can be checked against the exact posterior before they are
# written in C.  One code path for all of them:
#
#   dependent = FALSE, zeta tuned to tau : ASI (GLS 2021, with frequency
#                                          rather than Rao-Blackwellized PIPs)
#   dependent = TRUE,  zeta tuned to tau : the coupled dependent proposal,
#                                          started as ASI
#   dependent = TRUE,  zeta ~ U(0, 1)    : the same with a random zeta
#   dependent = TRUE,  eps = 1           : the adaptive independence sampler
#
# q_t: the dependent-Bernoulli proposal with mean mu_t (the running mean of
# the chain, shrunk to mu0 with weight n0, floored at kappa) and
# conditionals from the Cholesky factor R_t of A_t = c0 I + S_t, S_t the
# centered sums of squares of the states so far (ridge regression of each
# indicator on those before it, with ridge c0; c0 = n_prior / 4 is the prior
# of an inverse Wishart with n_prior observations of variance 1/4, an
# independent Bernoulli(1/2); BAS's AMCMC now has n_prior = 1, which lets a
# dependence learned from the first few states reinforce itself).  At t = 0, A is diagonal and
# q is the product of the mu's: the sampler starts as ASI and learns the
# dependence as S_t grows.  R_t is updated by a rank-1 update (as dch1up)
# after each iteration; the order (by |logit mu|) is changed, and R
# refactored, at t = 2^k (until reorder_until).
#
# Options for the study of the shrinkage and of zeta (R/run-adaptive-study3.R):
#   forget = TRUE : at each t = 2^k >= 16, halve the weight of the draws so
#                   far (S and t halved, the mean kept), so that the early
#                   draws, from before convergence, are forgotten
#                   geometrically;
#   zmax          : zeta ~ U(0, zmax) with zeta_rule = "uniform";
#   trace = m     : record zeta, the acceptance probability and whether the
#                   independence proposal was used, every m iterations.

chol1up <- function(R, u) {
  # R'R + u u', R upper triangular (Givens rotations, as dch1up.f)
  n <- length(u)
  for (k in seq_len(n)) {
    r <- sqrt(R[k, k]^2 + u[k]^2)
    cs <- r / R[k, k]
    sn <- u[k] / R[k, k]
    R[k, k] <- r
    if (k < n) {
      j <- (k + 1):n
      R[k, j] <- (R[k, j] + sn * u[j]) / cs
      u[j] <- cs * u[j] - sn * R[k, j]
    }
  }
  R
}

# P(gamma_(k) = 1 | gamma_(<k)) for the state x, in the order ord, by forward
# substitution with R (no inverse): the fitted value of the regression of
# x_(k) - mu_(k) on the earlier ones is sum_{i<k} R[i, k] z_i, with
# z_i = (x_(i) - mu_(i) - fitted_i) / R[i, i].
cond_all <- function(x, mu, R, ord, delta) {
  p <- length(ord)
  z <- numeric(p)
  pr <- numeric(p)
  for (k in seq_len(p)) {
    m <- if (k > 1) sum(R[1:(k - 1), k] * z[1:(k - 1)]) else 0
    pr[k] <- min(max(mu[ord[k]] + m, delta), 1 - delta)
    z[k] <- (x[ord[k]] - mu[ord[k]] - m) / R[k, k]
  }
  pr
}

adaptive_sampler <- function(tg, iter, dependent = TRUE,
                             zeta_rule = c("tau", "uniform"), tau = 0.234,
                             eps = 0.05, delta = 0.025, kappa = 0.001,
                             n_prior = 100, c0 = n_prior / 4, mu0 = 0.5, n0 = 1,
                             burn = iter %/% 10, shrink = c("fixed", "lw"),
                             x = NULL, init = NULL, adapt = TRUE,
                             forget = FALSE, reorder_until = Inf, zmax = 1,
                             trace = 0) {
  zeta_rule <- match.arg(zeta_rule)
  shrink <- match.arg(shrink)
  sum4 <- 0                                 # sum of |d|^4, for Ledoit-Wolf
  lp <- log(tg$post)
  p <- ncol(tg$G)
  w2 <- 2^((p - 1):0)
  if (is.null(x)) x <- rbinom(p, 1, 0.5)
  # init: list(t, gbar, S), e.g. from a first stage (or the exact moments)
  t <- if (is.null(init)) 0 else init$t
  gbar <- if (is.null(init)) numeric(p) else init$gbar
  S <- if (is.null(init)) matrix(0, p, p) else init$S
  mu <- pmin(pmax((n0 * mu0 + t * gbar) / (n0 + t), kappa), 1 - kappa)
  ord <- if (is.null(init)) seq_len(p) else order(-abs(qlogis(mu)))
  R <- chol(diag(c0, p)[ord, ord] + S[ord, ord])
  lz <- 0                                   # logit zeta
  freq <- numeric(2^p)
  nacc <- 0
  tr <- if (trace > 0) matrix(NA_real_, iter %/% trace, 4,
                              dimnames = list(NULL, c("iter", "zeta", "alpha", "indep"))) else NULL
  for (it in seq_len(iter)) {
    mu <- pmin(pmax((n0 * mu0 + t * gbar) / (n0 + t), kappa), 1 - kappa)
    Rq <- if (dependent) R else diag(1, p)  # off-diagonal 0: product q
    a <- cond_all(x, mu, Rq, ord, delta)
    indep <- runif(1) < eps
    zeta <- if (zeta_rule == "uniform") runif(1, 0, zmax) else plogis(lz)
    # draw the proposal y, one variable at a time, coupled with x
    y <- x
    z <- numeric(p)
    lq_x <- 0
    lq_y <- 0
    for (k in seq_len(p)) {
      j <- ord[k]
      m <- if (k > 1) sum(Rq[1:(k - 1), k] * z[1:(k - 1)]) else 0
      b <- min(max(mu[j] + m, delta), 1 - delta)
      ak <- a[k]
      if (indep) {
        y[j] <- as.numeric(runif(1) < b)
      } else {
        j10 <- (1 - zeta) * max(0, ak - b) + zeta * min(ak, 1 - b)
        j01 <- (1 - zeta) * max(0, b - ak) + zeta * min(1 - ak, b)
        y[j] <- if (x[j] == 1) as.numeric(runif(1) >= j10 / ak) else
          as.numeric(runif(1) < j01 / (1 - ak))
      }
      z[k] <- (y[j] - mu[j] - m) / Rq[k, k]
      lq_x <- lq_x + log(if (x[j] == 1) ak else 1 - ak)
      lq_y <- lq_y + log(if (y[j] == 1) b else 1 - b)
    }
    lr <- lp[sum(y * w2) + 1] - lp[sum(x * w2) + 1] - (lq_y - lq_x)
    alpha <- if (is.finite(lr)) min(1, exp(lr)) else 0
    if (runif(1) < alpha) {
      x <- y
      nacc <- nacc + 1
    }
    if (trace > 0 && it %% trace == 0) tr[it %/% trace, ] <- c(it, zeta, alpha, indep)
    if (zeta_rule == "tau" && !indep)
      lz <- min(max(lz + it^-0.6 * (alpha - tau), -7), 7)
    if (it > burn) freq[sum(x * w2) + 1] <- freq[sum(x * w2) + 1] + 1
    if (!adapt) next
    # moments: Welford, and a rank-1 update of the Cholesky factor
    t <- t + 1
    d <- x - gbar
    gbar <- gbar + d / t
    u <- sqrt((t - 1) / t) * d
    S <- S + tcrossprod(u)
    sum4 <- sum4 + sum(u^2)^2
    R <- chol1up(R, u[ord])
    if (it >= 16 && bitwAnd(it, it - 1) == 0) {
      if (forget) { S <- S / 2; t <- t / 2; sum4 <- sum4 / 4 }
      if (shrink == "lw") c0 <- lw_ridge(S, sum4, t)
      mu <- pmin(pmax((n0 * mu0 + t * gbar) / (n0 + t), kappa), 1 - kappa)
      if (it <= reorder_until) ord <- order(-abs(qlogis(mu)))
      R <- chol(diag(c0, p)[ord, ord] + S[ord, ord])
    }
  }
  freq <- freq / sum(freq)
  list(freq = freq, pip = drop(crossprod(tg$G, freq)), acc = nacc / iter,
       zeta = if (zeta_rule == "tau") plogis(lz) else NA, trace = tr)
}

# Ledoit and Wolf's (2004) shrinkage of the covariance S / t toward m I
# (m the mean variance), with intensity rho estimated from the draws (as if
# independent), written as the ridge c0 of A = S + c0 I:
# (1 - rho) S / t + rho m I is proportional to S + c0 I with
# c0 = t m rho / (1 - rho).
lw_ridge <- function(S, sum4, t) {
  Sig <- S / t
  m <- mean(diag(Sig))
  d2 <- sum((Sig - diag(m, nrow(S)))^2)
  b2 <- min(d2, max(0, (sum4 / t - sum(Sig^2)) / t))
  rho <- if (d2 > 0) min(b2 / d2, 0.999) else 0.999
  max(t * m * rho / (1 - rho), 1e-8)
}

# add-delete Metropolis-Hastings (one variable flipped at random)
ad_sampler <- function(tg, iter, burn = iter %/% 10, x = NULL) {
  lp <- log(tg$post)
  p <- ncol(tg$G)
  w2 <- 2^((p - 1):0)
  if (is.null(x)) x <- rbinom(p, 1, 0.5)
  freq <- numeric(2^p)
  nacc <- 0
  for (it in seq_len(iter)) {
    y <- x
    j <- sample.int(p, 1)
    y[j] <- 1 - y[j]
    lr <- lp[sum(y * w2) + 1] - lp[sum(x * w2) + 1]
    if (is.finite(lr) && log(runif(1)) < lr) { x <- y; nacc <- nacc + 1 }
    if (it > burn) freq[sum(x * w2) + 1] <- freq[sum(x * w2) + 1] + 1
  }
  freq <- freq / sum(freq)
  list(freq = freq, pip = drop(crossprod(tg$G, freq)), acc = nacc / iter, zeta = NA)
}

# replicate runs of each sampler from the same random starts; errors against
# the exact posterior: RMSE of the PIPs and TV of the model frequencies
adaptive_study <- function(targets, iter = 10000, reps = 20, cores = 1,
                           n_prior = c(1, 10, 100, 1000)) {
  samplers <- list(
    "add-delete" = function(tg, x, np) ad_sampler(tg, iter, x = x),
    "ASI" = function(tg, x, np) adaptive_sampler(tg, iter, dependent = FALSE, x = x),
    "coupled, tau" = function(tg, x, np) adaptive_sampler(tg, iter, n_prior = np, x = x),
    "coupled, U(0,1)" = function(tg, x, np)
      adaptive_sampler(tg, iter, n_prior = np, zeta_rule = "uniform", x = x),
    "independence" = function(tg, x, np) adaptive_sampler(tg, iter, n_prior = np, eps = 1, x = x))
  jobs <- expand.grid(target = names(targets), rep = seq_len(reps),
                      sampler = names(samplers), n_prior = n_prior,
                      stringsAsFactors = FALSE)
  # the samplers that do not learn a covariance are run once
  jobs <- jobs[jobs$sampler %in% names(samplers)[3:5] | jobs$n_prior == n_prior[1], ]
  jobs$n_prior[!jobs$sampler %in% names(samplers)[3:5]] <- NA
  run <- function(i) {
    jb <- jobs[i, ]
    tg <- targets[[jb$target]]
    set.seed(1000 * jb$rep + match(jb$target, names(targets)))
    x <- rbinom(ncol(tg$G), 1, 0.5)
    r <- samplers[[jb$sampler]](tg, x, jb$n_prior)
    data.frame(jb, pip_rmse = sqrt(mean((r$pip - pips(tg))^2)),
               tv = sum(abs(r$freq - tg$post)) / 2, acc = r$acc, zeta = r$zeta)
  }
  do.call(rbind, parallel::mclapply(seq_len(nrow(jobs)), run, mc.cores = cores))
}
