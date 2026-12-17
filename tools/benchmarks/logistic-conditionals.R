# Linear against logistic conditionals for the dependent-Bernoulli proposal
# of CABS, by enumeration on the tier 1 cases (p <= 20): how close each
# family can get to the posterior pi, before any sampler is written.
#
# A sequential proposal q(x) = prod_k q_k(x_(k) | x_(1), ..., x_(k-1)), in
# the order of CABS (the most certain variables, largest |logit mu|, first),
# each conditional clamped to [delta, 1 - delta], delta = min(0.025, 1/p):
#
#   indep     independent Bernoulli, q_k = mu_k (the limit of ASI's proposal
#             without its scaling)
#   linear    CABS: the best linear predictor of x_(k) given the earlier
#             ones, from the mean and covariance (Cholesky recursive
#             regressions); from a sample, S + k I with CABS's default ridge
#             k = 16 p (lambda = 65 p + 1)
#   logistic  Schafer and Chopin (2013): a logistic regression of x_(k) on
#             the earlier ones (main effects); a single fit (IRLS), not BMA
#
# Part "exact": the limits as the number of draws grows, fitted to pi
# itself (all 2^p models with their probabilities as weights): linear from
# the exact moments, logistic the KL projection (unpenalized; with pi > 0
# for every model there is no separation).  These are upper bounds on what
# either family can give.  "linear0" is linear with delta = 1e-8: with no
# clamp active it has the mean and covariance of pi exactly (the moment
# matching property), so its pip_err and pair_err show how much the clamp
# alone moves them.  The clamp: "-d.005", delta = 0.005; "-rel", relative to
# the mean of the variable, delta_j = min(delta, max(min(mu_j, 1 - mu_j),
# 0.001) / 2), so that a variable that is almost always (or never) in the
# model is not flipped with probability delta.
#
# Part "sample": fitted to M models drawn i.i.d. from pi (the order from
# their means), as a stand-in for the adaptive chain without its
# autocorrelation; here separation is common, and the logistic fit needs a
# penalty:
#   linear-n01   linear with ridge 1/4, a prior worth one observation (CABS's
#                default is worth 64 p)
#   logis-ridge  N(0, 1) prior on the slopes (not the intercept)
#   logis-firth  Firth (1993): the Jeffreys prior, ell + log|I(beta)| / 2
#   linear-rel, logis-rel  with the relative clamp (means from the sample)
#
# Metrics of each q against pi:
#   chi2      sum pi^2 / q - 1; ess = 1 / (1 + chi2), the efficiency of
#             importance sampling from q
#   acc       the expected acceptance rate of independence Metropolis-
#             Hastings from q at stationarity
#   kl        KL(pi || q); tv, total variation
#   pip_err   max |P_q(x_j = 1) - P_pi(x_j = 1)|; pair_err, the same for
#             P(x_i = x_j = 1)
#   clamped   the pi-mass of the models at which a conditional is clamped
#   out01     the pi-mass of those at which a raw conditional (before the
#             clamp) is outside [0, 1]: the moment matching of linear0
#             needs it to be 0
#   fit_sec   elapsed seconds of the fit in R (all p conditionals): a
#             relative cost only, the C would be faster for both
#
# Usage:
#   Rscript tools/benchmarks/logistic-conditionals.R \
#     --truth=~/bas-bench/tier1-v2/truth --out=logis --M=1024,8192 \
#     --reps=5 --cores=8 [--cases=UScrime,sim_ar09]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
truth_dir <- path.expand(opt("truth", "~/bas-bench/tier1-v2/truth"))
out <- opt("out", "logis")
Ms <- as.numeric(strsplit(opt("M", "1024,8192"), ",")[[1]])
reps <- as.integer(opt("reps", "5"))
cores <- as.integer(opt("cores", "4"))
cases <- opt("cases", "")
cases <- if (nzchar(cases)) strsplit(cases, ",")[[1]] else
  sub("\\.rds$", "", list.files(truth_dir, "\\.rds$"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# the bits 0..k-1 of 0..N-1 (row r is the model with index r - 1)
bits <- function(N, k) {
  i <- 0:(N - 1)
  vapply(seq_len(k) - 1, function(j) as.numeric(bitwAnd(i, 2^j) > 0), numeric(N))
}

# pi over the models with bit j for variable j + 1, to the order ord: bit
# k - 1 for variable ord[k]
reorder_models <- function(w, ord) {
  N <- length(w)
  i <- 0:(N - 1)
  new <- numeric(N)
  for (k in seq_along(ord)) new <- new + 2^(k - 1) * (bitwAnd(i, 2^(ord[k] - 1)) > 0)
  out <- numeric(N)
  out[new + 1] <- w
  out
}

clamp <- function(p, delta) pmin(pmax(p, delta), 1 - delta)
log1pexp <- function(e) pmax(e, 0) + log1p(exp(-abs(e)))

# Newton (IRLS) for a grouped logistic regression: cells with predictors X,
# w1 and w0 the weights of x = 1 and x = 0; lambda a ridge on the slopes;
# firth: the Jeffreys prior instead
fit_logistic <- function(X, w0, w1, lambda = 0, firth = FALSE,
                         maxit = 100, tol = 1e-9) {
  keep <- (w0 + w1) > 0
  # a predictor constant in the cells with weight (always or never in the
  # models seen) is dropped: its slope is 0 (Schafer and Chopin)
  Xk <- X[keep, , drop = FALSE]
  use <- if (ncol(X)) apply(Xk, 2, function(v) any(v != v[1])) else logical(0)
  X <- X[, use, drop = FALSE]
  X1 <- cbind(1, Xk[, use, drop = FALSE])
  n <- (w0 + w1)[keep]
  y <- w1[keep]
  d <- ncol(X1)
  pen <- c(0, rep(lambda, d - 1))
  objective <- function(b) {
    eta <- drop(X1 %*% b)
    val <- sum(y * eta - n * log1pexp(eta)) - 0.5 * sum(pen * b^2)
    if (firth) {
      p <- plogis(eta)
      ch <- chol(crossprod(X1, X1 * (n * p * (1 - p))) + diag(1e-12, d))
      val <- val + sum(log(diag(ch)))
    }
    val
  }
  m <- min(max(sum(y) / sum(n), 1e-6), 1 - 1e-6)
  beta <- c(qlogis(m), rep(0, d - 1))
  f0 <- objective(beta)
  iters <- 0
  for (it in seq_len(maxit)) {
    iters <- it
    eta <- drop(X1 %*% beta)
    p <- plogis(eta)
    W <- n * p * (1 - p)
    I <- crossprod(X1, X1 * W) + diag(pen + 1e-12, d)
    U <- drop(crossprod(X1, y - n * p)) - pen * beta
    if (firth) {
      Ii <- chol2inv(chol(I))
      h <- W * rowSums((X1 %*% Ii) * X1)
      U <- U + drop(crossprod(X1, h * (0.5 - p)))
    }
    step <- drop(solve(I, U))
    s <- max(abs(step))
    if (s > 5) step <- step * 5 / s
    a <- 1
    repeat {
      f1 <- objective(beta + a * step)
      if (is.finite(f1) && f1 >= f0 - 1e-12 * abs(f0)) break
      a <- a / 2
      if (a < 1e-6) break
    }
    beta <- beta + a * step
    f0 <- f1
    if (a * max(abs(step)) < tol) break
  }
  list(eta = drop(cbind(1, X) %*% beta), iters = iters)
}

# the p conditionals of a family fitted to the weights w (pi, or the counts
# of a sample) over the models in the order of the proposal; B = bits(N, p).
# Returns, for each position k, the 2^(k-1) clamped probabilities of x_(k) = 1
# given the earlier variables, and whether the clamp was active
fit_family <- function(w, B, family, delta, ridge = 0, lambda = 0) {
  p <- ncol(B)
  N <- length(w)
  tot <- sum(w)
  res <- vector("list", p)
  for (k in seq_len(p)) {
    h <- 2^(k - 1)
    marg <- rowSums(matrix(w, nrow = 2 * h))
    w0 <- marg[seq_len(h)]
    w1 <- marg[h + seq_len(h)]
    muk <- sum(w1) / tot
    X <- B[seq_len(h), seq_len(k - 1), drop = FALSE]
    if (k == 1 || family == "indep") {
      raw <- rep(muk, h)
    } else if (family == "linear") {
      nc <- w0 + w1
      ne <- nc > 0
      Xe <- X[ne, , drop = FALSE]
      mx <- colSums(Xe * nc[ne]) / tot
      Sxx <- crossprod(Xe, Xe * nc[ne]) - tot * tcrossprod(mx)
      Sxy <- colSums(Xe * w1[ne]) - tot * mx * muk
      b <- solve(Sxx + diag(ridge + 1e-12 * tot, k - 1), Sxy)
      raw <- muk + drop(sweep(X, 2, mx) %*% b)
    } else {
      fit <- fit_logistic(X, w0, w1, lambda = lambda,
                          firth = family == "firth")
      raw <- plogis(fit$eta)
    }
    pk <- clamp(raw, if (length(delta) > 1) delta[k] else delta)
    res[[k]] <- list(p = pk, clamped = pk != raw, out01 = raw < 0 | raw > 1)
  }
  res
}

# log q over all N models (in the order of the proposal) and the models at
# which some conditional is clamped
evaluate_q <- function(cond, N) {
  lq <- numeric(N)
  cl <- logical(N)
  o1 <- logical(N)
  for (k in seq_along(cond)) {
    h <- 2^(k - 1)
    pk <- rep(cond[[k]]$p, times = N / h)
    xk <- rep(rep(c(FALSE, TRUE), each = h), times = N / (2 * h))
    lq <- lq + ifelse(xk, log(pk), log1p(-pk))
    cl <- cl | rep(cond[[k]]$clamped, times = N / h)
    o1 <- o1 | rep(cond[[k]]$out01, times = N / h)
  }
  list(lq = lq, clamped = cl, out01 = o1)
}

metrics <- function(pi, ev, B) {
  q <- exp(ev$lq)
  pos <- pi > 0
  chi2 <- sum(pi[pos]^2 / q[pos]) - 1
  kl <- sum(pi[pos] * (log(pi[pos]) - ev$lq[pos]))
  tv <- 0.5 * sum(abs(pi - q))
  # independence MH: A = sum_x pi(x) sum_y q(y) min(1, w(y) / w(x)), w = pi / q
  w <- pi / q
  o <- order(w)
  qo <- q[o]; po <- pi[o]; wo <- w[o]
  Qge <- rev(cumsum(rev(qo)))
  Plt <- cumsum(po) - po
  acc <- sum(po * (Qge + ifelse(wo > 0, Plt / wo, 0)))
  Mq <- crossprod(B, B * q)
  Mp <- crossprod(B, B * pi)
  data.frame(chi2 = chi2, ess = 1 / (1 + chi2), acc = acc, kl = kl, tv = tv,
             pip_err = max(abs(diag(Mq) - diag(Mp))),
             pair_err = max(abs(Mq - Mp)),
             clamped = sum(pi[ev$clamped]), out01 = sum(pi[ev$out01]))
}

cabs_order <- function(mu) {
  mu <- clamp(mu, 1e-12)
  order(abs(qlogis(mu)), decreasing = TRUE)
}

run_case <- function(name) {
  tr <- readRDS(file.path(truth_dir, paste0(name, ".rds")))
  p <- tr$p
  N <- 2^p
  delta <- min(0.025, 1 / p)
  B <- bits(N, p)
  pip <- drop(crossprod(B, tr$post))
  rows <- list()
  # the clamp of each position: delta, a constant, or "rel", relative to
  # the means mu of the variables in the order of the proposal
  clamp_of <- function(d, mu) {
    if (identical(d, "rel")) pmin(delta, 0.5 * pmax(pmin(mu, 1 - mu), 1e-3))
    else d
  }
  one <- function(part, M, rep, label, family, d, mu, w, pi_o, Bo, ...) {
    t0 <- proc.time()[["elapsed"]]
    cond <- fit_family(w, Bo, family, clamp_of(d, mu), ...)
    sec <- proc.time()[["elapsed"]] - t0
    cbind(data.frame(case = name, p = p, part = part, M = M, rep = rep,
                     method = label, fit_sec = sec),
          metrics(pi_o, evaluate_q(cond, N), Bo))
  }

  # exact limits
  ord <- cabs_order(pip)
  pi_o <- reorder_models(tr$post, ord)
  exact <- list(indep = list("indep", delta), linear = list("linear", delta),
                linear0 = list("linear", 1e-8),
                logistic = list("logistic", delta),
                "linear-d.005" = list("linear", 0.005),
                "logistic-d.005" = list("logistic", 0.005),
                "linear-rel" = list("linear", "rel"),
                "logistic-rel" = list("logistic", "rel"))
  for (lab in names(exact))
    rows[[length(rows) + 1]] <- one("exact", Inf, 0, lab, exact[[lab]][[1]],
                                    exact[[lab]][[2]], pip[ord], pi_o, pi_o, B)

  # fitted to samples from pi
  for (M in Ms) for (r in seq_len(reps)) {
    set.seed(1000 * r + M %% 997)
    cnt <- tabulate(sample.int(N, M, replace = TRUE, prob = tr$post), N)
    mu <- (drop(crossprod(B, cnt)) + 0.5) / (M + 1)
    ord <- cabs_order(mu)
    pi_o <- reorder_models(tr$post, ord)
    c_o <- reorder_models(cnt, ord)
    mo <- mu[ord]
    add <- function(...) rows[[length(rows) + 1]] <<- one("sample", M, r, ...)
    add("indep", "indep", delta, mo, c_o, pi_o, B)
    add("linear", "linear", delta, mo, c_o, pi_o, B, ridge = 16 * p)
    add("linear-n01", "linear", delta, mo, c_o, pi_o, B, ridge = 0.25)
    add("linear-rel", "linear", "rel", mo, c_o, pi_o, B, ridge = 16 * p)
    add("logis-ridge", "logistic", delta, mo, c_o, pi_o, B, lambda = 1)
    add("logis-firth", "firth", delta, mo, c_o, pi_o, B)
    add("logis-rel", "logistic", "rel", mo, c_o, pi_o, B, lambda = 1)
  }
  res <- do.call(rbind, rows)
  res$out01[!grepl("^linear", res$method)] <- NA
  saveRDS(res, file.path(out, paste0(name, ".rds")))
  message(sprintf("%-10s done", name))
  res
}

res <- parallel::mclapply(cases, run_case, mc.cores = cores,
                          mc.preschedule = FALSE)
bad <- !vapply(res, is.data.frame, logical(1))
if (any(bad)) print(res[bad])
res <- do.call(rbind, res[!bad])
write.csv(res, file.path(out, "results.csv"), row.names = FALSE)

agg <- aggregate(cbind(ess, acc, kl, tv, pip_err, pair_err, out01, fit_sec) ~
                   case + part + M + method, data = res, FUN = mean)
agg <- agg[order(agg$case, agg$part, agg$M, agg$method), ]
num <- vapply(agg, is.numeric, logical(1)) & names(agg) != "M"
agg[num] <- lapply(agg[num], signif, 3)
print(agg, row.names = FALSE)
