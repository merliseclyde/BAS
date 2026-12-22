# The coupled proposal with q = pi (Proposition prop:exact of
# tools/papers/coupling/coupling.Rnw): exact kernels K_pi^J on random
# dependent targets on {0,1}^p, p = 2..5.  Every pi on {0,1}^p is
# recursive-Bernoulli with saturated conditionals, so q = pi is the
# recursive-Bernoulli proposal that is exact for pi.
#   Rscript tools/benchmarks/coupling-qpi.R [--out=DIR] [--targets=300] [--seed=2]
# Writes DIR/coupling-qpi.csv (one row per target) and
# DIR/coupling-qpi-summary.csv (the numbers quoted in the paper).
args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
out <- opt("out", "."); n_targets <- as.integer(opt("targets", "300"))
set.seed(as.integer(opt("seed", "2")))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# coupling tables (eq:rules): rule "A", "C", "I" or a number zeta for
# J_zeta = (1 - zeta) C + zeta A
Jtab <- function(x, y, a, b, rule) {
  k <- 1 + 2 * x + y   # 00, 01, 10, 11
  A <- c(max(0, 1 - a - b), min(1 - a, b), min(a, 1 - b), max(0, a + b - 1))
  C <- c(min(1 - a, 1 - b), max(0, b - a), max(0, a - b), min(a, b))
  I <- c((1 - a) * (1 - b), (1 - a) * b, a * (1 - b), a * b)
  if (is.character(rule)) return(switch(rule, A = A[k], C = C[k], I = I[k]))
  (1 - rule) * C[k] + rule * A[k]
}
states <- function(p) as.matrix(expand.grid(rep(list(0:1), p)))
# conditionals rho_j(gamma_<j) of pi in the order 1..p, for every state
conditionals <- function(pi, S) {
  p <- ncol(S); rho <- matrix(0, nrow(S), p)
  for (j in 1:p) {
    key <- paste0("k", if (j == 1) rep("", nrow(S)) else apply(S[, 1:(j - 1), drop = FALSE], 1, paste, collapse = ""))
    num <- tapply(pi * S[, j], key, sum); den <- tapply(pi, key, sum)
    rho[, j] <- (num / den)[key]
  }
  rho
}
kernel <- function(pi, S, rho, rules) {
  n <- nrow(S); p <- ncol(S); K <- matrix(0, n, n)
  for (s in 1:n) for (t in 1:n) {
    v <- 1
    for (j in 1:p) {
      a <- rho[s, j]; x <- S[s, j]
      v <- v * Jtab(x, S[t, j], a, rho[t, j], rules[[j]]) / (if (x == 1) a else 1 - a)
      if (v == 0) break
    }
    K[s, t] <- v
  }
  K
}
iat <- function(K, pi, f) {   # fundamental matrix; K irreducible
  f <- f - sum(pi * f); s2 <- sum(pi * f^2)
  Z <- solve(diag(nrow(K)) - K + matrix(pi, nrow(K), nrow(K), byrow = TRUE))
  (2 * sum(pi * f * (Z %*% f)) - s2) / s2
}
esjd <- function(K, pi, S) sum(pi * K * as.matrix(dist(S, "manhattan")))
# random target: log pi = main effects + pairwise interactions, sd of the
# interactions 1, 3 or 6 (weak to strong dependence)
rpi <- function(p, sd) {
  S <- states(p); B <- matrix(rnorm(p * p, 0, sd), p); B[lower.tri(B, TRUE)] <- 0
  lp <- S %*% rnorm(p, -0.5, 1.5) + rowSums((S %*% B) * S)
  w <- exp(lp - max(lp)); as.vector(w / sum(w))
}

res <- NULL
for (r in seq_len(n_targets)) {
  p <- sample(2:5, 1); sdv <- sample(c(1, 3, 6), 1); pi <- rpi(p, sdv)
  S <- states(p); rho <- conditionals(pi, S); m <- colSums(pi * S)
  KA <- kernel(pi, S, rho, rep(list("A"), p))
  KI <- kernel(pi, S, rho, rep(list("I"), p))
  stopifnot(max(abs(rowSums(KA) - 1)) < 1e-10, max(abs(pi %*% KA - pi)) < 1e-10)
  ia <- sapply(1:p, function(j) iat(KA, pi, S[, j]))
  # largest ESJD over per-variable rules J_zeta_j, zeta_j in {0, 1/2, 1}
  best <- NA
  if (p <= 4) {
    g <- as.matrix(expand.grid(rep(list(c(0, 0.5, 1)), p)))
    best <- max(apply(g[rowSums(g) > 0, , drop = FALSE], 1,
                      function(z) esjd(kernel(pi, S, rho, as.list(z)), pi, S)))
  }
  ev <- sort(Re(eigen(KA, only.values = TRUE)$values), decreasing = TRUE)
  res <- rbind(res, data.frame(
    target = r, p = p, sd = sdv,
    esjd_A = esjd(KA, pi, S), esjd_I = esjd(KI, pi, S),
    esjd_bound = 2 * sum(pmin(m, 1 - m)), esjd_best_grid = best,
    iat1_err = abs(ia[1] - abs(1 - 2 * m[1])),
    iat_gap_min = min(ia - abs(1 - 2 * m)), iat_ind_max = max(ia),
    iat_size = iat(KA, pi, rowSums(S)),
    iat_signed_max = max(replicate(20, iat(KA, pi, S %*% rnorm(p)))),
    iat_any_max = max(replicate(20, iat(KA, pi, rnorm(nrow(S))))),
    lambda2 = ev[2], lambda_min = min(ev)))
}
write.csv(res, file.path(out, "coupling-qpi.csv"), row.names = FALSE)
g <- res[!is.na(res$esjd_best_grid), ]
summ <- data.frame(
  targets = nrow(res), p_min = min(res$p), p_max = max(res$p),
  grid_targets = nrow(g), grid_p_max = max(g$p),
  iat1_err_max = max(res$iat1_err),
  esjd_ratio_min = min(res$esjd_A / res$esjd_bound),
  esjd_ratio_median = median(res$esjd_A / res$esjd_bound),
  esjd_A_ge_I = all(res$esjd_A >= res$esjd_I - 1e-12),
  esjd_A_best_grid = all(g$esjd_A >= g$esjd_best_grid - 1e-10),
  iat_gap_min = min(res$iat_gap_min), iat_ind_max = max(res$iat_ind_max),
  iat_size_max = max(res$iat_size), iat_signed_max = max(res$iat_signed_max),
  iat_any_max = max(res$iat_any_max), lambda2_max = max(res$lambda2),
  lambda_min_min = min(res$lambda_min))
write.csv(summ, file.path(out, "coupling-qpi-summary.csv"), row.names = FALSE)
print(t(summ))
