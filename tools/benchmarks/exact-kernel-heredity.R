# Exact transition kernels under heredity constraints (an interaction or a
# square only with its main effects): Boston housing, log(medv) on --k main
# effects (standardized), their interactions and their squares.  With k = 4
# there are p = 14 variables and 2^14 = 16384 models, of which 1337 satisfy
# heredity; the posterior is that of the full model space restricted to
# them (the model prior renormalized), and every kernel is computed exactly
# on them (a proposal of a model that breaks heredity is rejected: pi = 0).
#
# Kernels (Metropolis-Hastings with the exact target; the idealized samplers,
# from the exact PIPs or the exact mean and covariance of the indicators):
#   ADS            add-delete-swap (MC3), proposals that break heredity rejected
#   ADS-H          add-delete with heredity (as method = "MCMC" with
#                  force.heredity): adding a term adds its missing parents,
#                  dropping one drops its children
#   ind ...        q product-Bernoulli at the exact PIPs (ideal ASI): the
#                  independence sampler and the coupled K_q^{J_zeta}
#   dep ...        q recursive-Bernoulli from the exact mean and covariance,
#                  plus 1e-4 I, clamped to [delta, 1 - delta] (ideal CRAB, heredity not
#                  used: models that break it are proposed and rejected)
#   depH ...       the same with the constraint in the proposal: the main
#                  effects first, and rho_j = 0 when a parent of j is out, so
#                  that q is 0 exactly where pi is
#   mix w ...      (1 - w) ASI + w CRAB-H (each at its best zeta)
# For each: P(move), the relaxation time, the IATs of the indicators (the
# largest, and of the variable with the largest), the sum over variables of
# the asymptotic variances of the PIP estimates, the mass q gives to models
# that break heredity, and w* = max pi / q (the independence sampler's
# relaxation time), the asymptotic variance of each PIP (avar_<term>), and the expected number of steps to reach the models
# without the main effect --hit (default: of the main effects with PIP >
# 0.99, the one most often out), started from pi on the models with it.
#
#   Rscript tools/benchmarks/exact-kernel-heredity.R --lib=<lib> --out=<dir>
#     [--vars=crim,indus,tax,lstat] [--prior=hyper-g-n] [--modelprior=uniform]
#     [--delta=0.025] [--hit=<main effect>] [--no-heredity]
#
# --no-heredity: the control, the same 14 terms with every model allowed
# (the kernels with heredity are then the same as those without).
#
# Writes <out>/exact-kernel-heredity-<vars>.rds and .csv.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NULL)
out <- opt("out", "exact-kernel")
vars <- strsplit(opt("vars", "crim,indus,tax,lstat"), ",")[[1]]
prior <- opt("prior", "hyper-g-n")
mpname <- opt("modelprior", "uniform")
delta <- as.numeric(opt("delta", 0.025))
hered <- !("--no-heredity" %in% args)
if (!is.null(lib)) library(BAS, lib.loc = lib) else library(BAS)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# the data: main effects, then interactions, then squares (parents first)
data(Boston, package = "MASS")
Z <- scale(as.matrix(Boston[, vars]))
k <- length(vars)
X <- Z; par <- list()
for (a in 1:k) par[[vars[a]]] <- integer(0)
for (a in 1:(k - 1)) for (b in (a + 1):k) {
  nm <- paste0(vars[a], ":", vars[b])
  X <- cbind(X, Z[, a] * Z[, b]); colnames(X)[ncol(X)] <- nm; par[[nm]] <- c(a, b)
}
for (a in 1:k) {
  nm <- paste0(vars[a], "^2")
  X <- cbind(X, Z[, a]^2); colnames(X)[ncol(X)] <- nm; par[[nm]] <- a
}
p <- ncol(X); N <- 2^p
Par <- matrix(0, p, p)                    # Par[j, i] = 1: i is a parent of j
for (j in 1:p) Par[j, par[[j]]] <- 1
dat <- data.frame(y = log(Boston$medv), X, check.names = FALSE)

mp <- switch(mpname, uniform = uniform(), bb = beta.binomial(1, 1),
             stop("unknown --modelprior"))
fit <- bas.lm(y ~ ., data = dat, prior = prior, modelprior = mp, method = "BAS",
              n.models = N, coefficients = FALSE)
W <- t(sapply(fit$which, function(w) as.integer(1:p %in% w)))
lp <- fit$logmarg + log(fit$priorprobs)
G <- as.matrix(expand.grid(rep(list(0:1), p))); dimnames(G) <- NULL
lpi <- rep(-Inf, N); lpi[drop(W %*% 2^(0:(p - 1))) + 1] <- lp
npar <- rowSums(Par)
valid <- rowSums(G * (G %*% t(Par) < matrix(npar, N, p, byrow = TRUE))) == 0
if (!hered) { valid[] <- TRUE; Par[] <- 0 }
cat("models satisfying heredity:", sum(valid), "of", N, "\n")
G <- G[valid, ]; lpi <- lpi[valid]
pi <- exp(lpi - max(lpi)); pi <- pi / sum(pi)
keep <- pi > 1e-12 * max(pi)
cat("kept:", sum(keep), "; mass dropped:", signif(sum(pi[!keep]), 3), "\n")
G <- G[keep, ]; pi <- pi[keep] / sum(pi[keep]); n <- nrow(G)
pip <- drop(crossprod(G, pi)); names(pip) <- colnames(X)
hv <- opt("hit", NA)
if (is.na(hv)) { m <- which(pip[1:k] > 0.99); hv <- vars[m[which.min(pip[m])]] }
hj <- match(hv, vars); hout <- G[, hj] == 0
cat("hitting the models without", hv, "(posterior mass", signif(sum(pi[hout]), 3), ")\n")
cat("PIPs:\n"); print(round(pip, 3))
top <- order(-pi)[1:5]
cat("top models:\n")
for (t in top) cat(sprintf("  %.3f  %s\n", pi[t], paste(colnames(X)[G[t, ] == 1], collapse = " ")))

# conditionals of the proposals at the valid models (rows of G)
cond <- function(mu, Sig, d, hered = FALSE) {
  Rho <- if (is.null(Sig)) matrix(pmin(pmax(mu, d), 1 - d), n, p, byrow = TRUE) else {
    R <- chol(Sig); L <- t(R / diag(R))
    E <- t(forwardsolve(L, t(sweep(G, 2, mu))))
    pmin(pmax(sweep(E %*% t(L - diag(p)), 2, mu, "+"), d), 1 - d)
  }
  if (hered) Rho[G %*% t(Par) < matrix(rowSums(Par), n, p, byrow = TRUE)] <- 0
  Rho
}
lq <- function(Rho) rowSums(ifelse(G == 1, log(Rho), log1p(-Rho)))
# the mass a q gives to the models that break heredity: 1 - q(valid models)
offmass <- function(Rho) 1 - sum(exp(lq(Rho)))

Kcoupled <- function(Rho, zeta) {
  K <- matrix(1, n, n)
  for (j in 1:p) {
    a <- Rho[, j]; b <- Rho[, j]
    P11 <- (1 - zeta) * outer(a, b, pmin) + zeta * pmax(outer(a, b, "+") - 1, 0)
    x <- G[, j] == 1
    Jm <- P11
    Jm[x, !x] <- a[x] - P11[x, !x]
    Jm[!x, x] <- sweep(-P11[!x, x, drop = FALSE], 2, b[x], "+")
    Jm[!x, !x] <- 1 - outer(a[!x], b[!x], "+") + P11[!x, !x]
    K <- K * (Jm / ifelse(x, a, 1 - a))
  }
  K
}
Kindep <- function(Rho) matrix(exp(lq(Rho)), n, n, byrow = TRUE)
key <- function(g) sum(g * 2^(0:(p - 1)))
idx <- setNames(seq_len(n), apply(G, 1, key))
Kads <- function(hered) {
  K <- matrix(0, n, n); kk <- rowSums(G)
  to <- function(g) { i <- idx[as.character(key(g))]; if (is.na(i)) 0L else i }
  for (s in 1:n) {
    gs <- G[s, ]
    sw <- !hered && kk[s] > 0 && kk[s] < p; wad <- if (sw) 0.5 else 1
    for (v in 1:p) {
      g <- gs
      if (gs[v] == 0) { g[v] <- 1; if (hered) g[Par[v, ] == 1] <- 1 }
      else { g[v] <- 0; if (hered) g[Par[, v] == 1] <- 0 }
      t <- to(g); if (t > 0) K[s, t] <- K[s, t] + wad / p
    }
    if (sw) for (a in which(gs == 1)) for (b in which(gs == 0)) {
      g <- gs; g[a] <- 0; g[b] <- 1
      t <- to(g); if (t > 0) K[s, t] <- K[s, t] + 0.5 / (kk[s] * (p - kk[s]))
    }
  }
  K
}
mh <- function(K) {
  A <- pmin(1, t(pi * K) / (pi * K)); A[!is.finite(A)] <- 0
  P <- K * A; diag(P) <- 0; diag(P) <- 1 - rowSums(P)
  P
}
measure <- function(P, name, Rho = NULL) {
  diag(P) <- 0; diag(P) <- 1 - rowSums(P)
  stopifnot(max(abs(drop(pi %*% P) - pi)) < 1e-10)
  Fb <- sweep(G, 2, pip)
  Zm <- solve(diag(n) - P + matrix(pi, n, n, byrow = TRUE), Fb)
  s2 <- 2 * colSums(pi * Fb * Zm) - colSums(pi * Fb^2)
  iat <- s2 / (pip * (1 - pip))
  S <- sqrt(pi) * P / rep(sqrt(pi), each = n); S <- (S + t(S)) / 2
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  A <- which(!hout)
  hgt <- solve(diag(length(A)) - P[A, A], rep(1, length(A)))
  data.frame(kernel = name, move = sum(pi * (1 - diag(P))), lambda2 = ev[2],
             relax = 1 / (1 - max(abs(ev[-1]))), IAT_max = max(iat),
             IAT_max_var = colnames(X)[which.max(iat)], sum_avar = sum(s2),
             hit = sum(pi[A] * hgt) / sum(pi[A]),
             q_off = if (is.null(Rho)) NA else offmass(Rho),
             wstar = if (is.null(Rho)) NA else max(pi / exp(lq(Rho))),
             as.list(setNames(s2, paste0("avar_", colnames(X)))), check.names = FALSE)
}

# a small ridge, as CRAB's k I: some PIPs are 1 (no variance)
Sig <- crossprod(sweep(G, 2, pip) * sqrt(pi)) + diag(1e-4, p)
Rq <- list(ind = cond(pip, NULL, delta), dep = cond(pip, Sig, delta),
           depH = cond(pip, Sig, delta, hered = TRUE))
for (nm in names(Rq))
  cat(sprintf("%-5s q off heredity %.3f; TV(q, pi) on the valid models %.3f; w* %.4g\n", nm,
              offmass(Rq[[nm]]), 0.5 * (sum(abs(exp(lq(Rq[[nm]])) - pi)) + offmass(Rq[[nm]])),
              max(pi / exp(lq(Rq[[nm]])))))

res <- list(); Ps <- list()
res$ADS <- measure(mh(Kads(FALSE)), "ADS (rejecting)")
res$ADSH <- measure(mh(Kads(TRUE)), "ADS-H (heredity moves)")
zetas <- c(0.25, 0.5, 0.75, 1)
for (nm in names(Rq)) {
  res[[paste(nm, "I")]] <- measure(mh(Kindep(Rq[[nm]])), paste(nm, "independence"), Rq[[nm]])
  for (z in zetas) {
    Ps[[paste(nm, z)]] <- mh(Kcoupled(Rq[[nm]], z))
    res[[paste(nm, z)]] <- measure(Ps[[paste(nm, z)]], sprintf("%s J_zeta=%.2f", nm, z), Rq[[nm]])
  }
}
r <- do.call(rbind, res)
best <- function(nm) zetas[which.min(sapply(zetas, function(z) res[[paste(nm, z)]]$sum_avar))]
za <- best("ind"); zc <- best("depH")
gap <- function(x) 1 - x$lambda2
r$gap_bound <- NA
for (w in c(0.1, 0.3)) {
  m <- measure((1 - w) * Ps[[paste("ind", za)]] + w * Ps[[paste("depH", zc)]],
               sprintf("mix %.1f CRAB-H(%.2f) + ASI(%.2f)", w, zc, za))
  m$gap_bound <- (1 - w) * gap(res[[paste("ind", za)]]) + w * gap(res[[paste("depH", zc)]])
  r <- rbind(r, m)
}
print(r[, !grepl("^avar_", names(r))], digits = 3, row.names = FALSE)
stem <- file.path(out, paste0("exact-kernel-heredity-", paste(vars, collapse = "-"),
                              if (hered) "" else "-none"))
saveRDS(list(results = r, pip = pip, pi = pi, G = G, vars = vars, hit = hv, prior = prior,
             modelprior = mpname, delta = delta), paste0(stem, ".rds"))
write.csv(r, paste0(stem, ".csv"), row.names = FALSE)
