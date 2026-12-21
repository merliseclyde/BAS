# Exact transition kernels on a small model space: ADS, ASI and CABS with
# the exact posterior as their input (the idealized samplers), and mixtures
# of their kernels.
#
# The case is a YWJ simulation (gls-pips.R) restricted to its first --p
# predictors (default 12, 4096 models).  For ywj_n1000_p500_r0.6_s1 the
# posterior of the first 12 predictors is that of the p = 500 problem: x2
# and x3 (beta -3 and +2, adjacent, correlation 0.6) are both in (0.949)
# or both out (0.044), and the models with one of them have < 1% of the
# mass, so that a proposal that flips the indicators independently moves
# between the two modes only by flipping both by chance.
#
# Kernels (each a Metropolis-Hastings kernel with the exact target pi):
#   ADS           add-delete (1/2) and swap (1/2), as MC3
#   ind ...       q independent-Bernoulli at the exact PIPs (ideal ASI):
#                 the independence sampler, and the coupled proposal
#                 K_q^{J_zeta} (GLS's proposal; zeta = 1 is the informed one)
#   dep ...       q the dependent-Bernoulli (Cholesky) proposal from the exact
#                 mean and covariance of the indicators, conditionals clamped
#                 to [delta, 1 - delta] (ideal CABS): independence sampler and
#                 the coupled dependent proposal K_q^{J_zeta}
#   mix w ...     the kernel mixture (1 - w) ASI + w CABS (each at its best
#                 zeta), and (1 - w) ASI + w ADS
# For each: P(move), the second largest absolute eigenvalue (slem) and the
# relaxation time 1 / (1 - slem), the integrated autocorrelation times of
# the indicators of x2 and x3, the sum over variables of the asymptotic
# variances of the PIP estimates (with and without x2, x3), the expected
# number of steps from "both in" to "both out" (started from pi restricted
# to "both in"), and the bound on the spectral gap of a mixture,
# gap(mix) >= (1 - w) gap(ASI) + w gap(CABS) (Dirichlet forms are linear in
# the kernel).  Models with pi < 1e-12 max(pi) are dropped (proposals to
# them are rejected: an exact chain on the truncated target).
#
# --parni: also PARNI (Liang, Livingstone and Griffin, 2022) with the exact
# PIPs as its estimates (kappa = 0.001) and omega fixed, Hastings and Barker
# balancing, for omega in --parni.omega.  Its kernel (a random path through
# a random neighbourhood, accepted on the path) is not computed: it is
# simulated, --parni.chains chains of --parni.iter iterations started from
# pi, the asymptotic variances by batch means (batches of --parni.batch),
# and the hitting time from --parni.hits chains started from pi restricted
# to "both in" (hit00), and from "both out" to "both in" (hit11) from
# chains started from pi restricted to "both out" (at most --parni.cap
# iterations; hit_capped counts those that did not arrive).  ADS is
# simulated the same way, to check the estimates against its exact kernel
# (--parni.ads=0 to skip).  The exact kernels also report hit11, the PIP
# of x2 and the masses of "both in" and "both out".  evals: the mean size of the neighbourhood (the
# marginal likelihoods an iteration needs).  Writes
# <out>/exact-kernel-<case>-p<p>-parni.csv.  About 6 minutes per kernel on 8
# cores at the defaults.
#
#   Rscript tools/benchmarks/exact-kernel.R --lib=<lib> --out=<dir>
#     [--case=ywj_n1000_p500_r0.6_s1] [--p=12] [--g=9] [--h=0.02] [--delta=0.025]
#     [--parni] [--parni.omega=0.7,0.9,0.97] [--parni.iter=1e7] [--parni.chains=8]
#     [--parni.batch=1e5] [--parni.hits=1000] [--parni.cap=1e6] [--parni.ads=1]
#     [--cores=8]
#
# --g and --h are the prior of gls-pips.R --beta=gls --g=9 --gamma=h10p
# (ridge_fixed(9, scaled.X = FALSE), Bernoulli(10/500)).  Writes
# <out>/exact-kernel-<case>-p<p>.rds and .csv.  About 30 s.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NULL)
out <- opt("out", "exact-kernel")
case.name <- opt("case", "ywj_n1000_p500_r0.6_s1")
p <- as.integer(opt("p", 12))
g <- as.numeric(opt("g", 9))
h <- as.numeric(opt("h", 10 / 500))
delta <- as.numeric(opt("delta", 0.025))
if (!is.null(lib)) library(BAS, lib.loc = lib) else library(BAS)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# the YWJ data, from gls-pips.R (one definition)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
src <- readLines(file.path(here, "gls-pips.R"))
i <- grep("^ywj.case <- function", src)
j <- i + which(src[(i + 1):length(src)] == "}")[1]
eval(parse(text = src[i:j]))
cs <- ywj.case(case.name)
N <- 2^p

# the exact posterior by enumeration; state k <-> the bits of k - 1
fit <- bas.lm(y ~ ., data = cs$data[, 1:(p + 1)], prior = ridge_fixed(g, scaled.X = FALSE),
              modelprior = Bernoulli(h), method = "BAS", n.models = N, coefficients = FALSE)
W <- t(sapply(fit$which, function(w) as.integer(1:p %in% w)))
lp <- fit$logmarg + log(fit$priorprobs)
pi <- numeric(N); pi[drop(W %*% 2^(0:(p - 1))) + 1] <- exp(lp - max(lp)); pi <- pi / sum(pi)
G <- as.matrix(expand.grid(rep(list(0:1), p))); dimnames(G) <- NULL
keep <- pi > 1e-12 * max(pi)
cat("models kept:", sum(keep), "of", N, "; mass dropped:", signif(sum(pi[!keep]), 3), "\n")
pi[!keep] <- 0; pi <- pi / sum(pi)
pip <- drop(crossprod(G, pi))
in11 <- G[, 2] == 1 & G[, 3] == 1; out00 <- G[, 2] == 0 & G[, 3] == 0
cat("PIPs:", round(pip, 3), "\n")
cat("x2, x3: both in", round(sum(pi[in11]), 4), "; both out", round(sum(pi[out00]), 4),
    "; only x2", round(sum(pi[G[, 2] == 1 & G[, 3] == 0]), 4),
    "; only x3", round(sum(pi[G[, 2] == 0 & G[, 3] == 1]), 4), "\n")

# conditionals rho_j(gamma) of the dependent-Bernoulli proposal (recursive
# regressions from Sig = L D L', fitted values sum_{i<j} L_ji e_i), clamped;
# Sig = NULL: independent-Bernoulli
cond <- function(mu, Sig, d) {
  if (is.null(Sig)) return(matrix(pmin(pmax(mu, d), 1 - d), N, p, byrow = TRUE))
  R <- chol(Sig); L <- t(R / diag(R))
  E <- t(forwardsolve(L, t(sweep(G, 2, mu))))
  M <- E %*% t(L - diag(p))
  pmin(pmax(sweep(M, 2, mu, "+"), d), 1 - d)
}
qprob <- function(Rho) exp(rowSums(G * log(Rho) + (1 - G) * log(1 - Rho)))

# the coupled proposal K_q^{J_zeta}(g, g'), factor by factor: the coupling
# J_zeta = (1 - zeta) C + zeta A of Bernoulli(a), a = rho_j(g), and
# Bernoulli(b), b = rho_j(g'), divided by the margin of g_j
Kcoupled <- function(Rho, zeta) {
  K <- matrix(1, N, N)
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
Kindep <- function(Rho) matrix(qprob(Rho), N, N, byrow = TRUE)
Kads <- function() {
  K <- matrix(0, N, N); pw <- 2^(0:(p - 1)); k <- rowSums(G)
  for (s in 1:N) {
    gs <- G[s, ]; sw <- k[s] > 0 && k[s] < p; wad <- if (sw) 0.5 else 1
    for (v in 1:p) {
      t <- s + if (gs[v]) -pw[v] else pw[v]
      K[s, t] <- K[s, t] + wad / p
    }
    if (sw) for (a in which(gs == 1)) for (b in which(gs == 0)) {
      t <- s - pw[a] + pw[b]
      K[s, t] <- K[s, t] + 0.5 / (k[s] * (p - k[s]))
    }
  }
  K
}
mh <- function(K) {
  A <- pmin(1, t(pi * K) / (pi * K)); A[!is.finite(A)] <- 0
  P <- K * A; diag(P) <- 0; diag(P) <- 1 - rowSums(P)
  P[keep, keep]
}

pk <- pi[keep]; Gk <- G[keep, ]; n <- sum(keep)
in11k <- in11[keep]; out00k <- out00[keep]
measure <- function(P, name) {
  diag(P) <- 0; diag(P) <- 1 - rowSums(P)
  stopifnot(max(abs(drop(pk %*% P) - pk)) < 1e-10)
  Fb <- sweep(Gk, 2, pip)
  Z <- solve(diag(n) - P + matrix(pk, n, n, byrow = TRUE), Fb)
  s2 <- 2 * colSums(pk * Fb * Z) - colSums(pk * Fb^2)
  iat <- s2 / (pip * (1 - pip))
  A <- which(!out00k)
  hgt <- solve(diag(length(A)) - P[A, A], rep(1, length(A)))
  A1 <- which(!in11k)
  hgt1 <- solve(diag(length(A1)) - P[A1, A1], rep(1, length(A1)))
  S <- sqrt(pk) * P / rep(sqrt(pk), each = n); S <- (S + t(S)) / 2
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  data.frame(kernel = name, move = sum(pk * (1 - diag(P))), lambda2 = ev[2],
             slem = max(abs(ev[-1])), relax = 1 / (1 - max(abs(ev[-1]))),
             IAT_x2 = iat[2], IAT_x3 = iat[3], sum_avar = sum(s2),
             sum_avar_no23 = sum(s2[-(2:3)]),
             hit00 = sum(pk[A][in11k[A]] * hgt[in11k[A]]) / sum(pk[in11k]),
             hit11 = sum(pk[A1][out00k[A1]] * hgt1[out00k[A1]]) / sum(pk[out00k]),
             pip_x2 = pip[2], p_in11 = sum(pk[in11k]), p_out00 = sum(pk[out00k]))
}

Sig <- crossprod(sweep(G, 2, pip) * sqrt(pi))
Rind <- cond(pip, NULL, delta); Rdep <- cond(pip, Sig, delta)
cat("TV(q, pi): independent", round(0.5 * sum(abs(qprob(Rind) - pi)), 3),
    "; dependent", round(0.5 * sum(abs(qprob(Rdep) - pi)), 3), "\n")
cat("sup pi/q: independent", signif(max(pi / qprob(Rind)), 4),
    "; dependent", signif(max(pi / qprob(Rdep)), 4),
    "(the independence sampler's relaxation time)\n")

res <- list(); Ps <- list()
Ps$ADS <- mh(Kads()); res$ADS <- measure(Ps$ADS, "ADS")
zetas <- c(0.25, 0.5, 0.75, 1)    # zeta = 0 (comonotone) never moves
for (nm in c("ind", "dep")) {
  R <- if (nm == "ind") Rind else Rdep
  res[[paste(nm, "I")]] <- measure(mh(Kindep(R)), paste(nm, "independence"))
  for (z in zetas) {
    Ps[[paste(nm, z)]] <- mh(Kcoupled(R, z))
    res[[paste(nm, z)]] <- measure(Ps[[paste(nm, z)]], sprintf("%s J_zeta=%.2f", nm, z))
  }
}
r <- do.call(rbind, res)
best <- function(nm) zetas[which.min(sapply(zetas, function(z) res[[paste(nm, z)]]$sum_avar))]
za <- best("ind"); zc <- best("dep")
gap <- function(x) 1 - x$lambda2
for (w in c(0.1, 0.3, 0.5)) {
  m <- measure((1 - w) * Ps[[paste("ind", za)]] + w * Ps[[paste("dep", zc)]],
               sprintf("mix %.1f CABS(%.2f) + ASI(%.2f)", w, zc, za))
  m$gap_bound <- (1 - w) * gap(res[[paste("ind", za)]]) + w * gap(res[[paste("dep", zc)]])
  r <- merge(r, m, all = TRUE, sort = FALSE)
}
r <- merge(r, measure(0.7 * Ps[[paste("ind", za)]] + 0.3 * Ps$ADS,
                      sprintf("mix 0.3 ADS + ASI(%.2f)", za)), all = TRUE, sort = FALSE)
print(r, digits = 3, row.names = FALSE)
stem <- file.path(out, sprintf("exact-kernel-%s-p%d", case.name, p))
saveRDS(list(results = r, pip = pip, pi = pi, case = case.name, p = p, delta = delta), paste0(stem, ".rds"))
write.csv(r, paste0(stem, ".csv"), row.names = FALSE)

# ---- PARNI and ADS by simulation (--parni) ----
if ("--parni" %in% args) {
  omegas <- as.numeric(strsplit(opt("parni.omega", "0.7,0.9,0.97"), ",")[[1]])
  L <- as.numeric(opt("parni.iter", 1e7)); nch <- as.integer(opt("parni.chains", 8))
  b <- as.numeric(opt("parni.batch", 1e5)); nhit <- as.integer(opt("parni.hits", 1000))
  cores <- as.integer(opt("cores", 8))
  cap <- as.numeric(opt("parni.cap", 1e6)); do_ads <- opt("parni.ads", "1") == "1"
  stopifnot(L %% b == 0)
  lpi <- log(pi); pw <- 2^(0:(p - 1)); kappa <- 0.001
  ph <- kappa + (1 - 2 * kappa) * pip
  Aj <- pmin(1, ph / (1 - ph)); Dj <- pmin(1, (1 - ph) / ph); lodds <- log(ph / (1 - ph))
  bal <- function(x, barker) if (barker) 1 / (1 + exp(-x)) else exp(min(0, x))
  # one PARNI step from state s: c(new state, size of the neighbourhood)
  parni_step <- function(s, om, barker) {
    g <- G[s, ]
    k <- which(runif(p) < ifelse(g == 1, Dj, Aj)); nk <- length(k)
    if (nk == 0) return(c(s, 0))
    if (nk > 1) k <- k[sample.int(nk)]
    t <- s; lpt <- lpi[s]; lf <- 0; lr <- 0; kw <- (1 - om) * bal(0, barker); jd <- 0
    for (j in k) {
      old <- G[t, j]; t2 <- t + if (old) -pw[j] else pw[j]
      x <- lpi[t2] - lpt + (if (old) lodds[j] else -lodds[j])
      pc <- if (is.finite(x)) om * bal(x, barker) else 0
      Z <- pc + kw
      if (runif(1) * Z < pc) {
        t <- t2; lpt <- lpi[t2]; jd <- jd + 1; Zr <- om * bal(-x, barker) + kw
      } else Zr <- Z
      lf <- lf + log(Z); lr <- lr + log(Zr)
    }
    if (jd > 0 && runif(1) < exp(lf - lr)) s <- t
    c(s, nk)
  }
  kk <- rowSums(G)
  qads <- function(from, to) {
    k <- kk[from]; sw <- k > 0 && k < p
    if (sum(G[from, ] != G[to, ]) == 1) (if (sw) 0.5 else 1) / p else 0.5 / (k * (p - k))
  }
  ads_step <- function(s) {
    g <- G[s, ]; k <- kk[s]
    if (!(k > 0 && k < p) || runif(1) < 0.5) {
      v <- sample.int(p, 1); t <- s + if (g[v]) -pw[v] else pw[v]
    } else {
      a <- which(g == 1); a <- a[sample.int(length(a), 1)]
      z <- which(g == 0); z <- z[sample.int(length(z), 1)]
      t <- s - pw[a] + pw[z]
    }
    if (pi[t] > 0 && log(runif(1)) < lpi[t] - lpi[s] + log(qads(t, s)) - log(qads(s, t))) s <- t
    c(s, 1)
  }
  # batch means of the indicators, accumulated on the fly
  sim_chain <- function(step, seed) {
    set.seed(seed); s <- sample.int(N, 1, prob = pi)
    B <- matrix(0, L / b, p); acc <- numeric(p); ev <- 0; mv <- 0; bi <- 1; n <- 0
    for (it in seq_len(L)) {
      r <- step(s); mv <- mv + (r[1] != s); s <- r[1]; ev <- ev + r[2]
      acc <- acc + G[s, ]; n <- n + 1
      if (n == b) { B[bi, ] <- acc / b; acc[] <- 0; n <- 0; bi <- bi + 1 }
    }
    list(B = B, evals = ev / L, move = mv / L)
  }
  hit_time <- function(step, seed, from, to) {
    set.seed(seed); s <- sample.int(N, 1, prob = pi * from)
    for (it in 1:cap) { s <- step(s)[1]; if (to[s]) return(it) }
    NA
  }
  sim <- function(name, step) {
    t0 <- proc.time()[[3]]
    ch <- parallel::mclapply(1:nch, function(c) sim_chain(step, 100 + c),
                             mc.cores = cores, mc.preschedule = FALSE)
    Bm <- do.call(rbind, lapply(ch, `[[`, "B"))
    avar <- b * apply(Bm, 2, var)
    # the standard error of avar[2] from the spread between the chains
    av2 <- sapply(ch, function(r) b * var(r$B[, 2]))
    ht <- unlist(parallel::mclapply(1:nhit, function(h) hit_time(step, 5000 + h, in11, out00),
                                    mc.cores = cores))
    ht1 <- unlist(parallel::mclapply(1:nhit, function(h) hit_time(step, 9000 + h, out00, in11),
                                     mc.cores = cores))
    out <- data.frame(kernel = name, move = mean(sapply(ch, `[[`, "move")),
                      evals = mean(sapply(ch, `[[`, "evals")),
                      IAT_x2 = avar[2] / (pip[2] * (1 - pip[2])),
                      IAT_x2_se = sd(av2) / sqrt(nch) / (pip[2] * (1 - pip[2])),
                      IAT_x3 = avar[3] / (pip[3] * (1 - pip[3])),
                      sum_avar = sum(avar), max_pip_err = max(abs(colMeans(Bm) - pip)),
                      hit00 = mean(ht, na.rm = TRUE), hit00_se = sd(ht, na.rm = TRUE) / sqrt(sum(!is.na(ht))),
                      hit_capped = sum(is.na(ht)),
                      hit11 = mean(ht1, na.rm = TRUE),
                      hit11_se = sd(ht1, na.rm = TRUE) / sqrt(sum(!is.na(ht1))),
                      hit11_capped = sum(is.na(ht1)), pip_x2 = pip[2],
                      sec = proc.time()[[3]] - t0)
    print(out, digits = 3, row.names = FALSE)
    out
  }
  rs <- if (do_ads) list(sim(sprintf("ADS (simulated; exact IAT_x2 %.0f, hit00 %.0f)",
                                     res$ADS$IAT_x2, res$ADS$hit00), ads_step)) else list()
  for (barker in c(FALSE, TRUE)) for (om in omegas)
    rs[[length(rs) + 1]] <- sim(sprintf("PARNI %s omega=%.2f", if (barker) "Barker" else "Hastings", om),
                                function(s) parni_step(s, om, barker))
  rs <- do.call(rbind, rs)
  print(rs, digits = 3, row.names = FALSE)
  write.csv(rs, paste0(stem, "-parni.csv"), row.names = FALSE)
}
