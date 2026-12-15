# Is the posterior dependence among the inclusion indicators in blocks?
# For each tier-2 case: R runs of MCMC (add-delete-swap) of L iterations; the
# covariance of the indicators over the iterations (from the models and
# their frequencies), restricted to the uncertain variables U (PIP in
# (eps, 1 - eps)); their correlations, averaged over the runs, with the
# standard error from the spread between the runs (which allows for the
# autocorrelation of the chain); the graph with an edge where |r| > max(r0,
# 3 se); its connected components, the dependent blocks; and the share of
# the dependence that the blocks keep: under a Gaussian approximation, with
# the correlations not significant (|r| < 3 se) set to 0, the
# multi-information -log det(R)/2 of the uncertain indicators against the
# sum of those of the blocks (with every edge kept, r0 = 0, the share is
# 1, as the components are then independent).
# A proposal with one Cholesky factor per block and independent
# conditionals for the singletons costs sum(b^2) + |singletons| per draw
# instead of |U|^2.
#
#   cd tools/papers/amcmc
#   BAS_LIB=<lib> Rscript R/block-structure.R [--iter=1e6] [--runs=4]
#       [--cores=8] [--cases=FLS,tecator100,...] [--out=data/block-structure.rds]
args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
L <- as.numeric(opt("iter", "1e6"))
R <- as.integer(opt("runs", "4"))
cores <- as.integer(opt("cores", "8"))
out <- opt("out", "data/block-structure.rds")
lib <- Sys.getenv("BAS_LIB", unset = NA)
if (is.na(lib)) library(BAS) else library(BAS, lib.loc = lib)
owd <- setwd("../../benchmarks")   # cases.R reads its data relative to here
source("cases.R")
cases <- tier2_cases()
setwd(owd)
pick <- opt("cases", "")
if (nzchar(pick)) cases <- cases[strsplit(pick, ",")[[1]]]
eps <- c(0.01, 0.05)
r0 <- c(0.05, 0.1, 0.2, 0.3)

# mean and covariance of the indicators (without the intercept) over the
# iterations of one run, from the sampled models and their frequencies, in
# chunks of models so that the indicator matrix stays small
ind_moments <- function(f, p) {
  w <- f$freq / sum(f$freq)
  S1 <- numeric(p); S2 <- matrix(0, p, p)
  idx <- split(seq_along(w), ceiling(seq_along(w) / 2e4))
  for (k in idx) {
    G <- matrix(0, length(k), p)
    for (i in seq_along(k)) {
      v <- f$which[[k[i]]]; v <- v[v > 0]
      if (length(v)) G[i, v] <- 1
    }
    S1 <- S1 + colSums(G * w[k])
    S2 <- S2 + crossprod(G * sqrt(w[k]))
  }
  list(mean = S1, cov = S2 - tcrossprod(S1), n_models = length(w))
}

# -log det(R)/2 of a correlation matrix, shrunk toward I just enough to be
# positive definite (the thresholded matrix may not be)
mi <- function(Rm) {
  if (length(Rm) <= 1) return(0)
  ev <- eigen(Rm, symmetric = TRUE, only.values = TRUE)$values
  lam <- max(0, (1e-3 - min(ev)) / (1 - min(ev)))
  -0.5 * sum(log((1 - lam) * ev + lam))
}

# connected components of the graph with adjacency matrix A (logical)
components <- function(A) {
  n <- nrow(A); comp <- integer(n); k <- 0
  for (s in seq_len(n)) if (comp[s] == 0) {
    k <- k + 1; comp[s] <- k; todo <- s
    while (length(todo)) {
      v <- todo[1]; todo <- todo[-1]
      nb <- which(A[v, ] & comp == 0)
      comp[nb] <- k; todo <- c(todo, nb)
    }
  }
  comp
}

one_case <- function(case) {
  p <- ncol(case$data) - 1
  t0 <- proc.time()[["elapsed"]]
  runs <- parallel::mclapply(seq_len(R), function(r) {
    set.seed(2000 + r)
    f <- bas.lm(case$formula, data = case$data, method = "MCMC",
                MCMC.iterations = L, burnin.iterations = L / 10)
    ind_moments(f, p)
  }, mc.cores = min(cores, R))
  secs <- proc.time()[["elapsed"]] - t0
  vn <- colnames(model.matrix(case$formula, case$data))[-1]
  pip <- rowMeans(sapply(runs, `[[`, "mean"))
  res <- list(case = case$name, p = p, L = L, runs = R, secs = secs, pip = pip,
              names = vn, n_models = sapply(runs, `[[`, "n_models"), by = list(),
              rbar = list(), r_se = list())
  for (e in eps) {
    U <- which(pip > e & pip < 1 - e)
    if (length(U) < 2) next
    rr <- sapply(runs, function(m) {
      C <- m$cov[U, U]; s <- sqrt(pmax(diag(C), 0))
      r <- C / outer(s, s); r[!is.finite(r)] <- 0; diag(r) <- 1
      as.vector(r)
    })
    rbar <- matrix(rowMeans(rr), length(U)); se <- matrix(apply(rr, 1, sd) / sqrt(R), length(U))
    dimnames(rbar) <- list(vn[U], vn[U])
    Rsig <- rbar * (abs(rbar) > 3 * se); diag(Rsig) <- 1
    mi_all <- mi(Rsig)
    for (c0 in r0) {
      A <- abs(rbar) > pmax(c0, 3 * se); diag(A) <- FALSE
      comp <- components(A)
      b <- tabulate(comp)
      within <- outer(comp, comp, "==")
      off <- upper.tri(A)
      mi_b <- sum(vapply(which(b > 1), function(k) mi(Rsig[comp == k, comp == k]),
                         numeric(1)))
      res$by[[paste(e, c0)]] <- data.frame(
        eps = e, r0 = c0, nU = length(U), edges = sum(A[off]),
        blocks = sum(b > 1), largest = max(b), singletons = sum(b == 1),
        cost = (sum(b[b > 1]^2) + sum(b == 1)) / length(U)^2,
        mi_all = mi_all, kept = if (mi_all > 0) mi_b / mi_all else NA,
        max_between = if (any(off & !within)) max(abs(rbar[off & !within])) else 0,
        blocks_list = I(list(lapply(which(b > 1), function(k) vn[U][comp == k]))))
    }
    res$rbar[[as.character(e)]] <- rbar
    res$r_se[[as.character(e)]] <- se
  }
  res
}

all <- list()
for (nm in names(cases)) {
  cat(nm, "... "); all[[nm]] <- one_case(cases[[nm]])
  cat(round(all[[nm]]$secs), "s\n")
}
saveRDS(all, out)

# the summary: one row per case, threshold and eps
tab <- do.call(rbind, lapply(all, function(x) do.call(rbind, lapply(x$by, function(d)
  cbind(case = x$case, p = x$p, d[, setdiff(names(d), "blocks_list")])))))
rownames(tab) <- NULL
num <- c("cost", "mi_all", "kept", "max_between")
options(width = 200)
tab[num] <- lapply(tab[num], round, 3)
print(tab, row.names = FALSE)
cat("\nBlocks with eps = 0.01, r0 = 0.1 (largest first, at most 4 per case):\n")
for (x in all) {
  d <- x$by[["0.01 0.1"]]; if (is.null(d)) next
  bl <- d$blocks_list[[1]]; bl <- bl[order(-lengths(bl))]
  cat(x$case, ":", if (!length(bl)) "none" else
      paste(sapply(head(bl, 4), function(v) paste0("{", paste(v, collapse = " "), "}")),
            collapse = "  "), "\n")
}
