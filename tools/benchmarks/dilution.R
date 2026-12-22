# Dilution: a group of k nearly collinear predictors of which exactly one
# belongs in the model.  Each PIP of the group is about 1/k, and with k >= 3
# the median probability model leaves them all out, although the null model
# has almost no posterior probability.  A sampler must swap one member of the
# group for another, which flipping one indicator at a time can do only
# through the null model or a model with two members, both improbable.
#
# Design (exactly symmetric, so the PIPs of the group are equal): n (--n, 100);
# z, the e_j and the noise u orthonormal (times sqrt(n)) and orthogonal to
# the intercept; x_j = z + s e_j for j <= k, x_j = e_j for k < j <= p;
# y = b z + u.  Defaults s = 0.1, b = 0.5, p = 12.  The posterior is exact
# at any p: a model's R^2 depends only on m, its number of group members,
# R^2 = b^2 m / {(m + s^2)(1 + b^2)}, and the other predictors add nothing,
# so the posterior is a sum over (m, number of others), with the JZS Bayes
# factor by quadrature; for p <= 14 it is checked against enumeration.
# Prior: bas.lm's defaults, JZS and beta-binomial(1, 1).
#
# --design=pairs: the group is k suppressor pairs, u_j = z + c t_j and
# v_j = t_j + s e_j (columns 2j - 1 and 2j), with t_j, e_j orthonormal; a
# member alone predicts y poorly (v_j not at all), the two together recover
# z up to c s e_j, and exactly one pair belongs in the model.  Moving from
# one pair to another changes four indicators.  The R^2 of a model depends
# only on the numbers of pairs with both members, u only and v only (by
# symmetry), computed from the data for one representative model of each
# kind; the posterior is a sum over these and the number of others.  --c
# (default 1).  "Exactly one" is then exactly one complete pair and no
# other member of the group.
#
# Samplers, with the burnins of run.R: ADS ("MCMC", burnin M / 4), CRAB
# ("AMCMC", burnin and training M / 4 each, otherwise defaults: coupled
# burnin kernel, two chains), ASI and PARNI (burnin M / 2, defaults), 2M
# iterations after the burnin, --seeds replicates, M in 2^--log2M.  CRAB
# variants: CRAB-burnADS and CRAB-burnASI (amcmc.control$burnin
# "add-delete-swap" or "ASI"), CRAB-sparse (q0 = 0.1 for both chains).
# --methods selects (default ADS,CRAB,ASI,PARNI).  For each run: the RMSE of the PIPs, the
# largest error in the PIPs of the group, the estimate of P(exactly one
# member of the group), whether the estimated median probability model is
# the true one (the null model, for k >= 3), and the CPU time.
#   Rscript tools/benchmarks/dilution.R --lib=<lib> --out=<dir> [--k=3,12] [--n=100]
#     [--p=12] [--s=0.1] [--b=0.5] [--seeds=20] [--log2M=10,12,14] [--cores=8]
# Writes <out>/dilution-truth.csv, dilution.csv (runs) and
# dilution-summary.csv (means by case, sampler and M).
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NULL); out <- opt("out", "dilution")
ks <- as.integer(strsplit(opt("k", "3,12"), ",")[[1]])
p <- as.integer(opt("p", 12)); s <- as.numeric(opt("s", 0.1)); b <- as.numeric(opt("b", 0.5))
n_obs <- as.integer(opt("n", 100))
design <- opt("design", "single"); cc <- as.numeric(opt("c", 1))
G <- function(k) if (design == "pairs") 2 * k else k   # size of the group
seeds <- as.integer(opt("seeds", 20)); cores <- as.integer(opt("cores", 8))
Ms <- 2^as.numeric(strsplit(opt("log2M", "10,12,14"), ",")[[1]])
suppressMessages(if (!is.null(lib)) library(BAS, lib.loc = lib) else library(BAS))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

dilution_data <- function(k, n = n_obs, seed = 1) {
  set.seed(seed)
  Q <- qr.Q(qr(cbind(1, matrix(rnorm(n * (p + 2)), n))))[, -1] * sqrt(n)
  z <- Q[, 1]; u <- Q[, 2]; E <- Q[, 3:(p + 2)]
  X <- if (design == "pairs") {
    Tm <- E[, 1:k, drop = FALSE]; Em <- E[, k + 1:k, drop = FALSE]
    cbind(do.call(cbind, lapply(seq_len(k), function(j)
            cbind(z + cc * Tm[, j], Tm[, j] + s * Em[, j]))),
          if (p > 2 * k) E[, (2 * k + 1):p])
  } else cbind(sapply(seq_len(k), function(j) z + s * E[, j]),
               if (p > k) E[, (k + 1):p])
  colnames(X) <- paste0("x", 1:p)
  data.frame(y = b * z + u, X)
}
# the state of the group in each model: m members (single) or, for pairs,
# the numbers of complete pairs (nb), u only (nu) and v only (nv)
group_state <- function(W, k) {
  if (design == "pairs") {
    U <- W[, 2 * (1:k) - 1, drop = FALSE]; V <- W[, 2 * (1:k), drop = FALSE]
    data.frame(nb = rowSums(U * V), nu = rowSums(U * (1 - V)), nv = rowSums((1 - U) * V))
  } else data.frame(m = rowSums(W[, 1:k, drop = FALSE]))
}
exactly_one <- function(st) if (design == "pairs") st$nb == 1 & st$nu == 0 & st$nv == 0 else st$m == 1
group_empty <- function(st) if (design == "pairs") st$nb + st$nu + st$nv == 0 else st$m == 0
# posterior summaries from a fit: PIPs and P(exactly one of the group), with
# the model weights w (MCMC frequencies, or the exact probabilities)
summaries <- function(f, w, k) {
  W <- t(vapply(f$which, function(m) as.numeric(1:p %in% m), numeric(p)))
  st <- group_state(W, k)
  list(pip = drop(crossprod(W, w)), p1 = sum(w[exactly_one(st)]), p0 = sum(w[group_empty(st)]))
}

# exact posterior by symmetry: model = (m group members, r others); JZS
# (Zellner-Siow, g ~ IG(1/2, n/2)) Bayes factor against the null, by quadrature
logBF_jzs <- function(R2, d, n) {
  if (d == 0) return(0)
  f <- function(lg) { g <- exp(lg)
    exp((n - 1 - d) / 2 * log1p(g) - (n - 1) / 2 * log1p(g * (1 - R2)) +
        dgamma(1 / g, 1 / 2, rate = n / 2, log = TRUE) - 2 * log(g) + lg - C) }
  lgs <- seq(-20, 30, length.out = 4001); C <- 0
  v <- (n - 1 - d) / 2 * log1p(exp(lgs)) - (n - 1) / 2 * log1p(exp(lgs) * (1 - R2)) +
       dgamma(exp(-lgs), 1 / 2, rate = n / 2, log = TRUE) - lgs
  C <- max(v); log(integrate(f, -20, 30, subdivisions = 2000, rel.tol = 1e-10)$value) + C
}
exact_dilution <- function(n, p, k, s, b) {
  R2 <- function(m) if (m == 0) 0 else b^2 * m / ((m + s^2) * (1 + b^2))
  grid <- expand.grid(m = 0:k, r = 0:(p - k)); grid$d <- grid$m + grid$r
  grid$lbf <- mapply(function(m, d) logBF_jzs(R2(m), d, n), grid$m, grid$d)
  grid$lprior <- -log(p + 1) - lchoose(p, grid$d)                   # BB(1,1), per model
  grid$lcount <- lchoose(k, grid$m) + lchoose(p - k, grid$r)       # models in the class
  lw <- grid$lbf + grid$lprior + grid$lcount; w <- exp(lw - max(lw)); w <- w / sum(w)
  grid$post <- w                                                    # mass of each class
  pip_group <- sum(w * grid$m / k); pip_other <- if (p > k) sum(w * grid$r / (p - k)) else NA
  list(grid = grid, pip_group = pip_group, pip_other = pip_other,
       p1 = sum(w[grid$m == 1]), p2plus = sum(w[grid$m >= 2]), p0 = sum(w[grid$m == 0]))
}
# suppressor pairs: R^2 by kind of model, from a representative model
exact_pairs <- function(d, n, p, k) {
  y <- d$y - mean(d$y); X <- scale(as.matrix(d[, -1]), scale = FALSE); tss <- sum(y^2)
  combos <- expand.grid(nb = 0:k, nu = 0:k, nv = 0:k); combos <- combos[rowSums(combos) <= k, ]
  combos$R2 <- apply(combos, 1, function(x) {
    j <- c(if (x[1] > 0) as.vector(rbind(2 * (1:x[1]) - 1, 2 * (1:x[1]))),
           if (x[2] > 0) 2 * (x[1] + 1:x[2]) - 1,
           if (x[3] > 0) 2 * (x[1] + x[2] + 1:x[3]))
    if (length(j) == 0) 0 else 1 - sum(qr.resid(qr(X[, j, drop = FALSE]), y)^2) / tss
  })
  grid <- merge(combos, data.frame(r = 0:(p - 2 * k)))
  grid$d <- 2 * grid$nb + grid$nu + grid$nv + grid$r
  key <- paste(round(grid$R2, 12), grid$d); uk <- !duplicated(key)
  lbf <- setNames(mapply(function(R2, dd) logBF_jzs(R2, dd, n), grid$R2[uk], grid$d[uk]), key[uk])
  grid$lbf <- lbf[key]
  grid$lprior <- -log(p + 1) - lchoose(p, grid$d)
  grid$lcount <- lfactorial(k) - lfactorial(grid$nb) - lfactorial(grid$nu) - lfactorial(grid$nv) -
                 lfactorial(k - grid$nb - grid$nu - grid$nv) + lchoose(p - 2 * k, grid$r)
  lw <- grid$lbf + grid$lprior + grid$lcount; w <- exp(lw - max(lw)); w <- w / sum(w)
  grid$post <- w
  one <- grid$nb == 1 & grid$nu == 0 & grid$nv == 0
  list(grid = grid, pip_u = sum(w * (grid$nb + grid$nu)) / k,
       pip_v = sum(w * (grid$nb + grid$nv)) / k,
       pip_other = if (p > 2 * k) sum(w * grid$r) / (p - 2 * k) else NA,
       p1 = sum(w[one]), p2plus = sum(w[grid$nb >= 2]),
       p0 = sum(w[grid$nb + grid$nu + grid$nv == 0]),
       p_partial = sum(w[grid$nu + grid$nv > 0]))
}
truth <- list(); trows <- NULL
for (k in ks) {
  d <- dilution_data(k)
  if (design == "pairs") {
    e <- exact_pairs(d, n_obs, p, k)
    e$pip_group <- c(e$pip_u, e$pip_v)
    sm <- list(pip = c(rep(c(e$pip_u, e$pip_v), k), rep(e$pip_other, p - 2 * k)),
               p1 = e$p1, p0 = e$p0)
  } else {
    e <- exact_dilution(n_obs, p, k, s, b)
    sm <- list(pip = c(rep(e$pip_group, k), rep(e$pip_other, p - k)), p1 = e$p1, p0 = e$p0)
  }
  enum_check <- NA
  if (p <= 14) {   # check the formula against enumeration
    f <- bas.lm(y ~ ., data = d, method = "BAS", n.models = 2^p)
    enum_check <- max(abs(summaries(f, f$postprobs, k)$pip - sm$pip))
  }
  truth[[as.character(k)]] <- c(sm, list(data = d))
  trows <- rbind(trows, data.frame(design = design, n = n_obs, p = p, k = k,
    pip_group = e$pip_group[1], pip_group2 = e$pip_group[length(e$pip_group)],
    pip_other = e$pip_other, p_exactly_one = e$p1, p_two_or_more = e$p2plus,
    p_none = e$p0, mpm_is_null = all(sm$pip < 0.5), enum_check = enum_check))
}
write.csv(trows, file.path(out, "dilution-truth.csv"), row.names = FALSE)
print(trows)

one <- function(k, method, M, seed) {
  tr <- truth[[as.character(k)]]; d <- tr$data
  set.seed(seed)
  crab <- function(...) bas.lm(y ~ ., data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                                burnin.iterations = M / 4, train.iterations = M / 4, ...)
  t <- system.time(f <- switch(method,
    ADS = bas.lm(y ~ ., data = d, method = "MCMC", MCMC.iterations = 2 * M,
                 burnin.iterations = M / 4),
    CRAB = crab(),
    "CRAB-burnADS" = crab(amcmc.control = list(burnin = "add-delete-swap")),
    "CRAB-burnASI" = crab(amcmc.control = list(burnin = "ASI")),
    "CRAB-sparse" = crab(amcmc.control = list(q0 = c(0.1, 0.1))),
    ASI = bas.lm(y ~ ., data = d, method = "ASI", MCMC.iterations = 2 * M,
                 burnin.iterations = M / 2),
    PARNI = bas.lm(y ~ ., data = d, method = "PARNI", MCMC.iterations = 2 * M,
                   burnin.iterations = M / 2)))[[3]]
  sm <- summaries(f, f$freq / sum(f$freq), k)
  data.frame(design = design, k = k, method = method, M = M, seed = seed, cpu = t,
             rmse = sqrt(mean((sm$pip - tr$pip)^2)),
             err_group = max(abs(sm$pip[1:G(k)] - tr$pip[1:G(k)])),
             p1 = sm$p1, err_p1 = sm$p1 - tr$p1,
             mpm_right = all((sm$pip >= 0.5) == (tr$pip >= 0.5)),
             n_models = length(f$which))
}
methods <- strsplit(opt("methods", "ADS,CRAB,ASI,PARNI"), ",")[[1]]
jobs <- expand.grid(seed = seq_len(seeds), M = Ms, method = methods,
                    k = ks, stringsAsFactors = FALSE)
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(jobs)), function(i)
  with(jobs[i, ], one(k, method, M, seed)), mc.cores = cores, mc.preschedule = FALSE))
write.csv(res, file.path(out, "dilution.csv"), row.names = FALSE)
sm <- aggregate(cbind(rmse, rmse_se = rmse, err_group, err_p1_abs = abs(err_p1), mpm_right, cpu) ~ k + method + M,
                res, mean)
sm$rmse_se <- aggregate(rmse ~ k + method + M, res, function(x) sd(x) / sqrt(length(x)))$rmse
write.csv(sm, file.path(out, "dilution-summary.csv"), row.names = FALSE)
print(sm[order(sm$k, sm$M, sm$rmse), ], row.names = FALSE, digits = 3)
