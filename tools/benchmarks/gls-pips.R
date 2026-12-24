# PIPs over repeated runs, as in Griffin, Latuszynski and Steel (2021,
# supplement Sec. 5.1): their prior (beta | sigma^2 ~ N(0, sigma^2 g I),
# g = 100, on the centred, unscaled predictors, a flat intercept,
# p(sigma^2) ~ 1/sigma^2, and independent inclusion with probability
# h = 0.05: ridge_fixed(100, scaled.X = FALSE), Bernoulli(0.05)) for
# add-delete-swap MCMC (ADS), CABS (AMCMC, two chains), ASI and PARNI (burnin
# M/2, as ASI); --methods=
# also takes CABS-H, the hybrid (amcmc.control$active = --active, default 100), and
# CABS-G, CABS with amcmc.control$batch.growth = --growth (default 1/8; the
# same seeds as CABS, so the two are paired); and CABS variants named
# CABS[-r][-n<c>p]: -r, amcmc.control$delta.relative = --rel (default 0.5),
# the bound of each conditional relative to the variable's mean; -n<c>p,
# lambda = p + 1 + c p, a prior on the covariance of the indicators worth c p
# observations (the default of BAS is c = 64), e.g. CABS-r-n8p (paired with
# CABS); -l<d> (last), amcmc.control$local = d / 10, e.g. CABS-l3 (-a<d>: with local.moves = "ASI");
# CABS-H-r, CABS-H-n8p, CABS-H-l3, ... are the same variants of the hybrid
# (paired with CABS-H).  Other
# priors: --beta=hg-scaled is ridge_hyper_g(a, scaled.X = TRUE) (--a, default
# 3: the standardized predictors, with the hyper-g prior on g), and
# --gamma=bb is beta.binomial(1, 1) and --gamma=bb5 beta.binomial(1, (p - 5)/5)
# (an expected 5 variables, as Bernoulli(5/p), but with the dependence of
# the beta-binomial); use a separate --out for each prior.
#
#   # repeated runs at one budget (cached; rerun to add reps)
#   Rscript tools/benchmarks/gls-pips.R --case=tecator100 --M=16384 --reps=200 \
#     --cores=8 --lib=<lib> --out=<dir>
#   # reference: --ref.chains runs of --ref.method (ADS, ASI or TGS, weighted
#   # tempered Gibbs sampling with its Rao-Blackwellized PIPs) with
#   # --ref.iterations iterations each (burnin: a tenth; TGS a hundredth)
#   Rscript tools/benchmarks/gls-pips.R --reference --case=tecator100 \
#     --ref.method=ADS --ref.iterations=1e8 --ref.chains=8 --cores=8 \
#     --lib=<lib> --out=<dir>
#   # figures for one budget, and the table of errors over all budgets
#   Rscript tools/benchmarks/gls-pips.R --plot --case=tecator100 --M=16384 --out=<dir>
#   Rscript tools/benchmarks/gls-pips.R --summary --out=<dir>
#
# Cases: those of tier 2 (cases.R; the main effects of Boston103,
# concrete91 and protein88 are standardized before the products are formed)
# and concrete91raw, the construction of GLS's run_concrete.m: the 8
# components and the logs of cement, water, coarse, fine and age, with the
# products of the raw variables (centred by bas.lm(), not scaled).  GLS give
# code only for tecator and concrete; for Boston and protein their scaling
# is not known.
#
# Each run is cached in <out>/runs/<case>-<method>-M<M>-<rep>.rds (PIPs,
# CPU time, models), the reference in <out>/ref/<case>-<method>-<chain>.rds.  --plot
# makes <out>/<case>-M<M>-pips.pdf (two runs against each other for each
# method) and -pips-box.pdf (for each variable, the 10% to 90% range of the
# runs as a box and their range as a line, as GLS's central 80% and tails;
# the dash is the reference, or the mean of all runs without one).
# --summary writes <out>/summary.csv: for each case, method and budget, the
# RMS over variables of the run-to-run sd and of the error against the
# reference, the median CPU time, and the efficiency against ADS at equal
# time (MSE x time of ADS over that of the method; above 1 is better).  The
# reference is the ADS one when there is one (else ASI's); with both,
# ref.diff is the RMS difference between their PIPs, and ref.max.diff the
# largest (the references disagree when it is large compared with ref.rms.se).  The
# budgets are those of tier 2 (run.R): MCMC.iterations = 2M, burnin M/4
# (ASI M/2) and training M/4.

args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
case.name <- opt("case", "tecator100")
M <- as.numeric(opt("M", 2^14))
reps <- as.integer(opt("reps", 10))
cores <- as.integer(opt("cores", 8))
lib <- opt("lib", NULL)
out <- opt("out", "gls-pips")
methods <- strsplit(opt("methods", "ADS,CABS,ASI"), ",")[[1]]
g <- as.numeric(opt("g", 100))
h <- as.numeric(opt("h", 0.05))
beta.opt <- opt("beta", "gls")
gamma.opt <- opt("gamma", "bern")
a.hg <- as.numeric(opt("a", 3))
ref.iterations <- as.numeric(opt("ref.iterations", 1e7))
ref.chains <- as.integer(opt("ref.chains", 4))
ref.method <- opt("ref.method", "ADS")
mode <- if ("--plot" %in% args) "plot" else if ("--summary" %in% args) "summary" else
  if ("--reference" %in% args) "reference" else "runs"

suppressMessages(if (is.null(lib)) library(BAS) else library(BAS, lib.loc = lib))
for (d in c("runs", "ref")) dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)

# the simulation of Yang, Wainwright and Jordan (2016), used by Griffin et
# al. (2021, Section 4.1): rows of X i.i.d. N(0, Sigma), Sigma_jk =
# rho^|j - k| (unit variances), y = X beta + N(0, 1) errors, with
# beta = SNR sqrt(log(p) / n) (2, -3, 2, 2, -3, 3, -2, 3, -2, 3, 0, ..., 0).
# Name: ywj_n<n>_p<p>_r<rho>_s<SNR>, e.g. ywj_n500_p500_r0.6_s1; the data
# set is fixed by the name (seed from it), so every run sees the same data.
ywj.case <- function(name) {
  v <- as.numeric(regmatches(name, regexec(
    "^ywj_n([0-9]+)_p([0-9]+)_r([0-9.]+)_s([0-9.]+)$", name))[[1]][-1])
  n <- v[1]; p <- v[2]; rho <- v[3]; snr <- v[4]
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(sum(utf8ToInt(name) * seq_along(utf8ToInt(name))))
  X <- matrix(0, n, p)
  X[, 1] <- rnorm(n)
  for (j in 2:p) X[, j] <- rho * X[, j - 1] + sqrt(1 - rho^2) * rnorm(n)
  beta <- c(2, -3, 2, 2, -3, 3, -2, 3, -2, 3) * snr * sqrt(log(p) / n)
  y <- drop(X[, 1:10] %*% beta) + rnorm(n)
  colnames(X) <- paste0("x", seq_len(p))
  if (p <= 2000)
    return(list(name = name, formula = y ~ ., data = data.frame(y = y, X), true = 1:10, p = p))
  # large p: X as a matrix column (y ~ . would make R's terms() build a
  # (p + 1) x p matrix); the variables are then named Xx1, ...
  d <- data.frame(y = y)
  d$X <- X
  list(name = name, formula = y ~ X, data = d, true = 1:10, p = p)
}

get.case <- function(name) {
  if (grepl("^ywj_", name)) return(ywj.case(name))
  source(file.path("tools", "benchmarks", "cases.R"), local = TRUE)
  if (name == "concrete91raw") {
    cc <- read.csv(file.path(bench_data_dir(), "concrete.csv"))
    cx <- as.matrix(cc[, setdiff(names(cc), "strength")])
    for (v in c("cement", "water", "coarse", "fine", "age")) {
      cx <- cbind(cx, setNames(data.frame(log(cc[[v]])), paste0("lg", v)))
    }
    cx <- as.matrix(cx)
    out <- cx
    for (i in 1:(ncol(cx) - 1)) for (j in (i + 1):ncol(cx)) {
      out <- cbind(out, cx[, i] * cx[, j])
      colnames(out)[ncol(out)] <- paste0(colnames(cx)[i], "x", colnames(cx)[j])
    }
    return(list(name = name, formula = y ~ ., data = data.frame(y = cc$strength, out)))
  }
  cs <- Filter(function(cs) cs$name == name, tier2_cases())
  if (!length(cs)) stop("unknown case ", name)
  cs[[1]]
}

kappa <- as.numeric(opt("kappa", 2))
# the number of candidate predictors of a case
case.p <- function(case)
  if (!is.null(case$p)) case$p else ncol(model.matrix(case$formula, case$data)) - 1
# the prior on the coefficients; ywj: the g-prior with g = p^3 of Yang,
# Wainwright and Jordan (2016, Section 3.4.1); jzs: Zellner-Siow ("JZS")
if (!beta.opt %in% c("gls", "hg-scaled", "ywj", "jzs")) stop("--beta must be gls, hg-scaled, ywj or jzs")
case.prior <- function(case) switch(beta.opt,
  "gls" = ridge_fixed(g, scaled.X = FALSE),
  "hg-scaled" = ridge_hyper_g(a.hg, scaled.X = TRUE),
  "ywj" = "g-prior",
  "jzs" = "JZS")
# its g (bas.lm's alpha; NULL for the ridge priors, which carry their own)
case.alpha <- function(case) if (beta.opt == "ywj") case.p(case)^3 else NULL
# the model prior for a case with p predictors
model.prior <- function(case) {
  p <- if (!is.null(case$p)) case$p else ncol(model.matrix(case$formula, case$data)) - 1
  n <- nrow(case$data)
  switch(gamma.opt,
    "bern" = Bernoulli(h),
    "h10p" = Bernoulli(10 / p),
    "bb" = beta.binomial(1, 1),
    "bb5" = beta.binomial(1, (p - 5) / 5),
    # p > n: the truncated counterpart of Bernoulli(10/p) (10 expected)
    "tp10" = tr.poisson(10, n - 1),
    # YWJ's sparsity prior, pi(gamma) proportional to p^(-kappa |gamma|) for
    # |gamma| <= s0 = 100 (--kappa, default 2): tr.power.prior, a prior on
    # the models since BAS 2.0.0's issue-#97 version was replaced
    # (2026-12-23; before, this was Bernoulli(1 / (1 + p^kappa)), the same
    # up to the truncation)
    "ywj" = tr.power.prior(kappa, 100),
    stop("--gamma must be bern, h10p, tp10, ywj, bb or bb5"))
}
prior.lab <- paste0(
  switch(beta.opt, "gls" = sprintf("ridge, g = %g, unscaled X", g),
         "ywj" = "g-prior, g = p^3", "jzs" = "Zellner-Siow (JZS)",
         "hg-scaled" = sprintf("ridge, hyper-g (a = %g) on g, scaled X", a.hg)),
  "; ", switch(gamma.opt, "bern" = sprintf("Bernoulli(%g)", h), "h10p" = "Bernoulli(10/p)",
               "tp10" = "truncated Poisson(10), at most n - 1",
               "ywj" = sprintf("p^(-%g |gamma|)", kappa),
               "bb" = "beta-binomial(1, 1)",
               "bb5" = "beta-binomial(1, (p - 5)/5)"))
tm.cpu <- function(t0) {
  tm <- proc.time() - t0
  tm[["user.self"]] + tm[["sys.self"]]
}

run.file <- function(case.name, method, M, rep) {
  file.path(out, "runs", sprintf("%s-%s-M%d-%03d.rds", case.name, method, M, rep))
}

one.run <- function(case, method, rep) {
  file <- run.file(case$name, method, M, rep)
  if (file.exists(file)) return(readRDS(file))
  base <- sub("-G$", "", sub("^CABS(-H)?(-r)?(-n[0-9]+p)?(-[lam][0-9])?$", "CABS\\1", method))
  set.seed(1000 * rep + match(base, c("ADS", "CABS", "ASI", "CABS-H", "PARNI")))
  mp <- model.prior(case)
  f <- case$formula
  d <- case$data
  t0 <- proc.time()
  if (grepl("^CABS(-H)?(-r)?(-n[0-9]+p)?(-[lam][0-9])?$", method) && !method %in% c("CABS", "CABS-H")) {
    pv <- if (!is.null(case$p)) case$p else ncol(model.matrix(f, d)) - 1
    ctl <- if (grepl("-r", method)) list(delta.relative = as.numeric(opt("rel", 0.5))) else list()
    if (grepl("^CABS-H", method)) ctl$active <- as.integer(opt("active", 100))
    lc <- regmatches(method, regexpr("(?<=-[lam])[0-9]$", method, perl = TRUE))
    if (length(lc)) ctl$local <- as.numeric(lc) / 10
    if (grepl("-a[0-9]$", method)) ctl$local.moves <- "ASI"
    # -m<d>: both PARNI's and ASI's moves, d / 20 each
    if (grepl("-m[0-9]$", method)) ctl$local.moves <- c("PARNI", "ASI")
    n0 <- regmatches(method, regexpr("[0-9]+(?=p(-[lam][0-9])?$)", method, perl = TRUE))
    lam <- if (length(n0)) pv + 1 + as.numeric(n0) * pv else NULL
    fit <- bas.lm(f, data = d, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp, method = "AMCMC",
                  MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 4),
                  train.iterations = max(1, M %/% 4), coefficients = FALSE,
                  lambda = lam, amcmc.control = ctl)
  } else fit <- switch(method,
    "ADS" = bas.lm(f, data = d, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp, method = "MCMC",
                   MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 4),
                   coefficients = FALSE),
    "CABS" = bas.lm(f, data = d, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp, method = "AMCMC",
                    MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 4),
                    train.iterations = max(1, M %/% 4), coefficients = FALSE),
    "CABS-G" = bas.lm(f, data = d, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp, method = "AMCMC",
                      MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 4),
                      train.iterations = max(1, M %/% 4), coefficients = FALSE,
                      amcmc.control = list(batch.growth = as.numeric(opt("growth", 1/8)))),
    # the hybrid: an active set of at most --active variables (default 100)
    "CABS-H" = bas.lm(f, data = d, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp, method = "AMCMC",
                      MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 4),
                      train.iterations = max(1, M %/% 4), coefficients = FALSE,
                      amcmc.control = list(active = as.integer(opt("active", 100)))),
    "ASI" = bas.lm(f, data = d, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp, method = "ASI",
                   MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 2),
                   coefficients = FALSE),
    "PARNI" = bas.lm(f, data = d, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp, method = "PARNI",
                     MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 2),
                     coefficients = FALSE),
    stop("unknown method ", method)
  )
  res <- list(case = case$name, method = method, rep = rep, M = M,
              pip = fit$probne0[-1], names = fit$namesx[-1], cpu = tm.cpu(t0),
              n.models = fit$n.models, size = sum(fit$probne0[-1]))
  saveRDS(res, file)
  res
}

read.runs <- function(case.name = NULL) {
  pat <- if (is.null(case.name)) "\\.rds$" else sprintf("^%s-.*\\.rds$", case.name)
  lapply(list.files(file.path(out, "runs"), pattern = pat, full.names = TRUE), readRDS)
}

read.ref <- function(case.name, method = c("ADS", "ASI")) {
  for (m in method) {
    files <- list.files(file.path(out, "ref"),
                        pattern = sprintf("^%s-%s-[0-9]+\\.rds$", case.name, m),
                        full.names = TRUE)
    if (length(files)) break
  }
  if (!length(files)) return(NULL)
  rr <- lapply(files, readRDS)
  P <- do.call(rbind, lapply(rr, `[[`, "pip"))
  list(pip = colMeans(P), se = apply(P, 2, sd) / sqrt(nrow(P)), chains = nrow(P),
       method = m)
}

if (mode == "runs") {
  case <- get.case(case.name)
  grid <- expand.grid(rep = seq_len(reps), method = methods, stringsAsFactors = FALSE)
  res <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    one.run(case, grid$method[i], grid$rep[i])
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) print(res[bad])
  tab <- do.call(rbind, lapply(res[!bad], function(r) {
    data.frame(method = r$method, cpu = r$cpu, n.models = r$n.models, size = r$size)
  }))
  cat(case.name, "M =", M, "\n")
  print(aggregate(cbind(cpu, n.models, size) ~ method, tab, median))
  quit(save = "no")
}

if (mode == "reference") {
  case <- get.case(case.name)
  res <- parallel::mclapply(seq_len(ref.chains), function(k) {
    file <- file.path(out, "ref", sprintf("%s-%s-%d.rds", case.name, ref.method, k))
    if (file.exists(file)) return(readRDS(file))
    set.seed(777 + k)
    mp <- model.prior(case)
    t0 <- proc.time()
    tgs <- ref.method == "TGS"
    fit <- bas.lm(case$formula, data = case$data, prior = case.prior(case), alpha = case.alpha(case), modelprior = mp,
                  method = c(ADS = "MCMC", ASI = "ASI", TGS = "TGS")[[ref.method]],
                  MCMC.iterations = ref.iterations,
                  burnin.iterations = ref.iterations / if (tgs) 100 else 10,
                  coefficients = FALSE,
                  tgs.control = if (tgs) list(keep.models = FALSE) else list())
    r <- list(pip = fit$probne0[-1], cpu = tm.cpu(t0), iterations = ref.iterations,
              pip.freq = if (tgs) fit$probne0.MCMC[-1], ess = if (tgs) fit$ess)
    saveRDS(r, file)
    r
  }, mc.cores = min(cores, ref.chains), mc.preschedule = FALSE)
  ref <- read.ref(case.name, ref.method)
  cat(case.name, ":", ref.method, "reference from", ref$chains, "chains; max se of the PIPs",
      signif(max(ref$se), 3), "; RMS se", signif(sqrt(mean(ref$se^2)), 3), "\n")
  quit(save = "no")
}

summ <- function(runs, ref) {
  key <- unique(do.call(rbind, lapply(runs, function(r) data.frame(method = r$method, M = r$M))))
  v <- list()
  out <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
    rr <- Filter(function(r) r$method == key$method[i] && r$M == key$M[i], runs)
    P <- do.call(rbind, lapply(rr, `[[`, "pip"))
    target <- if (is.null(ref)) colMeans(P) else ref$pip
    v[[paste(key$method[i], key$M[i])]] <<- apply(P, 2, var)
    data.frame(method = key$method[i], M = key$M[i], runs = nrow(P),
               sd = sqrt(mean(apply(P, 2, var))),
               rmse = sqrt(mean(sweep(P, 2, target)^2)),
               cpu = median(vapply(rr, `[[`, 0, "cpu")),
               size = median(vapply(rr, `[[`, 0, "size")))
  }))
  # GLS's efficiency (Griffin, Latuszynski and Steel 2021, Section 4.1): the
  # median over the PIPs of the relative time-standardized ESS against ADS,
  # s^2_ADS t_ADS / (s^2 t), from the variances over the runs and the median
  # CPU times; over the PIPs whose variance is positive for both (a PIP that
  # never moves gives 0/0)
  out$eff.gls.vs.ADS <- vapply(seq_len(nrow(out)), function(i) {
    a <- v[[paste("ADS", out$M[i])]]; b <- v[[paste(out$method[i], out$M[i])]]
    ta <- out$cpu[out$method == "ADS" & out$M == out$M[i]]
    if (is.null(a) || length(ta) != 1) return(NA_real_)
    ok <- a > 0 & b > 0
    if (!any(ok)) return(NA_real_)
    median((a[ok] * ta) / (b[ok] * out$cpu[i]))
  }, 0)
  out
}

if (mode == "summary") {
  runs <- read.runs()
  cases <- unique(vapply(runs, `[[`, "", "case"))
  tab <- do.call(rbind, lapply(cases, function(cn) {
    ref <- read.ref(cn)
    s <- summ(Filter(function(r) r$case == cn, runs), ref)
    r2 <- read.ref(cn, "ASI")
    two <- !is.null(ref) && !is.null(r2) && ref$method != r2$method
    s <- cbind(case = cn, s,
               ref = if (is.null(ref)) NA else ref$method,
               ref.rms.se = if (is.null(ref)) NA else sqrt(mean(ref$se^2)),
               ref.diff = if (two) sqrt(mean((ref$pip - r2$pip)^2)) else NA,
               ref.max.diff = if (two) max(abs(ref$pip - r2$pip)) else NA)
    ads <- s[s$method == "ADS", ]
    s$eff.vs.ADS <- (ads$rmse^2 * ads$cpu)[match(s$M, ads$M)] / (s$rmse^2 * s$cpu)
    s[order(s$M, s$method), ]
  }))
  write.csv(tab, file.path(out, "summary.csv"), row.names = FALSE)
  print(tab, digits = 3, row.names = FALSE)
  quit(save = "no")
}

# ---- plot --------------------------------------------------------------------
runs <- Filter(function(r) r$M == M && r$method %in% methods, read.runs(case.name))
pip <- lapply(methods, function(m) {
  rr <- Filter(function(r) r$method == m, runs)
  rr <- rr[order(vapply(rr, `[[`, 1L, "rep"))]
  do.call(rbind, lapply(rr, `[[`, "pip"))
})
names(pip) <- methods
cpu <- vapply(methods, function(m) {
  median(vapply(Filter(function(r) r$method == m, runs), `[[`, 0, "cpu"))
}, 0)
p <- ncol(pip[[1]])
ref <- read.ref(case.name)
target <- if (is.null(ref)) colMeans(do.call(rbind, pip)) else ref$pip
target.lab <- if (is.null(ref)) "mean of all runs" else
  sprintf("reference (%d %s runs)", ref$chains, ref$method)
cols <- c(ADS = "#1b9e77", CABS = "#d95f02", ASI = "#7570b3")

pdf(file.path(out, sprintf("%s-M%d-pips.pdf", case.name, M)), width = 11, height = 4)
op <- par(mfrow = c(1, length(methods)), mar = c(4, 4, 3, 1))
for (m in methods) {
  plot(pip[[m]][1, ], pip[[m]][2, ], xlim = c(0, 1), ylim = c(0, 1), pch = 19,
       col = cols[[m]], xlab = "PIP, run 1", ylab = "PIP, run 2",
       main = sprintf("%s (median %.1f s, %d runs)", m, cpu[[m]], nrow(pip[[m]])))
  abline(0, 1, lty = 2, col = "grey50")
}
par(op)
dev.off()

pdf(file.path(out, sprintf("%s-M%d-pips-box.pdf", case.name, M)), width = 11, height = 8.5)
op <- par(mfrow = c(length(methods), 1), mar = c(3, 4, 2.5, 1), oma = c(2, 0, 2, 0))
for (m in methods) {
  q <- apply(pip[[m]], 2, quantile, probs = c(0, 0.1, 0.9, 1))
  plot(NA, xlim = c(0.5, p + 0.5), ylim = c(0, 1), xlab = "", ylab = "PIP",
       main = sprintf("%s: median CPU %.1f s, %d runs", m, cpu[[m]], nrow(pip[[m]])),
       xaxt = "n")
  axis(1, at = pretty(seq_len(p)))
  segments(seq_len(p), q[1, ], seq_len(p), q[4, ], col = "grey40")
  rect(seq_len(p) - 0.35, q[2, ], seq_len(p) + 0.35, q[3, ], col = cols[[m]],
       border = cols[[m]])
  points(seq_len(p), target, pch = "-", col = "black", cex = 1.2)
}
mtext("variable", side = 1, outer = TRUE, line = 0.5)
mtext(sprintf("%s, %s; M = %d; box: 10%% to 90%% of runs, line: range, dash: %s",
              case.name, prior.lab, M, target.lab), outer = TRUE, line = 0.5, cex = 0.8)
par(op)
dev.off()
cat("wrote", file.path(out, sprintf("%s-M%d-pips*.pdf", case.name, M)), "\n")
