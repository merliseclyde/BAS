# The estimators of the posterior from a sample of models against the exact
# posterior by enumeration (the tier 1 linear models of cases.R, p <= 20):
#
#   MC.freq        the frequencies of a Markov chain: MCMC, ASI and AMCMC
#                  (independence Metropolis-Hastings, no importance sampling)
#   normalize.ML   the marginal likelihoods of the models visited, renormalized
#                  (from the same runs; for MCMC+BAS, its default with the
#                  models of the MCMC stage kept, on the same seed)
#   HT, HH         AMCMC with importance sampling
#   BFPS           the four super-population models (bfps.model), for AMCMC
#                  with importance sampling and MCMC+BAS (independent and
#                  dependent trees)
#
# Each sampler is run once per case, budget and seed; the estimators of a
# sampler are computed from the same sample (the R reference
# .fps.estimates() for HT, HH and BFPS, which agrees with the C to 1e-14),
# so that they are paired.  The budgets are those of run.R: M = 2^p / 128,
# 2^p / 32 and 2^p / 8 (at least 16).  MCMC, ASI and AMCMC run 2M
# iterations after a burnin (M/4; ASI M/2, with 25 chains; AMCMC a burnin of
# M/4 and M/4 training iterations, adaptive and not counted, and AMCMC-IS
# draws from the q frozen after them); MCMC+BAS runs M training iterations after a burnin of M/4, then
# samples M models.
#
# Metrics (the models not sampled have probability 0):
#   pip_rmse     the marginal inclusion probabilities (not the intercept)
#   tv           total variation distance of the model probabilities
#   post_rmse    RMSE of the model probabilities over all 2^p models
#   fit_rmse     a prediction task: the BMA fitted values against those of
#                the exact posterior, RMSE / sd(y)
#   dlogC        error of log C (estimators with q only)
#   dmissing     error of the estimated probability of the models not
#                sampled (estimators with q only)
#   cpu          elapsed seconds of the call to bas.lm()
#   cpu_time     its CPU seconds (user + system): a job started in the
#                background (nice 5) can be throttled, so that elapsed time
#                overstates the cost
#
# AMCMC n0=cp: AMCMC (the coupled adaptive sampler) with the prior of the
# covariance of the indicators worth c p observations (lambda = p + 1 + c p;
# the default, lambda = 65 p + 1, is worth 64 p), MC.freq and normalize.ML
# only.  Variants of the default (amcmc.control): AMCMC forget: halving
# the weight of the draws so far at t = 2^m; AMCMC no-RB: the mean of the
# proposal in the burnin from the indicators rather than the
# Rao-Blackwellized conditionals; AMCMC no-center: the sums of squares of
# the indicators centred at their own running mean rather than at the mean
# of the proposal (in the burnin the Rao-Blackwellized one); AMCMC RB-all:
# the Rao-Blackwellized conditionals throughout, not only in the burnin,
# and the Rao-Blackwellized PIPs; AMCMC 1ch: one chain (the default before
# BAS on branch cabs-chains, two chains with mixed starts).  ASI RB: ASI with asi.control = list(RB =
# TRUE).
# The samplers that return probne0.RB (AMCMC RB-all, ASI RB) have the
# estimator RB as well: MC.freq with the Rao-Blackwellized PIPs.
#   n_models     distinct models with positive probability
#
#   Rscript tools/benchmarks/bfps-models.R --lib=<lib> --out=<dir> --reps=10 \
#     --cores=8 [--cases=UScrime,Boston] [--levels=1,2,3] [--samplers=MCMC,ASI]
#     [--min-models=16]
#
# Results are cached in <out>/tasks (delete them when the samplers change);
# writes <out>/bfps-models.csv, <out>/bfps-models-summary.csv and
# <out>/bfps-models-tables.tex.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NA)
out <- opt("out", "bench-bfps")
reps <- as.integer(opt("reps", "10"))
cores <- as.integer(opt("cores", "4"))
only_cases <- opt("cases", NA)
levels <- as.integer(strsplit(opt("levels", "1,2,3"), ",")[[1]])
only_samplers <- opt("samplers", NA)
# the smallest budget M (the chains run 2M iterations): 16 by default; the
# AMCMC paper uses 512, so that every chain runs at least 1024 iterations
min_models <- as.integer(opt("min-models", "16"))
if (!is.na(lib)) suppressMessages(library(BAS, lib.loc = lib)) else suppressMessages(library(BAS))
library(parallel)
source(file.path("tools", "benchmarks", "cases.R"))
dir.create(file.path(out, "tasks"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "truth"), recursive = TRUE, showWarnings = FALSE)

cases <- tier1_cases()
if (!is.na(only_cases)) cases <- cases[strsplit(only_cases, ",")[[1]]]
lse <- BAS:::.log.sum.exp

# ---- helpers (as in run.R) --------------------------------------------------

# models as integer bit masks of the predictors (the intercept dropped)
model_masks <- function(which) {
  idx <- unlist(which)
  id <- rep(seq_along(which), lengths(which))
  keep <- idx > 0
  m <- numeric(length(which))
  s <- rowsum(2^(idx[keep] - 1), id[keep], reorder = TRUE)
  m[as.integer(rownames(s))] <- s[, 1]
  m
}

# BMA posterior mean of the slopes with model weights w
bma_slopes <- function(f, w) {
  idx <- unlist(f$which)
  b <- unlist(f$mle)
  wt <- rep(w * f$shrinkage, lengths(f$which))
  keep <- idx > 0
  s <- rowsum(wt[keep] * b[keep], idx[keep])
  beta <- numeric(f$n.vars - 1)
  beta[as.integer(rownames(s))] <- s[, 1]
  beta
}

centered_X <- function(case) {
  X <- model.matrix(case$formula, case$data)[, -1, drop = FALSE]
  sweep(X, 2, colMeans(X))
}

truth_for <- function(case) {
  file <- file.path(out, "truth", paste0(case$name, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  X <- centered_X(case)
  p <- ncol(X)
  ex <- bas.lm(case$formula, data = case$data, method = "BAS", n.models = 2^p)
  stopifnot(ex$n.models == 2^p)
  lw <- rep(-Inf, 2^p)
  lw[model_masks(ex$which) + 1] <- ex$logmarg + ex$logprior
  logC <- lse(lw)
  post <- exp(lw - logC)
  y <- model.response(model.frame(case$formula, case$data))
  tr <- list(post = post, sum_post2 = sum(post^2), logC = logC,
             pip = ex$probne0, fitted = drop(X %*% bma_slopes(ex, ex$postprobs)),
             sdy = sd(y), p = p)
  saveRDS(tr, file)
  tr
}

budget_models <- function(p, level) max(min_models, round(2^p * c(1 / 128, 1 / 32, 1 / 8)[level]))

# ---- the samplers ------------------------------------------------------------

samplers <- c("MCMC", "ASI", "AMCMC", "AMCMC n0=p", "AMCMC n0=16p", "AMCMC n0=256p",
              "AMCMC forget", "AMCMC no-RB", "AMCMC no-center", "AMCMC RB-all",
              "AMCMC no-reorder", "AMCMC 1ch", "ASI RB", "AMCMC-IS", "AMCMC-IS def=0.05",
              "AMCMC-IS def=0.1", "AMCMC-IS def=0.2", "AMCMC-IS ddef=0.1",
              "AMCMC-IS ddef=0.2", "AMCMC-IS ddef=0.1 d=0.2", "MCMC+BAS ind", "MCMC+BAS dep")
if (!is.na(only_samplers)) {
  wanted <- strsplit(only_samplers, ",")[[1]]
  if (length(bad <- setdiff(wanted, samplers)))
    stop("unknown --samplers: ", paste(bad, collapse = ", "))
  samplers <- intersect(samplers, wanted)
}
is_amcmc_n0 <- function(sampler) grepl("^AMCMC n0=", sampler)
# importance sampling after AMCMC: "AMCMC-IS def=<a>" with the defensive
# mixture of weight a (amcmc.control$defensive) with the independent
# component (defensive.delta = 0), "AMCMC-IS ddef=<a>" with the
# flattened dependent one, "AMCMC-IS ddef=<a> d=<d>" with defensive.delta =
# d (default 0.1)
is_amcmc_is <- function(sampler) grepl("^AMCMC-IS", sampler)
is_control <- function(sampler) {
  if (sampler == "AMCMC-IS") return(list(defensive = 0))
  v <- as.numeric(strsplit(sub("^AMCMC-IS d?def=", "", sampler), " d=")[[1]])
  if (grepl("^AMCMC-IS def=", sampler)) return(list(defensive = v[1], defensive.delta = 0))
  list(defensive = v[1], defensive.delta = if (length(v) > 1) v[2] else 0.1)
}
# the Pareto k of the importance weights of the draws (PSIS, Vehtari et al.;
# above 0.7 the estimates are unreliable)
khat_of <- function(f) {
  k <- f$freq > 0
  lr <- rep(f$logmarg[k] + f$logprior[k] - log(f$sampleprobs[k]), f$freq[k])
  suppressWarnings(loo::psis(lr, r_eff = 1)$diagnostics$pareto_k)
}
amcmc_variants <- list("AMCMC forget" = list(forget = TRUE),
                       "AMCMC no-RB" = list(RB = FALSE),
                       "AMCMC no-center" = list(center = FALSE),
                       "AMCMC RB-all" = list(RB.all = TRUE),
                       "AMCMC no-reorder" = list(reorder = 0),
                       "AMCMC 1ch" = list(chains = 1))
is_amcmc_chain <- function(sampler) sampler %in% c(names(amcmc_variants), "ASI RB") ||
  is_amcmc_n0(sampler)

run_sampler <- function(case, sampler, M, keep = FALSE) {
  f <- case$formula
  d <- case$data
  burn <- max(1, M %/% 4)
  tree <- if (sampler == "MCMC+BAS dep") "dependent" else "independent"
  if (is_amcmc_n0(sampler)) {
    p <- ncol(centered_X(case))
    cp <- as.numeric(sub("p$", "", sub("^AMCMC n0=", "", sampler)))
    cp <- p * (if (is.na(cp)) 1 else cp)
    return(bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                  burnin.iterations = burn, train.iterations = burn,
                  lambda = p + 1 + cp))
  }
  if (is_amcmc_is(sampler)) {
    return(bas.lm(f, data = d, method = "AMCMC", postprob.method = "HT",
                  MCMC.iterations = 2 * M, burnin.iterations = burn,
                  train.iterations = burn, amcmc.control = is_control(sampler)))
  }
  if (sampler %in% names(amcmc_variants)) {
    return(bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                  burnin.iterations = burn, train.iterations = burn,
                  amcmc.control = amcmc_variants[[sampler]]))
  }
  switch(sampler,
    "MCMC" = bas.lm(f, data = d, method = "MCMC", MCMC.iterations = 2 * M,
                    burnin.iterations = burn),
    "ASI" = bas.lm(f, data = d, method = "ASI", MCMC.iterations = 2 * M,
                   burnin.iterations = max(1, M %/% 2)),
    "ASI RB" = bas.lm(f, data = d, method = "ASI", MCMC.iterations = 2 * M,
                      burnin.iterations = max(1, M %/% 2), asi.control = list(RB = TRUE)),
    "AMCMC" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                     burnin.iterations = burn, train.iterations = burn),
    "MCMC+BAS ind" = , "MCMC+BAS dep" =
      if (keep) {
        bas.lm(f, data = d, method = "MCMC+BAS", tree.prob = tree, n.models = M,
               burnin.iterations = burn, train.iterations = M)
      } else {
        bas.lm(f, data = d, method = "MCMC+BAS", tree.prob = tree, n.models = M,
               burnin.iterations = burn, train.iterations = M,
               postprob.method = "BFPS")
      })
}

bfps.models <- list(Basu.q = c("Basu", "q"), GS.q = c("GS", "q"),
                    Basu.pi = c("Basu", "pi"), GS.pi = c("GS", "pi"))

# the errors of an estimate: model probabilities post and BMA weights bma
# (for the models of f), PIPs pip, log C and the missing mass (NA if the
# estimator has none)
score <- function(tr, X, f, post, bma, pip, logC = NA, missing = NA) {
  idx <- model_masks(f$which) + 1
  ok <- post > 0
  pt <- tr$post[idx]
  # distinct models only (MCMC+BAS kept may not repeat, but be safe)
  d <- !duplicated(idx) & ok
  err2 <- sum((post[d] - pt[d])^2) + tr$sum_post2 - sum(pt[d]^2)
  c(pip_rmse = sqrt(mean((pip[-1] - tr$pip[-1])^2)),
    tv = 0.5 * (sum(abs(post[d] - pt[d])) + 1 - sum(pt[d])),
    post_rmse = sqrt(err2 / 2^tr$p),
    fit_rmse = sqrt(mean((drop(X %*% bma_slopes(f, bma)) - tr$fitted)^2)) / tr$sdy,
    dlogC = logC - tr$logC,
    dmissing = if (is.na(missing)) NA else missing - (1 - sum(pt[d])),
    n_models = sum(d))
}

estimates <- function(tr, X, f, sampler, n.draws) {
  rows <- list()
  if (sampler %in% c("MCMC", "ASI", "AMCMC") || is_amcmc_chain(sampler)) {
    w <- f$freq / sum(f$freq)
    rows[["MC.freq"]] <- score(tr, X, f, w, w, f$probne0.MCMC)
    rows[["normalize.ML"]] <- score(tr, X, f, f$postprobs.RN, f$postprobs.RN,
                                    f$probne0.RN)
    if (!is.null(f$probne0.RB)) rows[["RB"]] <- score(tr, X, f, w, w, f$probne0.RB)
    return(rows)
  }
  ests <- c(if (is_amcmc_is(sampler)) list(HT = c("HT", "Basu", "q"),
                                            HH = c("HH", "Basu", "q")),
            lapply(bfps.models, function(m) c("BFPS", m)))
  names(ests)[names(ests) %in% names(bfps.models)] <-
    paste("BFPS", names(ests)[names(ests) %in% names(bfps.models)])
  for (e in names(ests)) {
    r <- BAS:::.fps.estimates(ests[[e]][1], f$logmarg, f$logprior,
                              log(f$sampleprobs), f$freq, f$which, f$n.vars,
                              n.draws, f$Pq, ests[[e]][2], ests[[e]][3])
    bma <- if (is.null(r$postprobs.bma)) r$postprobs else r$postprobs.bma
    rows[[e]] <- score(tr, X, f, r$postprobs, bma / sum(bma), r$probne0,
                       r$logC, r$missing.mass)
  }
  rows
}

tasks <- do.call(rbind, lapply(names(cases), function(cn) {
  p <- ncol(centered_X(cases[[cn]]))
  do.call(rbind, lapply(levels, function(l)
    expand.grid(case = cn, level = l, M = budget_models(p, l), seed = seq_len(reps),
                sampler = samplers, stringsAsFactors = FALSE)))
}))

run_task <- function(i) {
  t <- tasks[i, ]
  file <- file.path(out, "tasks", sprintf("%s_%d_%s_%d.rds", t$case, t$level,
                                          gsub("[^A-Za-z0-9]", "", t$sampler), t$seed))
  if (file.exists(file)) {
    res <- readRDS(file)
    if (is.null(res$khat)) res$khat <- NA_real_       # cached before khat
    return(res)
  }
  cs <- cases[[t$case]]
  tr <- truth_for(cs)
  X <- centered_X(cs)
  set.seed(t$seed)
  st <- system.time(f <- run_sampler(cs, t$sampler, t$M))
  tm <- st[["elapsed"]]
  n.draws <- if (is_amcmc_is(t$sampler)) 2 * t$M else 1
  rows <- estimates(tr, X, f, t$sampler, n.draws)
  cpu <- setNames(rep(tm, length(rows)), names(rows))
  ctime <- setNames(rep(st[["user.self"]] + st[["sys.self"]], length(rows)), names(rows))
  if (grepl("MCMC\\+BAS", t$sampler)) {
    set.seed(t$seed)
    sk <- system.time(g <- run_sampler(cs, t$sampler, t$M, keep = TRUE))
    tk <- sk[["elapsed"]]
    rows[["normalize.ML, kept"]] <- score(tr, X, g, g$postprobs, g$postprobs, g$probne0)
    cpu[["normalize.ML, kept"]] <- tk
    ctime[["normalize.ML, kept"]] <- sk[["user.self"]] + sk[["sys.self"]]
  }
  res <- do.call(rbind, lapply(names(rows), function(e)
    data.frame(t, estimator = e, t(rows[[e]]), cpu = cpu[[e]],
               cpu_time = ctime[[e]], row.names = NULL)))
  res$khat <- if (is_amcmc_is(t$sampler)) khat_of(f) else NA_real_
  saveRDS(res, file)
  res
}

# the truth first (enumeration of up to 2^20 models), then the tasks
invisible(mclapply(cases, truth_for, mc.cores = min(cores, length(cases))))
res <- do.call(rbind, mclapply(seq_len(nrow(tasks)), run_task, mc.cores = cores,
                               mc.preschedule = FALSE))
write.csv(res, file.path(out, "bfps-models.csv"), row.names = FALSE)

# ---- summaries ------------------------------------------------------------

res$variant <- paste0(res$sampler, ": ", res$estimator)
res$khat_bad <- res$khat > 0.7                         # the fraction of runs
metrics <- c("pip_rmse", "tv", "post_rmse", "fit_rmse", "dmissing", "cpu", "cpu_time",
             "n_models", "khat", "khat_bad")
s <- aggregate(res[, metrics], by = res[, c("case", "level", "M", "variant")],
               FUN = mean, na.action = na.pass)
s$logC_rmse <- aggregate(res$dlogC^2, by = res[, c("case", "level", "M", "variant")],
                         FUN = mean, na.action = na.pass)$x^0.5
write.csv(s, file.path(out, "bfps-models-summary.csv"), row.names = FALSE)

main <- c("MCMC: MC.freq", "ASI: MC.freq", "AMCMC: MC.freq",
          "AMCMC n0=p: MC.freq", "AMCMC n0=16p: MC.freq", "AMCMC n0=256p: MC.freq",
          paste0(names(amcmc_variants), ": MC.freq"), "AMCMC RB-all: RB",
          "ASI RB: MC.freq", "ASI RB: RB",
          "MCMC: normalize.ML",
          "AMCMC-IS: HT", "AMCMC-IS: HH", "AMCMC-IS: BFPS Basu.q", "AMCMC-IS: BFPS GS.pi",
          "MCMC+BAS ind: normalize.ML, kept", "MCMC+BAS ind: BFPS Basu.q",
          "MCMC+BAS ind: BFPS GS.pi", "MCMC+BAS dep: normalize.ML, kept",
          "MCMC+BAS dep: BFPS Basu.q", "MCMC+BAS dep: BFPS GS.pi")
main <- main[main %in% s$variant]                       # those run (--samplers)
label <- function(v) {
  v <- sub("BFPS Basu.q", "BFPS Basu, $q$", v)
  v <- sub("BFPS GS.pi", "BFPS GS, $\\\\tilde\\\\pi$", v)
  v <- sub("MCMC\\+BAS ind", "MCMC+BAS ind", v)
  v
}
fmt <- function(x, d = 3) ifelse(is.na(x), "--", formatC(x, format = "f", digits = d))
case.names <- names(cases)
lines <- character()

# per case, at budget level 2: one table per metric
for (metric in c("pip_rmse", "fit_rmse", "tv")) {
  sm <- s[s$level == 2, ]
  lines <- c(lines, sprintf("%% %s, budget level 2", metric),
             sprintf("\\begin{tabular}{@{}l%s@{}}", strrep("r", length(case.names))),
             "\\toprule",
             paste0(" & ", paste(sprintf("\\rotatebox{60}{\\code{%s}}", case.names), collapse = " & "), " \\\\"),
             "\\midrule")
  for (v in main) {
    vals <- vapply(case.names, function(cn) {
      r <- sm[sm$case == cn & sm$variant == v, metric]
      if (length(r)) fmt(r) else "--"
    }, "")
    lines <- c(lines, paste0(label(v), " & ", paste(vals, collapse = " & "), " \\\\"))
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "")
}

# the geometric mean over the cases of the ratio to MCMC: MC.freq, by
# budget level
ratio <- function(metric, lev) {
  sm <- s[s$level == lev, ]
  base <- sm[sm$variant == "MCMC: MC.freq", c("case", metric)]
  vapply(main, function(v) {
    r <- merge(sm[sm$variant == v, c("case", metric)], base, by = "case")
    x <- r[[2]] / r[[3]]
    x <- x[is.finite(x) & x > 0]
    if (length(x)) exp(mean(log(x))) else NA
  }, 0)
}
lines <- c(lines, "% ratios to MCMC MC.freq, geometric means over the cases",
           sprintf("\\begin{tabular}{@{}l%s@{}}", strrep("r", 3 * length(levels) + length(levels))),
           "\\toprule",
           paste0(" & ", paste(sprintf("\\multicolumn{%d}{c}{%s}", length(levels),
                                       c("PIPs", "fitted values", "TV", "time")), collapse = " & "), " \\\\"),
           paste0(" & ", paste(rep(paste(levels, collapse = " & "), 4), collapse = " & "), " \\\\"),
           "\\midrule")
R <- lapply(c("pip_rmse", "fit_rmse", "tv", "cpu"), function(m) sapply(levels, function(l) ratio(m, l)))
for (i in seq_along(main)) {
  vals <- unlist(lapply(R, function(r) fmt(r[i, ], 2)))
  lines <- c(lines, paste0(label(main[i]), " & ", paste(vals, collapse = " & "), " \\\\"))
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "")

# log C and the missing mass for the estimators with q (level 2)
qv <- main[grepl("HT|HH|BFPS", main)]
for (metric in c("logC_rmse", "dmissing")) {
  sm <- s[s$level == 2, ]
  lines <- c(lines, sprintf("%% %s, budget level 2", metric),
             sprintf("\\begin{tabular}{@{}l%s@{}}", strrep("r", length(case.names))),
             "\\toprule",
             paste0(" & ", paste(sprintf("\\rotatebox{60}{\\code{%s}}", case.names), collapse = " & "), " \\\\"),
             "\\midrule")
  for (v in qv) {
    vals <- vapply(case.names, function(cn) fmt(sm[sm$case == cn & sm$variant == v, metric]), "")
    lines <- c(lines, paste0(label(v), " & ", paste(vals, collapse = " & "), " \\\\"))
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "")
}
writeLines(lines, file.path(out, "bfps-models-tables.tex"))
cat("done:", nrow(res), "rows\n")
