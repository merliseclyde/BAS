# Benchmarks of the samplers and estimators of BAS against the exact
# posterior (tier 1: p <= 20, by enumeration) or a reference from long runs
# (tier 2: p from 41 to 100).
#
#   Rscript tools/benchmarks/run.R [--tier=1] [--lib=PATH] [--out=DIR] [--reps=10]
#                                  [--cores=2] [--cases=a,b] [--methods=a,b]
#                                  [--ref.iterations=2000000] [--heredity]
#                                  [--ref.only=1]
#                                  [--prior=jzs-bb11|jzs-bb1-19|ridge100-bern05]
#
# --heredity: the cases of heredity_cases() (ozone54h, protein84h,
# Boston103h; tier 2 budgets and references) with force.heredity = TRUE in
# every call to bas.lm(), the references included.  AMCMC-IS refuses
# force.heredity, so leave it out of --methods.
#
# --prior: jzs-bb11 (BAS's defaults, JZS and beta-binomial(1, 1)), jzs-bb1-19
# (JZS and beta-binomial(1, 19), prior mean inclusion 0.05) or
# ridge100-bern05 (the prior of Liang, Livingstone and Griffin's real data
# examples: beta ~ N(0, 100 sigma^2 I) on the standardized predictors, and
# Bernoulli(0.05)).
#
# AMCMC variants AMCMC[-r][-n<c>p][-l<d>|-a<d>] (any c, one digit d): -r,
# amcmc.control$delta.relative = 0.5; -n<c>p, lambda = p + 1 + c p (the
# default of BAS is c = 64); -l<d>, amcmc.control$local = d / 10 (-a<d>: with local.moves = "ASI").
#
# Each sampler is run once per case, budget and seed, and every estimator
# that applies to its output is evaluated (one row of results.csv per
# case, method, estimator, budget and seed).  The budgets are fractions
# 1/128, 1/32 and 1/8 of the 2^p models in tier 1, and 2^12, 2^14 and 2^16
# models in tier 2 (M models).  BAS and MCMC+BAS sample M models; MCMC runs
# 2M iterations after a burnin of M/4; AMCMC trains its proposal for M/4
# iterations after a burnin of M/4, then runs 2M; the MCMC stage of
# MCMC+BAS has a burnin of M/4 and M training iterations (2M for
# MCMC+BAS-dep-2M); ASI runs 2M iterations after a burnin of M/2, with the
# settings of Griffin et al. (25 chains; ASI-init starts them at the null
# model; ASI-RB with asi.control = list(RB = TRUE)); PARNI and PARNI-RB
# (parni.control = list(RB = TRUE)) the same, with the settings of Liang,
# Livingstone and Griffin (25 chains, Kiefer-Wolfowitz adaptation of omega;
# an iteration costs one marginal likelihood per variable of its
# neighbourhood, so compare them at equal CPU time).  AMCMC-4x is AMCMC with
# four times the budget (equal time); AMCMC-RB has amcmc.control =
# list(RB.all = TRUE); AMCMC-noreorder has list(reorder = 0) (the column order
# of X); AMCMC-init0.1 has initprobs 0.1 (the mean of the first proposal
# and the null start; on tecator100 the default, 0.5, proposes models of
# about 50 variables, and the chain stays among them); AMCMC-init10p has
# initprobs min(1/2, 10/p), a first proposal of about 10 variables (on
# sim_indep100, n = p = 100, the default's chain can stay among models of
# 30 or more variables at M = 2^12); AMCMC-1ch, AMCMC-2ch and AMCMC-4ch have
# amcmc.control$chains = 1, 2 and 4 (mixed starts: q0 alternating initprobs
# and min(1/2, 10/p)); the default, and so AMCMC and the other AMCMC
# variants, has two chains since BAS on branch cabs-chains (AMCMC-2ch is
# then AMCMC; the runs before used one chain); AMCMC-2ch-same two chains
# with the same q0; AMCMC-ads and
# AMCMC-asi have the burnin moves amcmc.control$burnin = "add-delete-swap"
# and "ASI", AMCMC-ads-local has "add-delete-swap" and local = 0.5, and
# AMCMC-4x-ads is AMCMC-4x with "add-delete-swap".  The estimator RB is the Rao-Blackwellized PIPs
# (probne0.RB) with the frequencies for the rest.  The tier 2 reference is
# from --ref.methods (default MCMC,AMCMC-RB), four runs of --ref.iterations
# each.  Metrics, against the exact
# posterior (tier 2: against the reference, for the PIPs and fitted values
# only):
#   pip_rmse, pip_max   marginal inclusion probabilities (not the intercept)
#   pip_rmse_imp, pip_rmse_unimp  pip_rmse over the variables with a true
#                       (reference) PIP above 0.01, and over the rest (as
#                       Liang, Livingstone and Griffin; NA if there are none)
#   tv                  total variation distance of the model probabilities,
#                       with probability 0 for the models not sampled
#   l1_sampled          sum of |error| over the models sampled
#   missing_est, missing_true  probability of the models not sampled
#   logC_err            error in log C, C = sum over models of
#                       p(Y | M) p(M) (for "renorm", the sum over the models
#                       sampled, a lower bound)
#   fit_rmse            BMA fitted values, RMSE / sd(y)
#   cpu                 elapsed seconds of the call to bas.lm()
#   cpu_time            its CPU seconds (user + system): a job started in
#                       the background (nice 5) can be throttled, so that
#                       elapsed time overstates the cost
#   n_models            distinct models in the result

args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a) == 0) default else sub(paste0("^--", name, "="), "", a[1])
}
lib <- opt("lib", NA)
out <- opt("out", "benchmark-results")
reps <- as.integer(opt("reps", "10"))
cores <- as.integer(opt("cores", "2"))
only_cases <- opt("cases", NA)
only_methods <- opt("methods", NA)
tier <- as.integer(opt("tier", "1"))
ref_iterations <- as.numeric(opt("ref.iterations", "2e6"))
# --ref.only=1: compute the references of the cases and stop
ref_only <- opt("ref.only", "0") == "1"
# the samplers of the tier 2 reference, four runs each
ref_methods <- strsplit(opt("ref.methods", "MCMC,AMCMC-RB"), ",")[[1]]
# --ref.chains: the runs of each reference method (default 4)
ref_chains <- as.integer(opt("ref.chains", "4"))
heredity <- "--heredity" %in% args
if (heredity) tier <- 2L
# --prior: the priors of every call to bas.lm(), the references included
# (default: BAS's, JZS with beta-binomial(1, 1)); use a separate --out for each
prior_set <- opt("prior", "jzs-bb11")

if (!is.na(lib)) {
  suppressMessages(library(BAS, lib.loc = lib))
} else {
  suppressMessages(library(BAS))
}
source(file.path("tools", "benchmarks", "cases.R"))
prior_args <- switch(prior_set,
  "jzs-bb11" = list(),
  "jzs-bb1-19" = list(prior = "JZS", modelprior = beta.binomial(1, 19)),
  "ridge100-bern05" = list(prior = "ridge-fixed", alpha = 100,
                           modelprior = Bernoulli(0.05)),
  stop("unknown --prior: ", prior_set))
extra_args <- c(prior_args, if (heredity) list(force.heredity = TRUE))
if (length(extra_args) > 0) {
  bas.lm <- function(...) do.call(BAS::bas.lm, c(list(...), extra_args))
}
dir.create(file.path(out, "tasks"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "truth"), recursive = TRUE, showWarnings = FALSE)

# ---- helpers ---------------------------------------------------------------

# models as integer bit masks of the predictors (the intercept, 0, dropped)
model_masks <- function(which) {
  idx <- unlist(which)
  id <- rep(seq_along(which), lengths(which))
  keep <- idx > 0
  m <- numeric(length(which))
  s <- rowsum(2^(idx[keep] - 1), id[keep], reorder = TRUE)
  m[as.integer(rownames(s))] <- s[, 1]
  m
}

# BMA posterior mean of the slopes with model weights w:
# sum_i w_i E[g/(1+g) | Y, M_i] beta_hat_i
# RMSE over a subset of the variables (NA if empty)
rmse_sub <- function(e, keep) if (any(keep)) sqrt(mean(e[keep]^2)) else NA

bma_slopes <- function(f, w) {
  beta <- numeric(f$n.vars - 1)
  # with coefficients = FALSE (the long references) the MLEs are not stored:
  # they are computed again, 1e5 models at a time, for the models with weight
  batches <- if (is.null(f$mle)) {
    m <- which(w > 0); split(m, ceiling(seq_along(m) / 1e5))
  } else list(seq_along(f$which))
  for (m in batches) {
    b <- if (is.null(f$mle)) unlist(BAS:::.refit.models(f, m)$mle) else unlist(f$mle[m])
    idx <- unlist(f$which[m])
    wt <- rep(w[m] * f$shrinkage[m], lengths(f$which[m]))
    keep <- idx > 0
    s <- rowsum(wt[keep] * b[keep], idx[keep])
    j <- as.integer(rownames(s))
    beta[j] <- beta[j] + s[, 1]
  }
  beta
}

centered_X <- function(case) {
  X <- model.matrix(case$formula, case$data)[, -1, drop = FALSE]
  sweep(X, 2, colMeans(X))
}

log_sum_exp <- function(x) {
  x <- x[is.finite(x)]
  m <- max(x)
  m + log(sum(exp(x - m)))
}

truth_for <- function(case) {
  file <- file.path(out, "truth", paste0(case$name, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  if (case$tier == 2) return(reference_for(case, file))
  X <- centered_X(case)
  p <- ncol(X)
  ex <- bas.lm(case$formula, data = case$data, method = "BAS", n.models = 2^p)
  stopifnot(ex$n.models == 2^p)
  lw <- rep(-Inf, 2^p)
  lw[model_masks(ex$which) + 1] <- ex$logmarg + ex$logprior
  logC <- log_sum_exp(lw)
  beta <- bma_slopes(ex, ex$postprobs)
  y <- model.response(model.frame(case$formula, case$data))
  tr <- list(lw = lw, logC = logC, pip = ex$probne0, fitted = drop(X %*% beta),
             sdy = sd(y), p = p, namesx = ex$namesx)
  saveRDS(tr, file)
  tr
}

# the reference for tier 2: the average of four long runs of each of
# ref_methods (MCMC: frequencies; AMCMC-RB: AMCMC with RB.all = TRUE, its
# Rao-Blackwellized PIPs; TGS: wTGS, bas.lm(method = "TGS"), its
# Rao-Blackwellized PIPs, no models kept, so no fitted values), of the PIPs
# and the BMA fitted values (weighted by the frequencies); pips holds the runs, to show how well they agree
# (pip_sampler: the average of each sampler's runs).  (ASI is not used: from
# models drawn with the prior inclusion probability 0.5 a chain can be
# trapped at a large model, and from the null model, on tecator, at the null
# model.)
reference_for <- function(case, file) {
  X <- centered_X(case)
  p <- ncol(X)
  L <- ref_iterations
  jobs <- expand.grid(r = seq_len(ref_chains), sampler = ref_methods, stringsAsFactors = FALSE)
  runs <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
    r <- jobs$r[k]; sampler <- jobs$sampler[k]
    set.seed(1000 + r)
    t0 <- proc.time()[["elapsed"]]
    f <- switch(sampler,
      "MCMC" = bas.lm(case$formula, data = case$data, method = "MCMC",
                      MCMC.iterations = L, burnin.iterations = L / 10,
                      coefficients = FALSE),
      "AMCMC-RB" = bas.lm(case$formula, data = case$data, method = "AMCMC",
                          MCMC.iterations = L, burnin.iterations = L / 20,
                          train.iterations = L / 20,
                          amcmc.control = list(RB.all = TRUE),
                          coefficients = FALSE),
      "TGS" = bas.lm(case$formula, data = case$data, method = "TGS",
                     MCMC.iterations = L, burnin.iterations = L / 100,
                     tgs.control = list(keep.models = FALSE), coefficients = FALSE))
    w <- f$freq / sum(f$freq)
    # the run's best models (log posterior and the model), to check that
    # every run found the same top models
    lp <- f$logmarg + log(f$priorprobs)
    top <- order(-lp)[seq_len(min(20, length(lp)))]
    list(pip = switch(sampler, "AMCMC-RB" = f$probne0.RB, "TGS" = f$probne0,
                      f$probne0.MCMC),
         fitted = if (sampler == "TGS") rep(NA_real_, nrow(X)) else drop(X %*% bma_slopes(f, w)),
         ess = if (sampler == "TGS") f$ess else NA,
         sampler = sampler, cpu = proc.time()[["elapsed"]] - t0,
         namesx = f$namesx, n_models = length(lp),
         top = data.frame(lp = lp[top], key = vapply(f$which[top], function(m)
           paste(sort(m), collapse = ","), "")))
  }, mc.cores = cores, mc.preschedule = FALSE)
  pips <- sapply(runs, `[[`, "pip")
  colnames(pips) <- sapply(runs, `[[`, "sampler")
  y <- model.response(model.frame(case$formula, case$data))
  tr <- list(lw = NULL, logC = NA, pip = rowMeans(pips),
             fitted = rowMeans(sapply(runs, `[[`, "fitted")),
             sdy = sd(y), p = p, namesx = runs[[1]]$namesx, pips = pips,
             pip_sampler = sapply(split(seq_len(ncol(pips)), colnames(pips)),
                                  function(j) rowMeans(pips[, j, drop = FALSE])),
             ref_iterations = L, ref_cpu = sapply(runs, `[[`, "cpu"),
             ref_n_models = sapply(runs, `[[`, "n_models"),
             ref_ess = sapply(runs, `[[`, "ess"),
             ref_top = lapply(runs, `[[`, "top"))
  saveRDS(tr, file)
  tr
}

budget_models <- function(p, level) {
  if (tier == 2) return(c(2^12, 2^14, 2^16)[level])
  max(16, round(2^p * c(1 / 128, 1 / 32, 1 / 8)[level]))
}

# ---- the samplers ----------------------------------------------------------

methods <- c("BAS", "MCMC", "MCMC+BAS", "MCMC+BAS-dep", "MCMC+BAS-dep-2M",
             "AMCMC", "AMCMC-4x", "AMCMC-RB", "AMCMC-noreorder", "AMCMC-init0.1", "AMCMC-init10p", "AMCMC-1ch", "AMCMC-2ch", "AMCMC-4ch", "AMCMC-2ch-same", "AMCMC-ads", "AMCMC-asi", "AMCMC-asi-s", "AMCMC-parni", "AMCMC-parni-s", "AMCMC-parni-h", "AMCMC-parni-q", "AMCMC-parni-z5", "AMCMC-parni-hz5", "AMCMC-lparni", "AMCMC-lparni1", "AMCMC-lparni-z5", "AMCMC-old", "AMCMC-ads-local", "AMCMC-4x-ads", "AMCMC-IS", "ASI", "ASI-RB", "ASI-init", "PARNI", "PARNI-RB")

# AMCMC[-H<k>][-r[f<d>]][-n<c>p][-l<d>|-a<d>]: the default AMCMC (-H<k>: the hybrid,
# amcmc.control$active = k) with amcmc.control$delta.relative =
# 0.5 (-r; -R<k>: delta.relative = k, -R0 the bound delta), lambda = p + 1 + c p (-n<c>p), a prior worth c p observations,
# and amcmc.control$local = d / 10 (-l<d>), with local.moves = "ASI" (-a<d>), or
# with both PARNI's and ASI's moves, d / 20 each (-m<d>)
amcmc_variant <- function(method) grepl("^AMCMC(-H[0-9]+)?(-r|-R[0-9]+)?(-n[0-9]+p)?(-[lam][0-9])?$", method) && method != "AMCMC"

run_sampler <- function(case, method, M, p) {
  f <- case$formula
  d <- case$data
  if (amcmc_variant(method)) {
    ctl <- if (grepl("-r", method)) list(delta.relative = 0.5) else list()
    rr <- regmatches(method, regexpr("(?<=-R)[0-9]+", method, perl = TRUE))
    if (length(rr)) ctl$delta.relative <- as.numeric(rr)
    hk <- regmatches(method, regexpr("(?<=-H)[0-9]+", method, perl = TRUE))
    if (length(hk)) ctl$active <- as.integer(hk)
    # -l<d> | -a<d>: amcmc.control$local = d / 10 (-a: ASI's local moves)
    lc <- regmatches(method, regexpr("(?<=-[lam])[0-9]$", method, perl = TRUE))
    if (length(lc)) ctl$local <- as.numeric(lc) / 10
    if (grepl("-a[0-9]$", method)) ctl$local.moves <- "ASI"
    # -m<d>: both PARNI's and ASI's moves, d / 20 each
    if (grepl("-m[0-9]$", method)) ctl$local.moves <- c("PARNI", "ASI")
    n0 <- regmatches(method, regexpr("[0-9]+(?=p(-[lam][0-9])?$)", method, perl = TRUE))
    lam <- if (length(n0)) p + 1 + as.numeric(n0) * p else NULL
    return(bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                  burnin.iterations = max(1, M %/% 4),
                  train.iterations = max(1, M %/% 4), lambda = lam,
                  amcmc.control = ctl))
  }
  switch(method,
    "BAS" = bas.lm(f, data = d, method = "BAS", n.models = M),
    "MCMC" = bas.lm(f, data = d, method = "MCMC", MCMC.iterations = 2 * M,
                    burnin.iterations = max(1, M %/% 4)),
    "MCMC+BAS" = bas.lm(f, data = d, method = "MCMC+BAS", n.models = M,
                        burnin.iterations = max(1, M %/% 4), train.iterations = M,
                        postprob.method = "BFPS"),
    "MCMC+BAS-dep" = bas.lm(f, data = d, method = "MCMC+BAS", n.models = M,
                            burnin.iterations = max(1, M %/% 4), train.iterations = M,
                            postprob.method = "BFPS", tree.prob = "dependent"),
    "MCMC+BAS-dep-2M" = bas.lm(f, data = d, method = "MCMC+BAS", n.models = M,
                               burnin.iterations = max(1, M %/% 4),
                               train.iterations = 2 * M,
                               postprob.method = "BFPS", tree.prob = "dependent"),
    "AMCMC" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                     burnin.iterations = max(1, M %/% 4),
                     train.iterations = max(1, M %/% 4)),
    "AMCMC-4x" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 8 * M,
                        burnin.iterations = M, train.iterations = M),
    "AMCMC-RB" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                        burnin.iterations = max(1, M %/% 4),
                        train.iterations = max(1, M %/% 4),
                        amcmc.control = list(RB.all = TRUE)),
    "AMCMC-noreorder" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                               burnin.iterations = max(1, M %/% 4),
                               train.iterations = max(1, M %/% 4),
                               amcmc.control = list(reorder = 0)),
    "AMCMC-ads" = , "AMCMC-asi" = bas.lm(f, data = d, method = "AMCMC",
                                         MCMC.iterations = 2 * M,
                                         burnin.iterations = max(1, M %/% 4),
                                         train.iterations = max(1, M %/% 4),
                                         amcmc.control = list(burnin = c(
                                           "AMCMC-ads" = "add-delete-swap",
                                           "AMCMC-asi" = "ASI")[[method]])),
    # a short burnin with ASI's or PARNI's moves, then the coupled proposal
    # for the rest of the burnin (amcmc.control$burnin.fraction): -s 1/4 of
    # the burnin with ASI, 1/16 with PARNI (an iteration of PARNI costs
    # about 10-20 of AMCMC's); AMCMC-parni the whole burnin with PARNI, -h
    # half, -q a quarter; -z5 caps the expected size of PARNI's neighbourhood
    # at 5 (amcmc.control$parni.size), so about 5 marginal likelihoods an
    # iteration
    "AMCMC-asi-s" = , "AMCMC-parni" = , "AMCMC-parni-s" = , "AMCMC-parni-h" = ,
    "AMCMC-parni-q" = , "AMCMC-parni-z5" = , "AMCMC-parni-hz5" = ,
    # PARNI's move as the local move after the burnin (local.moves =
    # "PARNI"), with probability 0.3 (the default local) or 0.1 (-lparni1);
    # -z5 with the expected neighbourhood at most 5 (parni.size)
    # AMCMC-old: the defaults before 2026-12-21, ASI's local moves with
    # probability 0.3
    "AMCMC-lparni" = , "AMCMC-lparni1" = , "AMCMC-lparni-z5" = , "AMCMC-old" =
      bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
             burnin.iterations = max(1, M %/% 4), train.iterations = max(1, M %/% 4),
             amcmc.control = switch(method,
               "AMCMC-asi-s" = list(burnin = "ASI", burnin.fraction = 1 / 4),
               "AMCMC-parni" = list(burnin = "PARNI"),
               "AMCMC-parni-s" = list(burnin = "PARNI", burnin.fraction = 1 / 16),
               "AMCMC-parni-h" = list(burnin = "PARNI", burnin.fraction = 1 / 2),
               "AMCMC-parni-q" = list(burnin = "PARNI", burnin.fraction = 1 / 4),
               "AMCMC-parni-z5" = list(burnin = "PARNI", parni.size = 5),
               "AMCMC-parni-hz5" = list(burnin = "PARNI", burnin.fraction = 1 / 2,
                                        parni.size = 5),
               "AMCMC-lparni" = list(local.moves = "PARNI"),
               "AMCMC-lparni1" = list(local.moves = "PARNI", local = 0.1),
               "AMCMC-lparni-z5" = list(local.moves = "PARNI", parni.size = 5),
               "AMCMC-old" = list(local.moves = "ASI", local = 0.3))),
    "AMCMC-ads-local" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                               burnin.iterations = max(1, M %/% 4),
                               train.iterations = max(1, M %/% 4),
                               amcmc.control = list(burnin = "add-delete-swap",
                                                    local = 0.5)),
    "AMCMC-4x-ads" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 8 * M,
                            burnin.iterations = M, train.iterations = M,
                            amcmc.control = list(burnin = "add-delete-swap")),
    "AMCMC-init0.1" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                             burnin.iterations = max(1, M %/% 4),
                             train.iterations = max(1, M %/% 4),
                             initprobs = c(1, rep(0.1, p))),
    "AMCMC-1ch" = , "AMCMC-2ch" = , "AMCMC-4ch" = , "AMCMC-2ch-same" =
      bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
             burnin.iterations = max(1, M %/% 4), train.iterations = max(1, M %/% 4),
             amcmc.control = switch(method,
                                    "AMCMC-1ch" = list(chains = 1),
                                    "AMCMC-2ch" = list(chains = 2),
                                    "AMCMC-4ch" = list(chains = 4),
                                    "AMCMC-2ch-same" = list(chains = 2, q0 = NA))),
    "AMCMC-init10p" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                             burnin.iterations = max(1, M %/% 4),
                             train.iterations = max(1, M %/% 4),
                             initprobs = c(1, rep(min(0.5, 10 / p), p))),
    "AMCMC-IS" = bas.lm(f, data = d, method = "AMCMC", importance.sampling = TRUE,
                        MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 4),
                        train.iterations = max(1, M %/% 4)),
    "ASI" = bas.lm(f, data = d, method = "ASI", MCMC.iterations = 2 * M,
                   burnin.iterations = max(1, M %/% 2)),
    "ASI-init" = bas.lm(f, data = d, method = "ASI", MCMC.iterations = 2 * M,
                        burnin.iterations = max(1, M %/% 2),
                        asi.control = list(start = "initial")),
    "ASI-RB" = bas.lm(f, data = d, method = "ASI", MCMC.iterations = 2 * M,
                      burnin.iterations = max(1, M %/% 2), asi.control = list(RB = TRUE)),
    "PARNI" = bas.lm(f, data = d, method = "PARNI", MCMC.iterations = 2 * M,
                     burnin.iterations = max(1, M %/% 2)),
    "PARNI-RB" = bas.lm(f, data = d, method = "PARNI", MCMC.iterations = 2 * M,
                        burnin.iterations = max(1, M %/% 2),
                        parni.control = list(RB = TRUE))
  )
}

# the estimators that apply to the output of a sampler: model probabilities
# (post), BMA weights (bma), PIPs, the estimated missing mass and log C
estimators_for <- function(f, method, M) {
  lw <- f$logmarg + f$logprior
  renorm <- list(post = f$postprobs.RN, bma = f$postprobs.RN, pip = f$probne0.RN,
                 missing = 0, logC = log_sum_exp(lw))
  freq <- list(post = f$freq / sum(f$freq), bma = f$freq / sum(f$freq),
               pip = f$probne0.MCMC, missing = 0, logC = NA)
  if (amcmc_variant(method)) return(list(freq = freq, renorm = renorm))
  switch(method,
    "BAS" = list(renorm = list(post = f$postprobs, bma = f$postprobs, pip = f$probne0,
                               missing = 0, logC = log_sum_exp(lw))),
    "MCMC" = , "AMCMC" = , "AMCMC-4x" = , "AMCMC-noreorder" = ,
    "AMCMC-init0.1" = , "AMCMC-init10p" = ,
    "AMCMC-1ch" = , "AMCMC-2ch" = , "AMCMC-4ch" = , "AMCMC-2ch-same" = , "AMCMC-ads" = , "AMCMC-asi" = ,
    "AMCMC-asi-s" = , "AMCMC-parni" = , "AMCMC-parni-s" = , "AMCMC-parni-h" = ,
    "AMCMC-parni-q" = , "AMCMC-parni-z5" = , "AMCMC-parni-hz5" = ,
    "AMCMC-lparni" = , "AMCMC-lparni1" = , "AMCMC-lparni-z5" = , "AMCMC-old" = ,
    "AMCMC-ads-local" = , "AMCMC-4x-ads" = list(freq = freq, renorm = renorm),
    "ASI" = , "ASI-init" = , "PARNI" = list(freq = freq, renorm = renorm),
    # RB: the Rao-Blackwellized PIPs, with the frequencies for the rest
    "AMCMC-RB" = , "ASI-RB" = , "PARNI-RB" = list(freq = freq, renorm = renorm,
                                   RB = modifyList(freq, list(pip = f$probne0.RB))),
    "MCMC+BAS" = , "MCMC+BAS-dep" = , "MCMC+BAS-dep-2M" = list(
      renorm = renorm,
      BFPS = list(post = f$postprobs, bma = f$postprobs.bma, pip = f$probne0,
                  missing = f$missing.mass, logC = f$logC)),
    "AMCMC-IS" = {
      res <- list(renorm = renorm)
      # HT and HH, and BFPS with Basu's model (size q) and the HT form (GS,
      # size pi); the names of the variants are those of the earlier runs
      ests <- list(HT = c("HT", "Basu", "q"), HH = c("HH", "Basu", "q"),
                   Bayes_HT = c("BFPS", "GS", "pi"), Bayes_Basu = c("BFPS", "Basu", "q"))
      for (est in names(ests)) {
        e <- ests[[est]]
        r <- BAS:::.fps.estimates(e[1], f$logmarg, f$logprior, log(f$sampleprobs),
                                  f$freq, f$which, f$n.vars, 2 * M, f$Pq, e[2], e[3])
        res[[est]] <- list(post = r$postprobs,
                           bma = if (is.null(r$postprobs.bma)) r$postprobs else r$postprobs.bma,
                           pip = r$probne0, missing = r$missing.mass, logC = r$logC)
      }
      res
    })
}

run_task <- function(task, cases) {
  file <- file.path(out, "tasks", paste0(task$id, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  case <- cases[[task$case]]
  tr <- truth_for(case)
  X <- centered_X(case)
  M <- budget_models(tr$p, task$budget)
  set.seed(task$seed)
  t0 <- proc.time()
  f <- tryCatch(suppressWarnings(run_sampler(case, task$method, M, tr$p)),
                error = function(e) e)
  t1 <- proc.time() - t0
  cpu <- t1[["elapsed"]]
  cpu_time <- t1[["user.self"]] + t1[["sys.self"]]
  base <- data.frame(case = task$case, method = task$method, budget = task$budget,
                     M = M, seed = task$seed, cpu = cpu, cpu_time = cpu_time)
  if (inherits(f, "error")) {
    res <- cbind(base, estimator = NA, error = conditionMessage(f))
    saveRDS(res, file)
    return(res)
  }
  exact <- !is.null(tr$lw)
  if (exact) {
    masks <- model_masks(f$which)
    p_true <- exp(tr$lw[masks + 1] - tr$logC)
    sampled_true <- sum(p_true)
  }
  rows <- lapply(names(ests <- estimators_for(f, task$method, M)), function(e) {
    v <- ests[[e]]
    beta <- bma_slopes(f, v$bma / sum(v$bma))
    l1 <- if (exact) sum(abs(v$post - p_true)) else NA
    data.frame(base, estimator = e, error = NA,
               n_models = f$n.models,
               pip_rmse = sqrt(mean((v$pip - tr$pip)[-1]^2)),
               pip_max = max(abs(v$pip - tr$pip)[-1]),
               pip_rmse_imp = rmse_sub((v$pip - tr$pip)[-1], tr$pip[-1] > 0.01),
               pip_rmse_unimp = rmse_sub((v$pip - tr$pip)[-1], tr$pip[-1] <= 0.01),
               tv = if (exact) 0.5 * (l1 + 1 - sampled_true) else NA,
               l1_sampled = l1,
               missing_est = v$missing,
               missing_true = if (exact) 1 - sampled_true else NA,
               logC_est = v$logC,
               logC_err = v$logC - tr$logC,
               fit_rmse = sqrt(mean((drop(X %*% beta) - tr$fitted)^2)) / tr$sdy)
  })
  res <- do.call(rbind, rows)
  # the estimates themselves, to score the run again against a new reference
  attr(res, "pips") <- lapply(ests, `[[`, "pip")
  saveRDS(res, file)
  res
}

# ---- run -------------------------------------------------------------------

cases <- if (heredity) heredity_cases() else if (tier == 2) tier2_cases() else tier1_cases()
if (!is.na(only_cases)) cases <- cases[strsplit(only_cases, ",")[[1]]]
if (!is.na(only_methods)) methods <- strsplit(only_methods, ",")[[1]]

# the exact posteriors (tier 1) or references (tier 2) first
for (k in names(cases)) {
  t0 <- proc.time()[["elapsed"]]
  invisible(truth_for(cases[[k]]))
  message(sprintf("truth %-10s %.0f s", k, proc.time()[["elapsed"]] - t0))
}
if (ref_only) quit(save = "no")

tasks <- expand.grid(seed = seq_len(reps), budget = 1:3, method = methods,
                     case = names(cases), stringsAsFactors = FALSE)
tasks$id <- with(tasks, paste(case, gsub("[^A-Za-z0-9]", "_", method), budget, seed, sep = "-"))
message(nrow(tasks), " runs")
results <- parallel::mclapply(split(tasks, seq_len(nrow(tasks))), run_task,
                              cases = cases, mc.cores = cores,
                              mc.preschedule = FALSE)
bad <- vapply(results, function(r) inherits(r, "try-error"), NA)
if (any(bad)) message(sum(bad), " runs failed in mclapply")
results <- do.call(rbind, lapply(results[!bad], function(r) {
  cols <- c("case", "method", "budget", "M", "seed", "cpu", "cpu_time", "estimator", "error",
            "n_models", "pip_rmse", "pip_max", "pip_rmse_imp", "pip_rmse_unimp", "tv", "l1_sampled", "missing_est",
            "missing_true", "logC_est", "logC_err", "fit_rmse")
  for (cc in setdiff(cols, names(r))) r[[cc]] <- NA
  r[, cols]
}))
write.csv(results, file.path(out, "results.csv"), row.names = FALSE)
message("results in ", file.path(out, "results.csv"))
