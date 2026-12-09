# The super-population models of postprob.method = "BFPS" (bfps.model)
# against the exact posterior by enumeration, for MCMC+BAS (sampling
# without replacement from the independent or dependent tree) and AMCMC
# with importance sampling (with replacement).  Each sampler is run once
# per seed; the estimators are computed from the same sample with the R
# reference .fps.estimates() (which agrees with the C to 1e-14), so that
# the comparisons are paired.
#
#   Rscript tools/benchmarks/bfps-models.R --lib=<lib> --out=<dir> --reps=20 --cores=8
#
# Writes <out>/bfps-models.csv and <out>/bfps-models-table.tex.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a) else default
}
lib <- opt("lib", NULL)
out <- opt("out", "bench-bfps")
reps <- as.integer(opt("reps", "20"))
cores <- as.integer(opt("cores", "4"))
library(BAS, lib.loc = lib)
library(parallel)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

lse <- BAS:::.log.sum.exp
key <- function(w) vapply(w, paste, "", collapse = ",")

# the cases: data, model, the exact posterior, and the budgets
data(UScrime, package = "MASS")
UScrime[, -2] <- log(UScrime[, -2])
data(Pima.tr, package = "MASS")
data(crabs, package = "glmbb")
cases <- list(
  UScrime = list(
    fit = function(...) bas.lm(y ~ ., data = UScrime, modelprior = uniform(), ...),
    budgets = c(250, 500, 1000)),
  crabs = list(
    fit = function(...) bas.lm(log(satell + 1) ~ color * spine * width + weight,
                               data = crabs, modelprior = uniform(),
                               force.heredity = TRUE, ...),
    budgets = c(15, 20, 30)),
  Pima = list(
    fit = function(...) bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                                betaprior = bic.prior(), modelprior = uniform(), ...),
    budgets = c(20, 40, 80), glm = TRUE)
)
truth <- lapply(cases, function(cs) {
  ex <- cs$fit(method = "BAS", n.models = 2^15)
  lw <- ex$logmarg + ex$logprior
  list(key = key(ex$which), post = exp(lw - lse(lw)), pip = ex$probne0,
       logC = lse(lw))
})

bfps.models <- list(Basu.q = c("Basu", "q"), GS.q = c("GS", "q"),
                    Basu.pi = c("Basu", "pi"), GS.pi = c("GS", "pi"))

# the errors of one estimate
score <- function(case, f, post, pip, logC, missing) {
  tr <- truth[[case]]
  k <- match(key(f$which), tr$key)
  true.missing <- 1 - sum(tr$post[k][post > 0])
  c(pip.rmse = sqrt(mean((pip - tr$pip)^2)),
    dlogC = logC - tr$logC,
    dmissing = missing - true.missing,
    n = sum(post > 0))
}

estimates <- function(case, f, sampler, n.draws) {
  rows <- list()
  add <- function(est, e) rows[[est]] <<- e
  lw <- f$logmarg + f$logprior
  if (sampler == "AMCMC") {
    for (est in c("HT", "HH")) {
      r <- BAS:::.fps.estimates(est, f$logmarg, f$logprior, log(f$sampleprobs),
                                f$freq, f$which, f$n.vars, n.draws, f$Pq)
      add(est, score(case, f, r$postprobs, r$probne0, r$logC, r$missing.mass))
    }
  }
  for (m in names(bfps.models)) {
    r <- BAS:::.fps.estimates("BFPS", f$logmarg, f$logprior, log(f$sampleprobs),
                              f$freq, f$which, f$n.vars, n.draws, f$Pq,
                              bfps.models[[m]][1], bfps.models[[m]][2])
    add(paste0("BFPS ", m), score(case, f, r$postprobs, r$probne0, r$logC,
                                  r$missing.mass))
  }
  rows
}

tasks <- do.call(rbind, lapply(names(cases), function(case)
  do.call(rbind, lapply(cases[[case]]$budgets, function(b)
    expand.grid(case = case, budget = b, seed = seq_len(reps),
                sampler = c("MCMC+BAS ind", "MCMC+BAS dep", "AMCMC"),
                stringsAsFactors = FALSE)))))
# AMCMC is not available in bas.glm, and ignores force.heredity
tasks <- tasks[!(tasks$case %in% c("Pima", "crabs") & tasks$sampler == "AMCMC"), ]

run.task <- function(i) {
  t <- tasks[i, ]
  cs <- cases[[t$case]]
  set.seed(t$seed)
  if (t$sampler == "AMCMC") {
    # T draws with replacement: about as many distinct models as the
    # budget of MCMC+BAS needs at least 2 to 4 times as many draws
    n.draws <- 3L * t$budget
    tm <- system.time(f <- cs$fit(method = "AMCMC", postprob.method = "HT",
                                  MCMC.iterations = n.draws,
                                  train.iterations = 2L * t$budget))[["elapsed"]]
  } else {
    n.draws <- 1
    tm <- system.time(f <- cs$fit(method = "MCMC+BAS", postprob.method = "BFPS",
                                  tree.prob = if (t$sampler == "MCMC+BAS dep") "dependent" else "independent",
                                  n.models = t$budget,
                                  train.iterations = 2L * t$budget))[["elapsed"]]
  }
  rows <- estimates(t$case, f, sub(" .*", "", t$sampler), n.draws)
  # normalize.ML with the first stage kept (the default of MCMC+BAS) on
  # the same seed
  if (t$sampler != "AMCMC") {
    set.seed(t$seed)
    g <- cs$fit(method = "MCMC+BAS",
                tree.prob = if (t$sampler == "MCMC+BAS dep") "dependent" else "independent",
                n.models = t$budget, train.iterations = 2L * t$budget)
    rows[["normalize.ML (kept)"]] <- score(t$case, g, g$postprobs, g$probne0,
                                           lse(g$logmarg + g$logprior), 0)
  }
  do.call(rbind, lapply(names(rows), function(e)
    data.frame(t, estimator = e, t(rows[[e]]), sec = tm, row.names = NULL)))
}
res <- do.call(rbind, mclapply(seq_len(nrow(tasks)), run.task, mc.cores = cores))
write.csv(res, file.path(out, "bfps-models.csv"), row.names = FALSE)

# the summary: mean over the seeds of the RMSE of the PIPs, the RMSE of the
# error of log C, and the mean error of the missing mass
s <- aggregate(cbind(pip.rmse, dlogC2 = dlogC^2, dmissing, n, sec) ~
                 case + budget + sampler + estimator, data = res, FUN = mean)
s$logC.rmse <- sqrt(s$dlogC2)
s <- s[order(s$case, s$sampler, s$budget, s$estimator), ]
write.csv(s, file.path(out, "bfps-models-summary.csv"), row.names = FALSE)

# a LaTeX table per case: PIP RMSE / RMSE of log C
est.order <- c("normalize.ML (kept)", "HT", "HH", "BFPS Basu.q", "BFPS GS.q",
               "BFPS Basu.pi", "BFPS GS.pi")
est.label <- c("normalize.ML (kept)" = "normalize.ML, kept", HT = "HT", HH = "HH",
               "BFPS Basu.q" = "BFPS Basu, $q$", "BFPS GS.q" = "BFPS GS, $q$",
               "BFPS Basu.pi" = "BFPS Basu, $\\tilde\\pi$", "BFPS GS.pi" = "BFPS GS, $\\tilde\\pi$")
fmt <- function(x, d) formatC(x, format = "f", digits = d)
lines <- character()
for (case in names(cases)) {
  sc <- s[s$case == case, ]
  cols <- unique(sc[, c("sampler", "budget")])
  cols <- cols[order(match(cols$sampler, c("MCMC+BAS ind", "MCMC+BAS dep", "AMCMC")), cols$budget), ]
  lines <- c(lines, sprintf("%% %s", case),
             sprintf("\\begin{tabular}{@{}l%s@{}}", strrep("r", nrow(cols))),
             "\\toprule",
             paste0(" & ", paste(sprintf("\\code{%s}", sub("MCMC\\+BAS ", "", cols$sampler)), collapse = " & "), " \\\\"),
             paste0(" & ", paste(cols$budget, collapse = " & "), " \\\\"),
             "\\midrule")
  titles <- c(pip.rmse = "RMSE of the PIPs", logC.rmse = "RMSE of $\\log \\hat C$",
              dmissing = "mean error of the missing mass")
  for (metric in names(titles)) {
    lines <- c(lines, sprintf("\\multicolumn{%d}{@{}l}{\\emph{%s}} \\\\", nrow(cols) + 1,
                              titles[[metric]]))
    for (e in est.order) {
      v <- vapply(seq_len(nrow(cols)), function(i) {
        r <- sc[sc$sampler == cols$sampler[i] & sc$budget == cols$budget[i] & sc$estimator == e, ]
        if (nrow(r) == 0 || (metric != "pip.rmse" && e == "normalize.ML (kept)")) "--"
        else fmt(r[[metric]], 3)
      }, "")
      if (all(v == "--")) next
      lines <- c(lines, paste0(est.label[[e]], " & ", paste(v, collapse = " & "), " \\\\"))
    }
  }
  nd <- vapply(seq_len(nrow(cols)), function(i) {
    r <- sc[sc$sampler == cols$sampler[i] & sc$budget == cols$budget[i] & sc$estimator == "BFPS Basu.q", ]
    fmt(r$n, 0)
  }, "")
  ts <- vapply(seq_len(nrow(cols)), function(i) {
    r <- sc[sc$sampler == cols$sampler[i] & sc$budget == cols$budget[i] & sc$estimator == "BFPS Basu.q", ]
    fmt(r$sec, 3)
  }, "")
  lines <- c(lines, "\\midrule", paste0("models in $\\Samp$ & ", paste(nd, collapse = " & "), " \\\\"),
             paste0("seconds & ", paste(ts, collapse = " & "), " \\\\"),
             "\\bottomrule", "\\end{tabular}", "")
}
writeLines(lines, file.path(out, "bfps-models-table.tex"))
print(s[, c("case", "sampler", "budget", "estimator", "n", "pip.rmse", "logC.rmse", "dmissing", "sec")],
      row.names = FALSE, digits = 3)
