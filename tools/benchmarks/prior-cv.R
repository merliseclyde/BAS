# Out-of-sample prediction under the priors of gls-pips.R: does the larger
# posterior model size under beta-binomial model priors come from signal in
# the data, or from the prior?  K-fold cross-validation of the BMA and median
# probability model (MPM) predictions on Boston103 and concrete91 (main
# effects standardized on all the data before the products, as in cases.R,
# which uses no y), for the coefficient priors
#   gls        ridge_fixed(100, scaled.X = FALSE)         (Griffin et al.)
#   hg-scaled  ridge_hyper_g(3, scaled.X = TRUE)
#   ridge100s  ridge_fixed(100, scaled.X = TRUE)          (Liang et al., PARNI)
#   jzs        "JZS" (the default of bas.lm)
#   g-sqrtn    "g-prior" with g = sqrt(n)    (Porwal and Raftery, 2022)
#   eb-local   "EB-local"                    (Porwal and Raftery, 2022)
# crossed with the model priors
#   bern       Bernoulli(0.05)
#   bb5        beta.binomial(1, (p - 5)/5)  (5 expected variables)
#   bb         beta.binomial(1, 1)
# Each fold is fitted by --chains independent runs of add-delete-swap MCMC
# with --iterations iterations each (burnin a tenth); the BMA predictions
# are averaged over the chains, and the spread of the CV error between the
# chains measures the Monte Carlo error (concrete91 under Bernoulli(0.05)
# has not converged at 2^20 iterations).  The full-model least squares and
# the mean of y are baselines.
#   Rscript tools/benchmarks/prior-cv.R --lib=<lib> --out=<dir> --cores=8 \
#     --cases=Boston103,concrete91 --folds=10 --iterations=1e6 --chains=4
#   Rscript tools/benchmarks/prior-cv.R --summary --out=<dir>
# Each fold and chain is cached in <out>/folds/; the summary is
# <out>/cv-summary.csv: by case and prior, the RMS prediction error (over
# all the observations) of BMA averaged over the chains, the standard error
# of the difference between priors that comes from the folds (se.BMA, the
# sd of the fold RMSEs / sqrt(folds)), the RMS error of each chain's BMA
# (rmse.BMA.chains: mean, and mc.sd: sd over the chains), the same for the
# MPM of each chain, the posterior mean and MPM sizes (means over folds and
# chains), and the CPU time.  dep.mean and dep.max: the dependence among
# the inclusion indicators in the posterior, the mean and largest absolute
# correlation (weighted by the MCMC frequencies) between the indicators with
# PIP in (0.05, 0.95), n.uncertain of them; dep.mi = -log det(R) / 2 / n.uncertain,
# the Gaussian approximation of their total correlation per indicator (0
# under independence).  Means over folds and chains.  cv-folds.csv holds
# the RMSE of each fold (BMA averaged over the chains), for paired
# comparisons between priors.
args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
out <- opt("out", "prior-cv")
lib <- opt("lib", NULL)
cores <- as.integer(opt("cores", 8))
cases <- strsplit(opt("cases", "Boston103,concrete91"), ",")[[1]]
K <- as.integer(opt("folds", 10))
iterations <- as.numeric(opt("iterations", 1e6))
chains <- as.integer(opt("chains", 4))
betas <- strsplit(opt("betas", "gls,hg-scaled"), ",")[[1]]
gammas <- strsplit(opt("gammas", "bern,bb5,bb"), ",")[[1]]
dir.create(file.path(out, "folds"), recursive = TRUE, showWarnings = FALSE)

summarize <- function() {
  f <- list.files(file.path(out, "folds"), "[.]rds$", full.names = TRUE)
  R <- lapply(f, readRDS)
  FR <- NULL
  key <- unique(do.call(rbind, lapply(R, function(r)
    data.frame(case = r$case, prior = r$prior, stringsAsFactors = FALSE))))
  S <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
    rr <- Filter(function(r) r$case == key$case[i] && r$prior == key$prior[i], R)
    folds <- sort(unique(sapply(rr, `[[`, "fold")))
    ch <- sort(unique(sapply(rr, `[[`, "chain")))
    get <- function(f, c) Filter(function(r) r$fold == f && r$chain == c, rr)[[1]]
    # BMA averaged over the chains, fold by fold
    pooled <- lapply(folds, function(f) {
      g <- Filter(function(r) r$fold == f, rr)
      list(y = g[[1]]$y, BMA = rowMeans(sapply(g, `[[`, "BMA")))
    })
    e <- unlist(lapply(pooled, function(r) r$y - r$BMA))
    fold.rmse <- sapply(pooled, function(r) sqrt(mean((r$y - r$BMA)^2)))
    # each chain's CV error over all the folds
    chain.rmse <- function(w) sapply(ch, function(c)
      sqrt(mean(unlist(lapply(folds, function(f) { r <- get(f, c); r$y - r[[w]] }))^2)))
    cb <- chain.rmse("BMA"); cm <- chain.rmse("MPM")
    m.of <- function(nm) mean(unlist(lapply(rr, function(r)
      if (is.null(r[[nm]])) NA else r[[nm]])), na.rm = TRUE)
    FR <<- rbind(FR, data.frame(case = key$case[i], prior = key$prior[i],
                                fold = folds, rmse = fold.rmse))
    data.frame(case = key$case[i], prior = key$prior[i], folds = length(folds),
               chains = length(ch),
               rmse.BMA = sqrt(mean(e^2)), se.BMA = sd(fold.rmse) / sqrt(length(folds)),
               rmse.BMA.chains = mean(cb), mc.sd.BMA = if (length(ch) > 1) sd(cb) else NA,
               rmse.MPM.chains = mean(cm), mc.sd.MPM = if (length(ch) > 1) sd(cm) else NA,
               size = mean(sapply(rr, `[[`, "size")),
               size.MPM = mean(sapply(rr, `[[`, "size.MPM")),
               models = mean(sapply(rr, `[[`, "models")),
               n.uncertain = m.of("n.uncertain"), dep.mean = m.of("dep.mean"),
               dep.max = m.of("dep.max"), dep.mi = m.of("dep.mi"),
               cpu = sum(sapply(rr, `[[`, "cpu")))
  }))
  S <- S[order(S$case, S$prior), ]
  write.csv(S, file.path(out, "cv-summary.csv"), row.names = FALSE)
  write.csv(FR, file.path(out, "cv-folds.csv"), row.names = FALSE)
  S[] <- lapply(S, function(x) if (is.numeric(x)) signif(x, 3) else x)
  print(S, row.names = FALSE)
}
if ("--summary" %in% args) { summarize(); quit(save = "no") }

suppressMessages(library(BAS, lib.loc = lib))

# the dependence among the uncertain inclusion indicators (see above)
indicator_dependence <- function(fit) {
  pip <- fit$probne0.MCMC[-1]
  u <- which(pip > 0.05 & pip < 0.95)
  if (length(u) < 2) return(list(n.uncertain = length(u), dep.mean = NA,
                                 dep.max = NA, dep.mi = NA))
  Z <- t(vapply(fit$which, function(w) as.numeric(u %in% w), numeric(length(u))))
  R <- cov.wt(Z, wt = fit$freq / sum(fit$freq), cor = TRUE)$cor
  off <- abs(R[upper.tri(R)])
  list(n.uncertain = length(u), dep.mean = mean(off), dep.max = max(off),
       dep.mi = -0.5 * as.numeric(determinant(R)$modulus) / length(u))
}
local({
  e <- new.env(); sys.source("tools/benchmarks/cases.R", envir = e)
  cs <- e$tier2_cases()
  assign("all.cases", setNames(cs, sapply(cs, `[[`, "name")), globalenv())
})
jobs <- expand.grid(chain = seq_len(chains), fold = seq_len(K), gamma = gammas,
                    beta = c(betas, "baseline"), case = cases, stringsAsFactors = FALSE)
jobs <- jobs[jobs$beta != "baseline" | (jobs$gamma == gammas[1] & jobs$chain == 1), ]
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  j <- jobs[i, ]
  prior.name <- if (j$beta == "baseline") "baseline" else paste(j$beta, j$gamma, sep = "+")
  file <- file.path(out, "folds", sprintf("%s-%s-%02d-%d.rds", j$case, prior.name, j$fold, j$chain))
  if (file.exists(file)) return(invisible(NULL))
  case <- all.cases[[j$case]]
  d <- case$data; n <- nrow(d)
  set.seed(2026)                       # the same folds for every prior
  fold.of <- sample(rep(seq_len(K), length.out = n))
  train <- d[fold.of != j$fold, ]; test <- d[fold.of == j$fold, ]
  yname <- all.vars(case$formula)[1]
  t0 <- proc.time()
  if (j$beta == "baseline") {
    ols <- lm(case$formula, data = train)
    r <- list(BMA = suppressWarnings(predict(ols, newdata = test)),
              MPM = rep(mean(train[[yname]]), nrow(test)),
              size = ncol(model.matrix(case$formula, train)) - 1, size.MPM = 0, models = 1)
    prior.name <- "baseline: BMA = full OLS, MPM = mean"
  } else {
    p <- ncol(model.matrix(case$formula, train)) - 1
    prior <- switch(j$beta, "gls" = ridge_fixed(100, scaled.X = FALSE),
                    "hg-scaled" = ridge_hyper_g(3, scaled.X = TRUE),
                    "ridge100s" = ridge_fixed(100, scaled.X = TRUE),
                    "jzs" = "JZS", "g-sqrtn" = "g-prior", "eb-local" = "EB-local",
                    stop("unknown beta prior: ", j$beta))
    alpha <- if (j$beta == "g-sqrtn") sqrt(nrow(train)) else NULL
    mp <- switch(j$gamma, "bern" = Bernoulli(0.05), "bb5" = beta.binomial(1, (p - 5) / 5),
                 "bb" = beta.binomial(1, 1))
    set.seed(1000 * j$chain + j$fold)
    fit <- do.call(bas.lm, c(list(case$formula, data = train, prior = prior, modelprior = mp,
                  method = "MCMC", MCMC.iterations = iterations,
                  burnin.iterations = iterations / 10, coefficients = FALSE),
                  if (!is.null(alpha)) list(alpha = alpha)))
    r <- list(BMA = predict(fit, newdata = test, estimator = "BMA")$fit,
              MPM = predict(fit, newdata = test, estimator = "MPM")$fit,
              size = sum(fit$probne0[-1]), size.MPM = sum(fit$probne0[-1] > 0.5),
              models = fit$n.models)
    r <- c(r, indicator_dependence(fit))
  }
  tm <- proc.time() - t0
  r <- c(r, list(case = j$case, prior = prior.name, fold = j$fold, chain = j$chain,
                 y = test[[yname]],
                 cpu = tm[[1]] + tm[[2]]))
  saveRDS(r, file)
  invisible(NULL)
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) { print(res[bad][1]); stop("some folds failed") }
summarize()
