# The burnin of CABS (method = "AMCMC", two chains): the moves of the
# burnin (amcmc.control$burnin: the coupled proposal, ASI's independent
# flips, or add-delete-swap) and its length, on cases where samplers get
# stuck.  Records how far apart the chains are when their proposals are
# pooled (fit$amcmc.chain.diff), to see whether that predicts the error.
#   Rscript tools/benchmarks/cabs-burnin.R --lib=<lib> --out=<dir> --cores=8 \
#     --reps=20 --M=16384,65536
#   Rscript tools/benchmarks/cabs-burnin.R --summary --out=<dir>
# --variants= and --setups= (comma-separated names) select a subset.
# References: the tier-2 references (bas.lm defaults: ZS-null and
# beta-binomial(1, 1); <bench>/tier2-v3/truth) and those of gls-pips.R
# (<bench>/gls-ridge/<prior>/ref, the ADS chains), --bench=~/bas-bench.
# Runs are cached in <out>/runs; the summary is <out>/summary.csv: by case,
# variant and M, the PIP RMSE against the reference (over the runs), the
# median CPU time, the efficiency relative to the default (coupled, M/4),
# the median and largest chain.diff, and the correlation over runs between
# chain.diff (max) and the run's PIP RMSE.
args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
out <- opt("out", "cabs-burnin")
lib <- opt("lib", NULL)
bench <- path.expand(opt("bench", "~/bas-bench"))
cores <- as.integer(opt("cores", 8))
reps <- as.integer(opt("reps", 20))
Ms <- as.numeric(strsplit(opt("M", "16384,65536"), ",")[[1]])
dir.create(file.path(out, "runs"), recursive = TRUE, showWarnings = FALSE)

# case, prior on the coefficients, model prior, reference
setups <- list(
  "tecator100/ZS+BB"     = list(case = "tecator100", beta = "ZS-null", gamma = "bb",
                                ref = "tier2"),
  "FLS/ZS+BB"            = list(case = "FLS", beta = "ZS-null", gamma = "bb", ref = "tier2"),
  "sim_indep100/ZS+BB"   = list(case = "sim_indep100", beta = "ZS-null", gamma = "bb",
                                ref = "tier2"),
  "tecator100/gls+bb5"   = list(case = "tecator100", beta = "gls", gamma = "bb5",
                                ref = "gls-bb5"),
  "Boston103/hg+bb5"     = list(case = "Boston103", beta = "hg", gamma = "bb5",
                                ref = "hg-bb5"),
  "concrete91/hg+bern"   = list(case = "concrete91", beta = "hg", gamma = "bern",
                                ref = "hg-bern"))
# burnin moves and length (a fraction of M)
variants <- list("coupled M/4" = list(burnin = "coupled", frac = 1 / 4),
                 "ASI M/4" = list(burnin = "ASI", frac = 1 / 4),
                 "ADS M/4" = list(burnin = "add-delete-swap", frac = 1 / 4),
                 "coupled M/2" = list(burnin = "coupled", frac = 1 / 2),
                 "ASI M/2" = list(burnin = "ASI", frac = 1 / 2),
                 # batched adaptation (amcmc.control$batch)
                 "B=8" = list(burnin = "coupled", frac = 1 / 4, batch = 8),
                 "B=32" = list(burnin = "coupled", frac = 1 / 4, batch = 32),
                 "B=128" = list(burnin = "coupled", frac = 1 / 4, batch = 128),
                 "B=512" = list(burnin = "coupled", frac = 1 / 4, batch = 512))
pick <- function(x, name) {
  sel <- opt(name, NULL)
  if (is.null(sel)) x else x[strsplit(sel, ",")[[1]]]
}
variants <- pick(variants, "variants")
setups <- pick(setups, "setups")

reference <- function(s) {
  if (s$ref == "tier2") {
    r <- readRDS(file.path(bench, "tier2-v3", "truth", paste0(s$case, ".rds")))
    return(r$pip[-1])
  }
  f <- list.files(file.path(bench, "gls-ridge", s$ref, "ref"),
                  sprintf("^%s-ADS-[0-9]+[.]rds$", s$case), full.names = TRUE)
  colMeans(do.call(rbind, lapply(f, function(x) readRDS(x)$pip)))
}

summarize <- function() {
  f <- list.files(file.path(out, "runs"), "[.]rds$", full.names = TRUE)
  R <- do.call(rbind, lapply(f, function(x) { r <- readRDS(x)
    data.frame(setup = r$setup, variant = r$variant, M = r$M, rep = r$rep, rmse = r$rmse,
               cpu = r$cpu, size = r$size, diff.max = r$diff[1], diff.rms = r$diff[2]) }))
  S <- do.call(rbind, lapply(split(R, list(R$setup, R$variant, R$M), drop = TRUE), function(a)
    data.frame(setup = a$setup[1], variant = a$variant[1], M = a$M[1], runs = nrow(a),
               rmse = sqrt(mean(a$rmse^2)), worst = max(a$rmse), cpu = median(a$cpu),
               size = median(a$size), diff.med = median(a$diff.max), diff.max = max(a$diff.max),
               warned = mean(a$diff.max > 0.25),
               cor.diff.rmse = if (nrow(a) > 2 && sd(a$diff.max) > 0) cor(a$diff.max, a$rmse) else NA)))
  S$eff <- NA
  for (k in unique(paste(S$setup, S$M))) {
    i <- paste(S$setup, S$M) == k; b <- i & S$variant == "coupled M/4"
    if (any(b)) S$eff[i] <- S$rmse[b]^2 * S$cpu[b] / (S$rmse[i]^2 * S$cpu[i])
  }
  S <- S[order(S$setup, S$M, match(S$variant, names(variants))), ]
  write.csv(S, file.path(out, "summary.csv"), row.names = FALSE)
  S[] <- lapply(S, function(x) if (is.numeric(x)) signif(x, 3) else x)
  print(S, row.names = FALSE)
}
if ("--summary" %in% args) { summarize(); quit(save = "no") }

suppressMessages(library(BAS, lib.loc = lib))
local({
  e <- new.env(); sys.source("tools/benchmarks/cases.R", envir = e)
  cs <- e$tier2_cases()
  assign("all.cases", setNames(cs, sapply(cs, `[[`, "name")), globalenv())
})
refs <- lapply(setups, reference)
jobs <- expand.grid(rep = seq_len(reps), variant = names(variants), M = Ms,
                    setup = names(setups), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  j <- jobs[i, ]; s <- setups[[j$setup]]; v <- variants[[j$variant]]
  file <- file.path(out, "runs", sprintf("%s-%s-M%d-%03d.rds", gsub("[/+ ]", "_", j$setup),
                                          gsub("[/ ]", "", j$variant), j$M, j$rep))
  if (file.exists(file)) return(invisible(NULL))
  case <- all.cases[[s$case]]
  p <- ncol(model.matrix(case$formula, case$data)) - 1
  prior <- switch(s$beta, "ZS-null" = "ZS-null", "gls" = ridge_fixed(100, scaled.X = FALSE),
                  "hg" = ridge_hyper_g(3, scaled.X = TRUE))
  mp <- switch(s$gamma, "bern" = Bernoulli(0.05), "bb5" = beta.binomial(1, (p - 5) / 5),
               "bb" = beta.binomial(1, 1))
  M <- j$M
  set.seed(1000 * j$rep + 7)      # the same seed for every variant
  t0 <- proc.time()
  fit <- suppressWarnings(bas.lm(case$formula, data = case$data, prior = prior, modelprior = mp,
                method = "AMCMC", MCMC.iterations = 2 * M,
                burnin.iterations = max(1, round(M * v$frac)), train.iterations = max(1, M %/% 4),
                amcmc.control = list(burnin = v$burnin,
                                     batch = if (is.null(v$batch)) 1 else v$batch),
                coefficients = FALSE))
  tm <- proc.time() - t0
  pip <- fit$probne0[-1]
  r <- list(setup = j$setup, variant = j$variant, M = M, rep = j$rep,
            rmse = sqrt(mean((pip - refs[[j$setup]])^2)), cpu = tm[[1]] + tm[[2]],
            size = sum(pip), diff = fit$amcmc.chain.diff, pip = pip)
  saveRDS(r, file)
  invisible(NULL)
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) { print(res[bad][1]); stop("some runs failed") }
summarize()
