# The adaptive samplers of bas.lm on the 12-predictor miniature of the YWJ
# example (ywj_n1000_p500_r0.6_s1, the first 12 predictors; prior of
# gls-pips.R --beta=gls --g=9 --gamma=h10p, as in exact-kernel.R), against
# the exact posterior by enumeration, with the burnins of run.R: ADS (method
# "MCMC", burnin M / 4), CRAB ("AMCMC", burnin and training M / 4 each,
# otherwise defaults; CRAB-burnADS with amcmc.control$burnin =
# "add-delete-swap"), ASI and PARNI (burnin M / 2, defaults; omega adapted
# by Kiefer-Wolfowitz), 2M iterations after the burnin, --seeds replicates
# (--methods selects; default ADS,CRAB,ASI,PARNI).  Until 2026-12-21 ADS and
# CRAB ran with bas.lm's default burnin and training (25 p each).  For each run: the
# RMSE of the 12 PIPs, the largest error in the PIPs of x2 and x3, the CPU
# time, and PARNI's adapted omega.  Writes <out>/ywj12-samplers.csv (runs)
# and <out>/ywj12-samplers-summary.csv (means by sampler and M).
#   Rscript tools/benchmarks/ywj12-samplers.R --lib=<lib> --out=<dir> [--seeds=20]
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NULL); out <- opt("out", "ywj12-samplers")
seeds <- as.integer(opt("seeds", 20))
Ms <- 2^as.numeric(strsplit(opt("log2M", "10,12,14"), ",")[[1]])
if (!is.null(lib)) library(BAS, lib.loc = lib) else library(BAS)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
src <- readLines(file.path(here, "gls-pips.R"))
i <- grep("^ywj.case <- function", src); j <- i + which(src[(i + 1):length(src)] == "}")[1]
eval(parse(text = src[i:j]))
p <- 12
d <- ywj.case("ywj_n1000_p500_r0.6_s1")$data[, 1:(p + 1)]
pr <- ridge_fixed(9, scaled.X = FALSE); mp <- Bernoulli(10 / 500)
truth <- bas.lm(y ~ ., data = d, prior = pr, modelprior = mp, method = "BAS",
                n.models = 2^p)$probne0
one <- function(method, M, seed) {
  set.seed(seed)
  t <- system.time(f <- switch(method,
    ADS = bas.lm(y ~ ., data = d, prior = pr, modelprior = mp, method = "MCMC",
                 MCMC.iterations = 2 * M, burnin.iterations = M / 4),
    CRAB = bas.lm(y ~ ., data = d, prior = pr, modelprior = mp, method = "AMCMC",
                  MCMC.iterations = 2 * M, burnin.iterations = M / 4,
                  train.iterations = M / 4),
    "CRAB-burnADS" = bas.lm(y ~ ., data = d, prior = pr, modelprior = mp, method = "AMCMC",
                            MCMC.iterations = 2 * M, burnin.iterations = M / 4,
                            train.iterations = M / 4,
                            amcmc.control = list(burnin = "add-delete-swap")),
    ASI = bas.lm(y ~ ., data = d, prior = pr, modelprior = mp, method = "ASI",
                 MCMC.iterations = 2 * M, burnin.iterations = M / 2),
    PARNI = bas.lm(y ~ ., data = d, prior = pr, modelprior = mp, method = "PARNI",
                   MCMC.iterations = 2 * M, burnin.iterations = M / 2)))[[3]]
  pip <- if (method == "ADS" || startsWith(method, "CRAB")) f$probne0.MCMC else f$probne0
  data.frame(method, M, seed, cpu = t, err23 = max(abs(pip - truth)[3:4]),
             rmse = sqrt(mean((pip - truth)[-1]^2)),
             omega = if (method == "PARNI") f$omega else NA)
}
methods <- strsplit(opt("methods", "ADS,CRAB,ASI,PARNI"), ",")[[1]]
jobs <- expand.grid(seed = seq_len(seeds), M = Ms, method = methods,
                    stringsAsFactors = FALSE)
r <- do.call(rbind, lapply(seq_len(nrow(jobs)), function(k)
  one(jobs$method[k], jobs$M[k], jobs$seed[k])))
write.csv(r, file.path(out, "ywj12-samplers.csv"), row.names = FALSE)
s <- do.call(rbind, lapply(split(r, list(r$method, r$M)), function(x)
  data.frame(method = x$method[1], M = x$M[1], rmse = sqrt(mean(x$rmse^2)),
             rmse_se = sd(x$rmse^2) / sqrt(nrow(x)) / (2 * sqrt(mean(x$rmse^2))),
             err23 = mean(x$err23), cpu = mean(x$cpu),
             omega = mean(x$omega), omega_min = min(x$omega), omega_max = max(x$omega))))
s <- s[order(s$M, s$method), ]
write.csv(s, file.path(out, "ywj12-samplers-summary.csv"), row.names = FALSE)
print(s, digits = 3, row.names = FALSE)
