# Coefficient prior x model prior on tecator100 (p = 100): GLS's ridge
# (ridge_fixed(100, scaled.X = FALSE)), JZS and ridge_hyper_g(3, scaled.X =
# TRUE), each with Bernoulli(0.05) and beta.binomial(1, 1); 10 runs each of
# ADS, CABS and ASI at M = 2^14 (2M iterations, burnin M/4, training M/4;
# ASI burnin M/2), against 4 ADS runs of 4e6 iterations.
#   Rscript tools/benchmarks/prior-factorial.R --lib=<lib> --out=<cache dir> \
#     --data=tools/papers/amcmc/data --cores=8
# Runs are cached in <out>; writes <data>/prior-factorial.csv (by prior and
# sampler: PIP RMSE against the reference, run-to-run sd, median CPU, model
# size, efficiency against ADS), prior-factorial-ref.csv (the reference
# PIPs) and prior-tecator-eigen.csv (the eigenvalues of the centred X'X).
args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NULL); out <- opt("out", "prior-factorial"); data.dir <- opt("data", ".")
cores <- as.integer(opt("cores", 8))
suppressMessages(library(BAS, lib.loc = lib))
local({ e <- new.env(); sys.source("tools/benchmarks/cases.R", envir = e)
  assign("cs", Filter(function(x) x$name == "tecator100", e$tier2_cases())[[1]], globalenv()) })
dir.create(out, showWarnings = FALSE, recursive = TRUE)
betas <- list("ridge100" = ridge_fixed(100, scaled.X = FALSE), "JZS" = "JZS",
              "ridge-hg-scaled" = ridge_hyper_g(3, scaled.X = TRUE))
gammas <- list("Bern0.05" = Bernoulli(0.05), "BB(1,1)" = beta.binomial(1, 1))
M <- 2^14
jobs <- expand.grid(beta = names(betas), gamma = names(gammas), what = c("ADS", "CABS", "ASI", "REF"),
                    rep = 1:10, stringsAsFactors = FALSE)
jobs <- jobs[!(jobs$what == "REF" & jobs$rep > 4), ]
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  j <- jobs[i, ]; f <- file.path(out, sprintf("%s_%s_%s_%02d.rds", j$beta, j$gamma, j$what, j$rep))
  if (file.exists(f)) return(readRDS(f))
  set.seed(100 * j$rep + match(j$what, c("ADS", "CABS", "ASI", "REF")))
  a <- list(cs$formula, data = cs$data, prior = betas[[j$beta]], modelprior = gammas[[j$gamma]],
            coefficients = FALSE)
  t0 <- proc.time()
  o <- switch(j$what,
    ADS = do.call(bas.lm, c(a, method = "MCMC", MCMC.iterations = 2 * M, burnin.iterations = M / 4)),
    CABS = do.call(bas.lm, c(a, method = "AMCMC", MCMC.iterations = 2 * M, burnin.iterations = M / 4,
                             train.iterations = M / 4)),
    ASI = do.call(bas.lm, c(a, method = "ASI", MCMC.iterations = 2 * M, burnin.iterations = M / 2)),
    REF = do.call(bas.lm, c(a, method = "MCMC", MCMC.iterations = 4e6, burnin.iterations = 4e5)))
  tm <- proc.time() - t0
  r <- c(j, list(pip = o$probne0[-1], cpu = tm[[1]] + tm[[2]],
                 size = sum(o$probne0[-1]), models = o$n.models))
  saveRDS(r, f); r
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r$pip), TRUE)
if (any(bad)) { print(res[bad][1]); stop("some runs failed") }
pick <- function(b, g, w) Filter(function(r) r$beta == b && r$gamma == g && r$what == w, res)
tab <- NULL; reftab <- NULL
for (b in names(betas)) for (g in names(gammas)) {
  P <- do.call(rbind, lapply(pick(b, g, "REF"), `[[`, "pip")); ref <- colMeans(P)
  reftab <- rbind(reftab, data.frame(beta = b, gamma = g, var = seq_along(ref), pip = ref,
                                     se = apply(P, 2, sd) / sqrt(nrow(P)),
                                     range = apply(P, 2, function(x) diff(range(x)))))
  for (m in c("ADS", "CABS", "ASI")) {
    rr <- pick(b, g, m); Q <- do.call(rbind, lapply(rr, `[[`, "pip"))
    tab <- rbind(tab, data.frame(beta = b, gamma = g, method = m, runs = nrow(Q),
      rmse = sqrt(mean(sweep(Q, 2, ref)^2)), sd = sqrt(mean(apply(Q, 2, var))),
      cpu = median(sapply(rr, `[[`, "cpu")), size = median(sapply(rr, `[[`, "size")),
      models = median(sapply(rr, `[[`, "models")), ref.size = sum(ref)))
  }
}
tab$eff <- NA
for (k in unique(paste(tab$beta, tab$gamma))) {
  i <- paste(tab$beta, tab$gamma) == k; a <- i & tab$method == "ADS"
  tab$eff[i] <- tab$rmse[a]^2 * tab$cpu[a] / (tab$rmse[i]^2 * tab$cpu[i])
}
X <- scale(model.matrix(cs$formula, cs$data)[, -1], scale = FALSE)
write.csv(tab, file.path(data.dir, "prior-factorial.csv"), row.names = FALSE)
write.csv(reftab, file.path(data.dir, "prior-factorial-ref.csv"), row.names = FALSE)
write.csv(data.frame(d = eigen(crossprod(X), symmetric = TRUE, only.values = TRUE)$values,
                     sd = apply(X, 2, sd)),
          file.path(data.dir, "prior-tecator-eigen.csv"), row.names = FALSE)
print(tab, digits = 3)
