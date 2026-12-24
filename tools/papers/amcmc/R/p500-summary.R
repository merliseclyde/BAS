# Summaries for the YWJ p = 500 example of the coupling paper
# (coupling.Rnw, Section sec:p500 and the supplement).
#
#   Rscript R/p500-summary.R [bench = ~/bas-bench] [version = v2]   (from tools/papers/amcmc)
#
# v2 (2026-12-22, ~/bas-bench/p500-v2.sh, BAS df6e7cb8 in lib-p500; the paper
# reads these): the same designs, prior and budgets, with ADS, ASI, PARNI,
# CRAB's default (CABS: PARNI's local moves, w = 0.1), CABS-l3 (PARNI's moves,
# w = 0.3), CABS-a0 (CRAB alone), CABS-a3 (the old default: ASI's moves,
# w = 0.3) and CABS-a9; outputs data/p500-pair-v2.csv, data/p500-cases-v2.csv.
# v3 (2026-12-23): the v2 runs scored against wTGS references (bas.lm(method =
# "TGS"), 16 chains of 2e8 iterations for the pair case, 8 of 1e8 for the
# others; ~/bas-bench/tgs-ref.sh, in <bench>/tgs-ref/ywj/ref) where they
# exist, else the old reference (column ref); outputs data/p500-*-v3.csv.
# Against wTGS the old reference's MSE on the pair case is 3.5e-9 (its ADS
# half 1.8e-8: x2 and x3 0.002 low; its ASI half 5.3e-10), the wTGS noise
# 8e-12.
# v1 (version = v1) is the run below.
#
# Inputs (tools/benchmarks/gls-pips.R --beta=gls --g=9 --gamma=h10p, BAS at
# d35d4da1 in lib-night, VECLIB_MAXIMUM_THREADS=1; ~/bas-bench/night2.sh):
#   <bench>/night2/defmix-full/ywj  full CRAB with ASI's moves at weight
#                          local = 0, 0.1, 0.3, 0.5, 0.7, 0.9 (CABS-a<d>; 0.3
#                          is the default) and ASI: the pair case, 50 paired
#                          reps at M = 2^14, 2^16, 2^18, 2^20; the other 7
#                          rho = 0.6 cases, 10 reps at M = 2^16, 2^18
#   <bench>/ywj/ref        the reference: 64 chains of 4e7 iterations (32 ADS,
#                          32 ASI) per case
# Outputs: data/p500-pair.csv (the pair case: one row per sampler and M) and
# data/p500-cases.csv (the 8 cases at M = 2^16 and 2^18).  MSE is the mean over the 500
# PIPs of the squared error against the reference, averaged over replicates;
# accuracy = MSE(ASI) / MSE, efficiency = accuracy x CPU(ASI) / CPU (equal
# CPU time); ASI is the paired ASI run of the same directory.  _imp and
# _unimp: the same over the variables with a reference PIP above 0.01 and
# over the rest.

args <- commandArgs(trailingOnly = TRUE)
bench <- path.expand(if (length(args)) args[1] else "~/bas-bench")
version <- if (length(args) > 1) args[2] else "v2"
pair <- "ywj_n1000_p500_r0.6_s1"

ref.dir <- function(case) {
  tgs <- file.path(bench, "tgs-ref/ywj/ref")
  if (version == "v3" && length(list.files(tgs, paste0("^", case, "-TGS-")))) tgs
  else file.path(bench, "ywj/ref")
}
reference <- function(case) {
  f <- list.files(ref.dir(case), paste0("^", case, "-"), full.names = TRUE)
  colMeans(do.call(rbind, lapply(f, function(x) readRDS(x)$pip)))
}
runs <- function(dir, case) {
  f <- list.files(file.path(bench, dir, "runs"), paste0("^", case, "-"), full.names = TRUE)
  ref <- reference(case)
  imp <- ref > 0.01
  do.call(rbind, lapply(f, function(x) {
    r <- readRDS(x)
    data.frame(case = case, ref = if (grepl("tgs-ref", ref.dir(case))) "TGS" else "ADS+ASI",
               method = r$method, M = r$M, rep = r$rep,
               mse = mean((r$pip - ref)^2), cpu = r$cpu,
               mse_imp = mean((r$pip - ref)[imp]^2), mse_unimp = mean((r$pip - ref)[!imp]^2),
               n_imp = sum(imp),
               e2 = r$pip[2] - ref[2], e3 = r$pip[3] - ref[3],
               share23 = sum((r$pip[2:3] - ref[2:3])^2) / sum((r$pip - ref)^2))
  }))
}
# the weight on the local moves (ASI: 1) and their kind
weight <- function(m)
  ifelse(m == "ASI", 1, ifelse(m == "CABS", 0.1,
    suppressWarnings(as.numeric(sub("^CABS-[al]", "", m)) / 10)))
local.kind <- function(m)
  ifelse(grepl("^CABS-a", m), "ASI", ifelse(m %in% c("CABS", "CABS-l3"), "PARNI", NA))
label <- function(m)
  ifelse(m %in% c("ASI", "ADS", "PARNI"), m,
    ifelse(m == "CABS-a0", "CRAB, w = 0",
      sprintf("CRAB, %s w = %.1f", local.kind(m), weight(m))))
summ <- function(d, dir) {
  a <- do.call(rbind, lapply(split(d, list(d$case, d$method, d$M), drop = TRUE), function(z)
    data.frame(case = z$case[1], ref = z$ref[1], method = z$method[1], M = z$M[1], reps = nrow(z),
               mse = mean(z$mse), cpu = mean(z$cpu), bias_x2 = mean(z$e2),
               mse_imp = mean(z$mse_imp), mse_unimp = mean(z$mse_unimp), n_imp = z$n_imp[1],
               rmse_x2 = sqrt(mean(z$e2^2)), share23 = median(z$share23))))
  s <- a[a$method == "ASI", c("case", "M", "mse", "cpu", "mse_imp", "mse_unimp")]
  names(s)[3:6] <- c("mse_asi", "cpu_asi", "mse_imp_asi", "mse_unimp_asi")
  a <- merge(a, s, by = c("case", "M"))
  a$accuracy <- a$mse_asi / a$mse
  a$efficiency <- a$accuracy * a$cpu_asi / a$cpu
  # the same over the variables with a reference PIP above 0.01 (imp) and
  # the rest (unimp), as Liang, Livingstone and Griffin
  a$accuracy_imp <- a$mse_imp_asi / a$mse_imp
  a$accuracy_unimp <- a$mse_unimp_asi / a$mse_unimp
  a$efficiency_imp <- a$accuracy_imp * a$cpu_asi / a$cpu
  a$efficiency_unimp <- a$accuracy_unimp * a$cpu_asi / a$cpu
  a$cpu_ratio <- a$cpu / a$cpu_asi
  a$weight_asi <- ifelse(grepl("^CABS-a", a$method) | a$method == "ASI", weight(a$method), NA)
  a$weight <- weight(a$method)
  a$local_moves <- local.kind(a$method)
  a$sampler <- label(a$method)
  a$source <- dir
  a[order(a$case, a$M, a$weight_asi, a$method), ]
}

src <- if (version == "v1") "night2/defmix-full/ywj" else "p500-v2/ywj"
tag <- if (version == "v1") "night2" else "p500-v2"
sfx <- if (version == "v1") "" else paste0("-", version)
out <- summ(runs(src, pair), tag)
write.csv(out, sprintf("data/p500-pair%s.csv", sfx), row.names = FALSE)
print(out[, c("source", "sampler", "M", "reps", "accuracy", "efficiency", "cpu_ratio",
              "bias_x2", "rmse_x2", "share23")], digits = 3, row.names = FALSE)

cases <- grep("r0[.]6", unique(sub("-(ASI|ADS|PARNI|CABS).*", "", list.files(file.path(bench, src, "runs")))), value = TRUE)
allc <- do.call(rbind, lapply(cases, function(k) {
  d <- runs(src, k)
  summ(d[d$M %in% c(65536, 262144), ], tag)
}))
allc$design <- sub("ywj_(n[0-9]+)_p500_r0.6_s(.*)", "\\1, SNR \\2", allc$case)
write.csv(allc, sprintf("data/p500-cases%s.csv", sfx), row.names = FALSE)
for (m in c(65536, 262144)) for (col in c("accuracy", "efficiency")) {
  cat("\nM =", m, col, "\n")
  w <- reshape(allc[allc$method != "ASI" & allc$M == m, c("design", "method", col)],
               idvar = "design", timevar = "method", direction = "wide")
  print(w, digits = 2, row.names = FALSE)
}
cat("\nCPU ratio by weight, other cases:\n")
print(tapply(allc$cpu_ratio, list(allc$M, allc$method), mean), digits = 2)
