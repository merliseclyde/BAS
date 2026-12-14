# The tier-1 summary for the paper:
#   Rscript R/tier1-summary.R <tier1 out>
# <tier1 out>: tools/benchmarks/bfps-models.R (~/bas-bench/overnight-chains.sh,
# the tier-1 part).  Writes data/tier1-summary.csv: the rows of
# bfps-models-summary.csv for the samplers of this paper (MCMC, ASI and the
# AMCMC variants with MC.freq, normalize.ML and RB; not importance sampling
# or MCMC+BAS, which are Paper II), without the Pareto k columns.
args <- commandArgs(TRUE)
s <- read.csv(file.path(args[1], "bfps-models-summary.csv"))
keep <- grepl("^(MCMC|ASI|ASI RB|AMCMC( [^:]+)?): (MC.freq|normalize.ML|RB)$", s$variant)
s <- s[keep, setdiff(names(s), c("khat", "khat_bad"))]
write.csv(s, "data/tier1-summary.csv", row.names = FALSE)
