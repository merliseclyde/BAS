# Benchmarks of the samplers and estimators

Compares the samplers of `bas.lm()` and the estimators of posterior model
probabilities, marginal inclusion probabilities (PIPs) and BMA predictions
against the exact posterior, with CPU time.  Not part of the package build
(`tools/` is in `.Rbuildignore`).

## Tier 1: p <= 20, exact posterior by enumeration

```sh
Rscript tools/benchmarks/run.R --lib=<library with BAS> --out=bench1 --reps=10 --cores=2
Rscript tools/benchmarks/summarize.R --out=bench1
quarto render tools/benchmarks/report.qmd -P out:../../bench1   # or knit it
```

`--cases=` and `--methods=` (comma separated) run a subset.  Each run is
cached in `<out>/tasks`, and the exact posteriors in `<out>/truth`, so an
interrupted run resumes where it stopped.  The full tier 1 (11 cases, 8
samplers, 3 budgets, 10 replicates: 2640 runs) takes about 2 hours on 2
cores, most of it ASI with the JZS prior (each iteration evaluates the
marginal likelihoods of the p neighbouring models for the Rao-Blackwellized
conditionals, by numerical integration for JZS).

* `cases.R`: the data sets and simulated designs.
* `run.R`: the samplers, the estimators that apply to each, and the
  metrics; writes `results.csv` (one row per case, sampler, estimator,
  budget and replicate).
* `summarize.R`: `summary.csv` (means over replicates), `best.csv`,
  `breakdowns.csv` (runs with total variation > 0.5, |log C error| > 1,
  |missing-mass bias| > 0.2 or a PIP off by more than 0.3) and plots of the
  errors against the number of distinct models and against CPU time.
* `report.qmd`: the report.
* `mcmcbas-length.R`: the experiment on the length of the MCMC stage of
  MCMC+BAS with BFPS (behind the recommendation in `?bas.lm`).

## Data

* `data/BostonHousing.rda`, `data/Ozone.rda` from mlbench; `data/diabetes.RData`
  from lars (from the CRAN mirror on GitHub, github.com/cran).
* `data/tecator_short.txt` from the Matlab code of Griffin, Łatuszyński and
  Steel (2021), Version3.0.zip at github.com/jimegriffin/website.
* bodyfat and protein from the package's `data/`, UScrime from MASS.

## Budgets

The budgets are 1/128, 1/32 and 1/8 of the 2^p models (M models, at least
16): BAS and MCMC+BAS sample M models; MCMC runs 2M iterations after a
burnin of M/4; AMCMC and ASI 2M after M/2 (ASI: totals over its 5 chains);
the MCMC stage of MCMC+BAS is max(2M, 2p^2) (MCMC+BAS-dep-short: M/2, the
previous setting).

## Metrics

| metric | |
|---|---|
| `pip_rmse`, `pip_max` | errors in the PIPs (not the intercept) |
| `tv` | total variation distance of the model probabilities (models not sampled: 0) |
| `l1_sampled` | sum of the absolute errors of the probabilities of the sampled models |
| `missing_est`, `missing_true` | the probability of the models not sampled |
| `logC_err` | error in log C, C the sum over models of p(Y \| M) p(M) |
| `fit_rmse` | BMA fitted values, RMSE / sd(y) |
| `cpu`, `n_models` | elapsed seconds of `bas.lm()`; distinct models |

## To come

* Tier 2 (p of about 40 to 100: FLS, diabetes with interactions, ozone with
  interactions, tecator): long-run reference posteriors, between-run variance.
* Tier 3 (p >= 1000): simulated designs with known truth, between-run
  variance, held-out prediction, time and memory scaling.
