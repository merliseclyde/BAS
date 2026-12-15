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
samplers, 3 budgets, 10 replicates: 2640 runs) takes about 1 to 2 hours on 2
cores.

## Tier 2: p from 41 to 103, against a reference from long runs

```sh
Rscript tools/benchmarks/run.R --tier=2 --lib=<library with BAS> --out=bench2 --reps=5 --cores=2
Rscript tools/benchmarks/summarize.R --out=bench2
```

FLS (41), diabetes with squares and interactions (64), ozone with squares
and interactions (54), the 100 absorbances of tecator, two simulations
with p = 100, and the three real-data cases of Griffin et al. (2021), built
as in Schafer and Chopin (2013, Sec. 6): Boston housing, log(medv) on 13
variables, their interactions and squares (103); concrete strength
(`data/concrete.csv`, UCI, Yeh 1998), 8 components and the logs of 5, with
their interactions (91; GLS report 79); and protein activity (Clyde and
Parmigiani, 1998), 8 variables, their interactions and orthogonal
quadratics (`poly(x, 2)`) in the four with 3 or more levels (88).  The reference (`<out>/truth/<case>.rds`) averages the PIPs
and BMA fitted values (frequency weighted) of four MCMC runs of
`--ref.iterations` (default 2e6) iterations each; `pips` holds the four
runs, whose spread shows how well the reference is determined (on
tecator100 a mean of 0.013 per PIP, at most 0.07; elsewhere at most 0.02).  Only the errors of the PIPs and fitted values
are computed (`tv`, the missing mass and log C have no reference;
`logC_est` and `missing_est` are kept).  The budgets are 2^12, 2^14 and 2^16
models.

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
* `data/datafls.rda` from BMS (github.com/cran/BMS).
* `data/tecator_short.txt` from the Matlab code of Griffin, Łatuszyński and
  Steel (2021), Version3.0.zip at github.com/jimegriffin/website.
* bodyfat and protein from the package's `data/`, UScrime from MASS.

## Budgets

The budgets are 1/128, 1/32 and 1/8 of the 2^p models in tier 1 (at
least 16), and 2^12, 2^14 and 2^16 in tier 2 (M models).  BAS and MCMC+BAS
sample M models; MCMC runs 2M iterations after a burnin of M/4; AMCMC
trains its proposal for M/4 iterations after a burnin of M/4 and runs 2M;
the MCMC stage of MCMC+BAS has a burnin of M/4 and M training iterations
(MCMC+BAS-dep-2M: 2M); ASI runs 2M iterations after a burnin of M/2 (totals
over its 25 chains, the settings of Griffin et al.; ASI-init starts them
all at the null model).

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
