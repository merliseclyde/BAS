# BAS — notes for Claude Code

BAS (Bayesian Adaptive Sampling) is an R package for Bayesian model
averaging and variable selection in linear and generalized linear models.
Repository: github.com/merliseclyde/BAS.  R front end, with the samplers,
marginal likelihoods and estimators in C (and Fortran: `src/dch1up.f`, keep
it).  BAS is used by JASP, so changes to defaults and outputs matter
downstream.

## Conventions

- **Base R** in package code; no tidyverse.  Speed and memory matter: the
  sampler and estimator code goes in **C**, not R.  An R version of an
  estimator may exist only as a reference for tests (e.g.
  `R/FPS-estimators.R`, `.fps.estimates()`, which mirrors the C).
- **New function names use underscores** (`Gamma_EB`, `negbin_FB`), not
  dots, so they don't look like S3 methods.  The existing code is a mix;
  don't rename old functions.
- Arguments are deprecated with `lifecycle::deprecate_soft("<version>",
  "bas.lm(arg)", details = ...)` and a `deprecated()` default (see `GROW`,
  `bestmodel`).
- Documentation is roxygen in `R/*.R`; regenerate `man/` with
  `devtools::document()`.  Every user-visible change gets an entry under
  "Changes" at the top of `NEWS.md`, with the evidence for it (numbers from a
  test or benchmark).
- Aim for tests that reach every line (codecov).  Code that can't be reached
  should be removed, not left untested.
- Linear models: pivoted Cholesky (not QR) for coefficients and SEs.

## Workflow

- Work on the **`devel`** branch, or a feature branch off it.  Don't commit
  or push unless asked; describe the change and let me review the diff.
- Before calling something done: run the tests (below), and `R CMD check`
  for anything that changes arguments or documentation (codoc mismatches
  between `R/` and `man/` are the usual failure).
- After changing a header (`src/bas.h`, e.g. `struct Node`), install with
  `R CMD INSTALL --preclean`: the `.o` files are not rebuilt when only a
  header changed, and a stale layout crashes at run time.
- When adding a C entry point: declare it in `src/bas.h` if shared, and
  register it in `src/init.c` with the right **argument count**.  A wrong
  count fails only at run time.

## Tests

```sh
# all tests, including the slow ones skipped on CRAN
NOT_CRAN=true Rscript -e 'devtools::test()'
# one file
NOT_CRAN=true Rscript -e 'devtools::test(filter = "bas-FPS")'
R CMD build . && R CMD check --as-cran BAS_*.tar.gz
```

Tests compare samplers with the **exact posterior by enumeration** (UScrime,
p = 15; Hald; Pima.tr for GLMs), or two code paths with the same seed.
Some tests need glmbb and faraway (Suggests).

## Code map (C)

| Method | bas.lm | bas.glm |
|---|---|---|
| BAS (sampling without replacement) | `lm_sampleworep_grow.c` | `glm_sampleworep_grow.c` |
| MCMC | `lm_mcmc_grow.c` | `glm_mcmc_grow.c` |
| MCMC+BAS | `lm_mcmcbas.c` | `glm_mcmcbas.c` |
| AMCMC (adaptive MH, optional importance sampling) | `lm_amcmc_growable.c` | — |
| ASI (Griffin, Latuszynski and Steel, 2021) | `lm_asi.c` | — |
| deterministic | `lm_deterministic.c` | `glm_deterministic.c` |

Shared: `tree_structures.c` (the sampling tree, including the dependent
tree), `amcmc-funs.c` (`update_Cov`, `cond_prob`), `model_probabilities.c`
(log priors, `compute_modelprobs`, the HT/HH/BFPS
estimators in `compute_FPS_estimates`), `model_cache.c`.

The non-growable samplers (`GROW = FALSE`) were removed in 2.2.0; output
vectors start at `n.models`/`n.models.init` and grow by `expand`.

Things that are easy to get wrong:

- `XtX` from `PrecomputeData()` holds **only the upper triangle** (`dsyrk
  "U"`); read it through a symmetric accessor.
- Log priors: `compute_prior_probs()` returns the **log** prior.  Prior
  slots not filled are initialized to `-Inf` (probability 0, not 1).
- `SetModel_lm()` **UNPROTECTs 3** (the model, coefficient and SE vectors).
  Every path that PROTECTs those three must either call it or `UNPROTECT(3)`.
- Anything stored before the first check for growing the output vectors
  must fit in the initial size, with a slot to spare when the check comes
  after a store (ASI and PARNI: one slot per chain plus one, as each chain's
  step stores its model before the check; their cap `n.models.max` counts
  K initial models and `ceiling(iterations / K)` steps per chain).
- `postprob.method` (`R/postprob_method.R`, `.postprob.setup()`) replaces
  `estimator` and `renormalize` (deprecated): MC.freq, normalize.ML, HT, HH,
  BFPS; `bfps.model = list(variance = "Basu"|"GS", size = "q"|"pi")`
  is the super-population model of BFPS (C codes 4 + GS + 2 * pi in
  `compute_FPS_estimates()`; GS with pi is the HT form, with tau solved so
  the sizes sum to n).  `keep.first.stage`: the estimators with q never use
  the first stage (it was not drawn from q).  Dropping is done in C by
  setting the log prior of the first-stage models to -Inf (AMCMC: those
  with freq 0); R drops them with `is.finite(logprior)`.  MCMC+BAS with
  `keep.first.stage = FALSE` (`Rdrop`): the MCMC stage runs fully, then the
  BAS stage draws `n.models` (`RnStage2`) from a **new** tree, so the output
  is allocated for `n.models + burnin + train + 1` (at most 2^p).
- AMCMC and MCMC+BAS (`bas.lm` and `bas.glm`): `burnin.iterations` is a
  burnin (models kept, not counted); `train.iterations` (after the burnin,
  counted every `thin`) trains the proposal or the tree.  `MCMC.iterations`
  is not used by MCMC+BAS.  `n.Unique` is the number of models (dropped or kept) from the
  MCMC stage.
- `bas.glm` MCMC+BAS has `tree.prob`, `postprob.method = "BFPS"`, `lambda`,
  `delta` and `thin` as in `bas.lm`; keep `glm_mcmcbas.c` and
  `lm_mcmcbas.c` in step.  BFPS is refused with `Jeffreys()` (it drops the
  null model after sampling).
- `got_parents()` (heredity) returns 0 (a parent missing), 1 (a level of
  the same factor included: must include) or the variable's probability.
  Code that adds its own probabilities (`node_prob_AMC()`) must keep both
  0 and 1.
- Sampling without replacement: a node of the tree is `done` when every
  model below it has been sampled, and the branch to it then has
  probability exactly 0 (`mark_sampled_model()` after each draw,
  `mark_sampled_models()` at the end of `update_tree_range()` /
  `update_tree_AMC()`, after all models are subtracted).  The subtraction
  alone left about 1e-16 there, which renormalizing scaled up near the end
  of an enumeration, and models were sampled twice.
- q for BFPS must be the probabilities the tree actually sampled with:
  `vars[i].prob` through `got_parents()` (independent tree,
  `compute_sampleprobs_modelspace_tree()`), not `Rprobs`, the marginal
  inclusion probabilities, which can be 0 for a variable the tree samples.
  For MCMC+BAS with the dependent tree or heredity, Pq comes from the tree
  at the end of the BAS stage (`tree_marginals_unsampled()`): its nodes
  hold q restricted to the models not sampled, so Pq is exact over the
  nodes and simulated only in the branches no sampled model took (error a
  fraction of R = 1 - sum q).  This needs the tree to have been updated for
  every sampled model with the probabilities that give `sampleprobs`.

## Benchmarks: `tools/benchmarks/` (in `.Rbuildignore`)

```sh
Rscript tools/benchmarks/run.R --tier=1 --lib=<lib> --out=bench1 --reps=10 --cores=8
Rscript tools/benchmarks/run.R --tier=2 --lib=<lib> --out=bench2 --reps=5 --cores=8
Rscript tools/benchmarks/summarize.R --out=bench2
```

- Tier 1: p ≤ 20, against the exact posterior by enumeration.  Tier 2: p of
  41 to 100 (FLS, diabetes64, ozone54, tecator100, two simulations), against
  four long MCMC runs.  Tier 3 (p ≥ 1000) is to come.
- `--lib` is a library with the BAS build to test: install into a scratch
  library (`R CMD INSTALL -l <lib> .`) rather than over the user library.
- Each run is cached in `<out>/tasks/`, and the references in
  `<out>/truth/`, so an interrupted run resumes.  Delete the tasks when the
  sampler code changes.  CPU times are wall clock: don't run other heavy work
  alongside.
- `bfps-models.R`: the estimators from a sample of models (MC.freq of
  MCMC, ASI and AMCMC; normalize.ML; HT, HH; the four `bfps.model`s for
  AMCMC-IS and MCMC+BAS) against enumeration on the tier 1 cases, paired
  on the same samples; PIPs, model probabilities (TV and RMSE, 0 for the
  models not sampled), BMA fitted values, log C and the missing mass.
  Results and the derivations in `tools/notes/BFPS.tex`.
- `mcmcbas-length.R`: the experiment on the length of the MCMC stage of
  MCMC+BAS.  The report is `report.qmd` (Quarto for now; to move to .Rnw).
- Compare at equal numbers of models **and** at equal CPU time.

## Research context

AMCMC is research in progress (the NSF proposal): adaptive independence MH
with dependent Bernoulli proposals from Cholesky regressions, and
finite-population (HT, Basu, BFPS) estimators for BMA.  Focus: the Bayesian
estimators.  From the benchmarks so far: MCMC+BAS with
`tree.prob = "dependent"` and `postprob.method = "BFPS"` is the most accurate per
model and usually per CPU second; it improves with longer training (about
2 × n.models).  ASI is kept as close as possible to Griffin et al.'s Matlab
code (`ASI_sampler.m`, Version 3.0), as a comparison with their published
method; with many chains and a prior inclusion probability of 0.5 its
chains can be trapped at a bad start (`asi.control$start`).

Open threads:

- ASI as the training stage of MCMC+BAS (an option).
- A "dependent ASI": Griffin-style adaptive scaling of the dependent
  Bernoulli proposals from the start, then importance sampling.
- Rerun tier 1 with the new meaning of `burnin.iterations`; tier 3.
- `bas.glm` speed (Cholesky IRLS, warm starts, caching marginal likelihoods
  only); Firth regression for separation (issue #63).
