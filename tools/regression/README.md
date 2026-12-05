# Regression checks against a reference version of BAS

These scripts check that changes to BAS do not change its results, except
where intended, by running the same fits with a reference version (by
default the release on CRAN) and with the development version, and
comparing them model by model.  They are kept out of the package build
(`.Rbuildignore`) and are run by `.github/workflows/regression.yaml` on
pushes and pull requests to `main` and `devel`.

## Running

From the top of the repository:

```sh
Rscript tools/regression/regression.R                        # against CRAN
Rscript tools/regression/regression.R --ref=git:v2.1.0       # a tag
Rscript tools/regression/regression.R --ref=git:origin/devel # the last commit
Rscript tools/regression/regression.R --ref=lib:~/R/BAS-old  # an installed copy
Rscript tools/regression/regression.R glm_rac_bic lm_jzs     # some cases
```

The new version is the working copy (including uncommitted changes) unless
`--new=` is given.  Each version is installed in its own library in the
`--out` directory (a temporary directory by default) and run in its own R
process.  Comparing with the last commit (`--ref=git:origin/devel`) is a
quick check of a patch that should not change results: everything should be
`identical`.

## Files

* `cases.R`: the fits, with their type and tolerance.  `exact` cases
  (enumeration) must find the same models; `sampled` cases (BAS sampling and
  MCMC) are compared on the models both versions found, as a tiny change in
  a marginal likelihood can change an MCMC decision.  Tolerances are relative
  (scaled by `max(1, |reference|)`): `1e-10` for linear models, `1e-6` for
  GLMs (the IRLS convergence tolerance).
* `run_cases.R`: runs the cases with the BAS in one library and saves the
  summaries: per model (keyed by its variables) `logmarg`, `postprobs`,
  `priorprobs`, `shrinkage`, `freq`, `mle`, `mle.se`; and overall `probne0`,
  `coef()` and the BMA fitted values, with the time taken.
* `compare.R`: compares two sets of results, prints one line per case (its
  largest difference, the models found by only one version, and the times),
  and writes the full report with `report.csv`.  Exits with status 1 for
  unexpected changes.
* `known-changes.R`: intended changes since the reference version, each
  with the cases and components it affects, the largest difference it
  explains and the reason (GitHub issue).  Remove an entry once the
  reference version includes the change; add one, with a reason, when a
  change is intended.
* `data/`: the data sets from the BACE replication (Porwal and Raftery;
  JSS v117i04): `FLS.csv` (Fernandez, Ley and Steel growth regressions,
  n = 72, p = 41), `rac3d.csv` (doctor visits, n = 5190, p = 12) and
  `hsbdemo.csv` (n = 200).  In `hsbdemo`, `honors` is 1 exactly when
  `write >= 60`, so logistic regressions of `honors` that include `write`
  have no MLE (complete separation).

## Status against BAS 2.1.0

All linear model cases with priors that have not changed are identical.
The known differences are the standard errors from IRLS (now at the final
weights, about 1e-4), the CCH and tCCH priors in `bas.glm()` (#116, up to
0.006 in the shrinkage), hyper-g-n (#115, 0.07 in the log marginal
likelihoods) and JZS (#114, 5e-5 in the shrinkage).  The Poisson
regressions of `rac3d` take about half as long as in 2.1.0 (enumeration)
and a tenth as long (MCMC).
