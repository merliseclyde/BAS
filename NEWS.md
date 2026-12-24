# BAS (development version)

## Changes

* `bas.lm(method = "AMCMC")`: `amcmc.control$local.moves = c("PARNI", "ASI")` mixes both kinds of local move, with `local` one probability for each (default 0.05 each, the same total as the single kinds; a single value is split equally).  With one kind the draws are unchanged.

  Evidence: UScrime against enumeration, 40000 iterations, 4 seeds: largest PIP error 0.0052 (0.05 each), 0.0064 (ASI 0.2, PARNI 0.1), 0.0099 (0.15 each); also with the hybrid (`test-amcmc-batch.R`).

* `bas.lm(method = "TGS", force.heredity = TRUE)`: wTGS now keeps heredity.  A flip that would break it gets probability 0 (its conditional is then 0 or 1), which keeps the kernel reversible on the models that satisfy it, and the starting models are reduced to their largest submodels that satisfy it.  Refused with factors under heredity, whose columns enter the model together and cannot be moved one at a time.

  Evidence: Hald with all two-way interactions, against enumeration (1e5 iterations, 2 chains): largest PIP error 0.0037 (g-prior) and 0.0009 (JZS); every model visited satisfies heredity (`test-bas-TGS.R`).

* `bas.lm(method = "AMCMC")`: the default `amcmc.control$delta.relative` of the full proposal is now 4 (it was 0); the hybrid's (`active`) stays 0.5.  The conditionals of the coupled proposal are bounded to [d_j, 1 - d_j], d_j = min(`delta`, 4 min(m_j, 1 - m_j)), so the bound is below `delta` only for the variables whose proposal mean is below `delta`/4.  With the constant bound (`delta = 1/(p - 1)`), each proposal flipped about one such variable at p = 500 (491 variables with PIPs near 3e-4 against `delta` = 0.002), and most of these proposals were rejected.  `delta.relative` may now be any r >= 0 (it was at most 0.5; the bound is never above `delta`).  `delta.relative = 0` gives the previous proposal.

  Evidence (efficiency against the previous default, MSE of the PIPs times CPU time, with PARNI's local moves and without; CPU per iteration unchanged): YWJ designs (`gls-pips.R` data, n = 500 and 1000, p = 500, rho 0.6, SNR 0.5 to 3, `ridge_fixed(9)` + Bernoulli(10/p), against wTGS references) 1.1 to 2.3 (pair design n = 1000, SNR 1, 20 runs: 1.10 and 1.30 at M = 2^16, 1.98 and 1.54 at 2^18; the other seven designs, 10 runs at 2^16: 1.15 to 2.28), on the variables with PIP above 0.01 and below alike.  Tier 1 (exact): `sim_null` and `tecator20` (30 runs) 0.96 to 1.14, every 90% interval covering 1; the 11 cases with 5 runs, geometric mean 1.02 and 1.10.  Tier 2 (`compare-v1` references): geometric mean over the nine designs 0.97 and 1.04 (5 runs); concrete91 and tecator100 (20 runs) 0.90 to 1.11, every interval covering 1.  r = 0.5 (the hybrid's value) gave more at p = 500 (1.3 to 2.7) but 0.30 to 0.55 on `sim_null` at the smaller budgets (30 runs) and 0.75 to 0.96 on `tecator20`; a smaller constant `delta` (5e-4, 1e-4) helped the variables with small PIPs and hurt the x2, x3 pair.

* `tr.power.prior(kappa, trunc)` is again the truncated power prior of Yang, Wainwright and Jordan (2016) on the models, P(gamma) proportional to q^(-kappa |gamma|) for |gamma| <= trunc, with q the number of variables other than the intercept and those in `include.always`.  Since the fix for issue #97 (BAS 2.0.0) it had been a prior on the model size, P(size k) proportional to (trunc + 1)^(-kappa k), spread over the choose(q, k) models of each size, which matched neither the paper nor the documentation (both a base trunc + 1 in place of q and a factor choose(q, k)).  The probabilities are normalized over the models up to size trunc.  The documentation of `tr.power.prior`, `tr.poisson` and `tr.beta.binomial` now says which are priors on the models and which on the size, and that the intercept and `include.always` are not counted.

  Evidence: with `trunc >= q` the prior probabilities and inclusion probabilities equal those of `Bernoulli(1/(1 + q^kappa))` (p = 6); with truncation and with `include.always` they equal the closed form, and sum to 1 (`test-model_probabilities.R`).  The other tests pass (4448).

* `bas.lm(method = "TGS")` (new): weighted tempered Gibbs sampling (wTGS) of Zanella and Roberts (2019, JRSSB, Section 4.3), as a gold standard for the inclusion probabilities.  At each iteration a variable is chosen with probability proportional to (c_j + k/p) / p(gamma_j | gamma_-j, Y), c_j the conditional probability that it is in the model, and flipped, and the model gets the weight 1/Z, Z the sum of these; every iteration moves.  `probne0` (and `probne0.RB`) are the weighted averages of the conditionals (Rao-Blackwellized), `probne0.MCMC` the weighted frequencies, and `freq` the weights of the models (summing to the iterations counted).  New `tgs.control`: `k` (default 5, theirs), `nchains` (run in turn and pooled; default 1), `keep.models` (FALSE stores only the initial models, for long reference runs) and `start`.  With a truncated model prior a variable is not flipped when one of its values gives a model of prior probability 0 (eta_j = 0, a function of gamma_-j, so the chain stays reversible).  Not with `force.heredity` or the ridge priors with a prior on g; an error at a singular X'X.  The conditionals are those of ASI's Rao-Blackwellization (`asi_conditionals()`, which now also returns the log odds, `asi_conditionals_lo()`).

  Evidence (UScrime, p = 15, against enumeration; 2e5 iterations): largest error of the Rao-Blackwellized PIPs 0.0023 (g-prior, uniform), 0.0034 (JZS, BB(1, 1)), 0.0056 (hyper-g, Bernoulli(0.2)), 0.0026 (ridge g = 9), 0.0016 (g-prior, `tr.power.prior(1, 6)`; no model above size 6), 0.0033 (JZS, `tr.poisson(4, 5)`); the weighted frequencies 0.0017 to 0.0089.  40 runs of 1e4 iterations: the largest |z| of the mean errors of the 15 PIPs is 1.77 (JZS, BB(1, 1)) and 1.27 (truncated Poisson), so no bias.  New `test-bas-TGS.R` (36 expectations); the ASI, PARNI and AMCMC tests pass.

* `bas.lm(method = "ASI")` and `method = "PARNI"`: fixed writes past the end of the output vectors.  (1) With `n.models.init` at most the number of chains, the chains' initial models filled every slot, and the first new model was written past the end before the check for growing the vectors.  (2) The output was capped at `burnin.iterations + MCMC.iterations + 1` models, but each of the K chains runs `ceiling(iterations / K)` steps after storing its initial model, so a run in which almost every move found a new model could store more; the cap is now `K * (ceiling(burnin / K) + ceiling(MCMC.iterations / K) + 1)`.  Both stopped with "attempt to set index 25/25" (or 31/31) in `SET_VECTOR_ELT`, after the numeric slots of that model were already written out of bounds.  The defaults (`n.models.init = 2500`, 25 chains) and runs that revisit models were not affected.  The growth options are otherwise the same as for MCMC and AMCMC (`n.models.init`, `expand`, `MCMC.cache`, `coefficients = FALSE`).

  Evidence.  p = 300 pure noise with Bernoulli(0.5), 30 iterations: the old build failed with `n.models.init = 2` and 26; the fixed build stores 65 (PARNI) and 45 (ASI) models, more than the old cap of 31.  New test in `test-bas-PARNI.R` (both samplers, both sizes, and 2^p < K + 1); the PARNI and ASI tests pass (47 and 72).

* `bas.lm(method = "AMCMC")`: the local moves now default to PARNI's move (`amcmc.control$local.moves = "PARNI"`, new) with `local = 0.1`, for the full proposal and the hybrid alike (they were ASI's moves with `local = 0.3`, 0.1 with `active`; still 0 with importance sampling).  The move is that of `method = "PARNI"` (Liang, Livingstone and Griffin, 2022; Hastings balancing, no tempering), with the means of the learned proposal as the estimates of the inclusion probabilities (in [0.001, 0.999]) and omega adapted by Robbins-Monro to an acceptance rate of 0.65; it costs a marginal likelihood for each variable of its neighbourhood.  New `amcmc.control$burnin = "PARNI"` uses the same move in the burnin; `amcmc.control$burnin.fraction` (default 1) uses the burnin kernel (add-delete-swap, ASI or PARNI) for that fraction of the burnin and the coupled proposal for the rest; and `amcmc.control$parni.size` (default `Inf`) caps the expected size of the neighbourhood, scaling its probabilities by a factor that does not depend on the model (so the move stays reversible).

  Evidence.  Against enumeration on UScrime (BB(1, 1)): with every draw of a PARNI burnin counted (2 x 10^5), PIP RMSE 0.0013 to 0.0021 over 3 seeds (the coupled proposal 0.001); with `parni.size = 1` 0.0041 to 0.005, and 0.0017 to 0.0024 with 4 times the draws (no bias); with PARNI's local moves at `local` 0.3 and 0.9 (10^5 iterations, 4 seeds) 0.0013 to 0.0035, as with ASI's at 0.3 (0.0016 to 0.003).  Tier 2 (`tools/benchmarks/run.R`, 9 cases, p 41 to 103, JZS + BB(1, 1), 5 seeds, PIP MSE against four long MCMC runs; efficiency from MSE x CPU time; geometric means over the cases at M = 2^12, 2^14, 2^16), how many times more efficient the new default is than: the old default 1.02, 1.24, 1.95; PARNI's local moves at 0.3 1.07, 0.84, 1.0; the new default with a PARNI burnin 2.18, 1.78, 1.65; `method = "MCMC"` 2.30, 2.26, 4.79; ASI 7.0, 12.2, 33.3; PARNI 7.2, 9.4, 18.1.  At 2^16 it is 33.8 times as accurate as the old default on concrete91 (PIP RMSE 0.016 to 0.037 over the seeds, against 0.069 to 0.216; PARNI 0.006 to 0.014 at 9.7 times the CPU time) and 39.7 times on tecator100 (0.010 to 0.014, against 0.018 to 0.160), at 4.8 and 2.1 times the CPU time (1.0 to 2.0 times on the other cases); it is less efficient than the old default only on FLS (0.60) and the two simulations (0.86).  With the old local moves a burnin with PARNI's or ASI's moves did not pay (10 seeds on concrete91, tecator100 and FLS; efficiency against the old default at 2^16): the whole burnin with PARNI removed the bad seeds of concrete91 and tecator100 at 2.7 to 6.6 times the CPU time (0.68); shorter PARNI burnins (1/4 or 1/2, with or without `parni.size = 5`) 0.39 to 0.64, with the bad seed of tecator100 back; ASI's burnin 0.84 to 0.89 (on 9 cases; worse on FLS at 2^12 in every seed); and the old default with 4 times the iterations 1.46.  Tests: each option against enumeration (UScrime; Hald with interactions and heredity, also with the hybrid), the defaults, and the errors.

* New `bas.lm(method = "PARNI")`, the pointwise adaptive random neighbourhood informed sampler of Liang, Livingstone and Griffin (2022, Statistics and Computing 32, 84), in C (`src/lm_parni.c`), following their R code (without tempering) with the priors, marginal likelihoods and storage of models of `bas.lm()`, and settings `parni.control` (their defaults: 25 chains, Kiefer-Wolfowitz adaptation of omega, the Hastings balancing function, kappa = 0.001).  It supports `force.heredity = TRUE` (a flip to a model that breaks heredity has probability 0).  The result has `accept`, `omega`, `n.evals` (the number of marginal likelihoods computed: an iteration costs one for each variable of its neighbourhood) and `esjd`.  As a comparison for AMCMC (CRAB) and ASI at equal priors and CPU time (`tools/benchmarks/run.R`: methods PARNI and PARNI-RB, and `--prior` for the priors of their examples).  Against enumeration: on UScrime with the ridge prior (g = 100) and Bernoulli(0.05), 40 seeds of 10^5 iterations, the largest |z| of the mean PIP errors is 1.8 over the 15 variables (no bias); its pointwise moves pass slowly between the models with Po1 and with Po2 (correlation 0.99; posterior 0.48 and 0.30), where ASI flips both at once (PIP RMSE 0.0063 against ASI's 0.0043).  With JZS (beta-binomial(1, 1) and (1, 19), 5 x 10^4 iterations) maximum PIP errors 0.011 and 0.006 (Rao-Blackwellized 0.005 and 0.004; ASI 0.018 and 0.015); with heredity (5 UScrime variables and their interactions) every model sampled satisfies it and the maximum error is 0.012.  Against their R code on Boston103 with their prior (2000 iterations of 25 chains) the PIPs agree (correlation 0.998), 40 times faster.  On Boston103 with JZS an iteration costs about 20 times one of ASI.  `asi_prior_inclusion()` and `asi_logprior()` (`src/lm_asi.c`) are shared with ASI; ASI's draws are unchanged.

* `bas.lm(method = "ASI")` supports `force.heredity = TRUE` (it was ignored with a warning).  As for AMCMC, the models that break heredity have prior probability 0, so that ASI's proposals of them (its moves flip columns independently) are rejected, and the Rao-Blackwellized conditional of a column whose flip alone breaks heredity is 0 or 1.  The chains' initial models, drawn from the prior inclusion probability, are reduced to their largest submodels that satisfy heredity (completing them with the columns they require instead took a draw with half of the columns to nearly the full model, where on `glmbb::crabs` the chains could not leave: dropping a factor's interaction needs all its columns flipped at once).  Without `force.heredity` the draws are the same as before (UScrime).  Against enumeration with `modelprior = uniform()` (20000 iterations): on Hald with all two-way interactions, over 40 seeds, mean maximum PIP error 0.016 and largest mean error 0.007 (0.037 and 0.011 without heredity); on crabs (`color * spine * width + weight`) maximum errors 0.011 to 0.064 over 6 seeds (AMCMC 0.011).

* `force.heredity = TRUE` (`bas.lm()` and `bas.glm()`): an interaction `x:z` of a variable whose main effect is `poly(x, d)` (x itself not a term) requires the degree-1 column of that polynomial, so that a response surface `y ~ poly(x, 2) + poly(z, 2) + x:z` has the squares and the product only with the linear terms; before, `make.parents.of.interactions()` stopped with "subscript out of bounds" (an interaction with a variable that is neither a term nor a polynomial now stops with a message that names it).  Test: with `poly(x1, 2) + poly(x2, 2) + g + x1:x2 + g:x1` (9 columns), BAS enumerates the 36 models that satisfy heredity (a brute-force count over the 512 subsets), and AMCMC (20000 iterations) samples only these, with PIPs within 0.002 of the enumeration.  With these formulas ozone54 and Boston103 of the benchmarks (the squares and pairwise products of the standardized variables) have the same column spaces (`heredity_cases()` in `tools/benchmarks/cases.R`, `run.R --heredity`).

* `bas.lm(method = "AMCMC")` supports `force.heredity = TRUE` (GitHub issue #20; it was ignored with a warning).  A model that breaks heredity (an interaction without its main effects, one column of a factor without the others) has prior probability 0.  The coupled proposal keeps the constraints: the columns are ordered so that a term comes after the terms it requires (the order by certainty otherwise kept; with the hybrid, within the active set and within the rest), and a term's conditional is 0 when one of them is out, and 1 when an earlier column of its factor is in, so that it draws only models that satisfy heredity (a requirement on a column later in the order, possible with the hybrid, is not used, and such models are rejected).  The local moves of ASI flip columns independently and their proposals that break heredity are rejected; the add-delete-swap moves already moved whole terms.  Without `force.heredity` the draws are the same as before (the full proposal, the hybrid and batched chains on UScrime).  The Rao-Blackwellized conditionals (`amcmc.control$RB`) of a variable whose flip alone breaks heredity are 1 (a column in the model requires it) or 0 (a column it requires is out).  Not yet with `importance.sampling = TRUE` (an error): the proposal gives the models that break heredity positive probability, which BFPS would count as unsampled mass.  Against enumeration with `modelprior = uniform()`: on Hald with all two-way interactions (113 models), 20000 iterations, every model sampled satisfies heredity and the PIPs are within 0.003 (frequencies) and 0.0044 (Rao-Blackwellized; 0.12 without the forced conditionals); on `glmbb::crabs` with `color * spine * width + weight` (factor blocks; 38 models) within 0.011.  Against rejection alone (the proposal without the constraints; 30 runs of 10000 iterations, sum of squared errors of the PIPs): on crabs 44% of the coupled proposals broke heredity and the error was 4.7e-4, against none and 4.5e-5 (5.2e-4 and 5.5e-5 with the default local moves); on Boston housing with crim, indus, tax and lstat and their interactions, 8% and no clear difference (1.0e-4 and 1.7e-4 without local moves, 2.1e-4 and 1.8e-4 with them); the CPU time is the same.  On an exact miniature of Boston housing (four predictors with their interactions and squares, 1337 of 16384 models satisfy heredity; `tools/benchmarks/exact-kernel-heredity.R`) the sum of the asymptotic variances of the PIPs is 10.2 for the idealized ASI and 0.54 for the idealized coupled proposal (0.64 without the constraint in its q), against 14.8 and 7.3 with the same terms and no constraint.  On the tier 2 designs with heredity (`run.R --heredity`; 10 runs, 2M iterations, PIP MSE against four MCMC runs of 10^7), at M = 2^16 AMCMC against ASI (with heredity, entry above): Boston103 7.7 times as accurate and 14 times as efficient at equal CPU time (without heredity 0.4 and 0.6), ozone54 10.0 and 36 (without, 3.1 and 4.5); against MCMC 6.9 and 4.9 on Boston103 and 1.6 and 1.3 on ozone54.  On protein88 without the squares (84 columns, factors buf, ra and det) ASI's maximum PIP error is 0.84 at M = 2^12 and 0.19 at 2^16 (AMCMC 0.003 and 0.0008): it adds a factor only when all its columns flip at once.  MCMC+BAS with the dependent tree is the most accurate on ozone54 (heredity leaves few models) and among the least on Boston103 (0.3 of MCMC).

* `bas.lm(method = "AMCMC", importance.sampling = TRUE)`: a draw whose prior (or proposal) probability is 0, e.g. a model above the truncation of `tr.beta.binomial()`, was counted for the model the chain was at; it now counts only in the number of draws.  On UScrime (8 variables, `tr.beta.binomial(1, 1, 3)`, 30 runs of 5000 draws) the bias of the Hansen-Hurwitz estimate of log C was 0.25 and is now 0.002; the PIPs were nearly unbiased before (the extra counts fell on the models in proportion to q).

* `bas.lm()` for large p: with `method = "MCMC"`, `"ASI"` or `"AMCMC"`, X'X is kept lazily (the entries of a model's variables as dot products, O(n) each; the columns X'x_j only for the variables of the models whose conditionals ASI and the Rao-Blackwellized burnin compute) when the two dense p x p matrices would take more than `getOption("BAS.xtx.mb", 512)` MB (p of about 5600).  The results are identical (tests, all samplers and priors on UScrime with `options(BAS.xtx.mb = 0)`).  `prior = "ZS-full"` is then refused when n > p.  On the simulation of Yang, Wainwright and Jordan with n = 1000 and p = 20000, 8192 iterations take 1.4 s (ADS) and 22.5 s (ASI) with a peak of 1.9 GB (the copies of X in R); before, X'X alone needed 6.4 GB.  For large p use `y ~ X` with X a matrix column of `data`: `y ~ .` makes R's `terms()` build a (p + 1) x p matrix (1.6 GB at p = 20000, and a protection stack overflow).
* ASI (and AMCMC's Rao-Blackwellized conditionals): the model cache looked up and stored the p neighbours of each new model with a key built for each, O(p^2) per model; with a Zobrist hash the neighbours are found in O(1) each, with the same results.  With ASI at n = 1000, p = 2000 this, with the next change, took a run of 9216 iterations from over 10 minutes to 2.4 s.
* ASI with the truncated model priors (`tr.poisson`, `tr.beta.binomial`, `tr.power.prior`): the chains start from models drawn with, and the scale of the proposal is set from, the prior mean model size (it was 1/2 of the variables, so that with p = 20000 the chains started with models of 10000 variables).  The initial scale is also kept inside (a, 1 - a), where its logit is finite: a scale of exactly 1 gave an infinite logit and a chain that did not move (also in AMCMC's ASI burnin).

* `bas.lm(method = "AMCMC")`: `amcmc.control$local` (the probability of a local move in place of the coupled proposal after the burnin) now defaults to `NULL`: 0.3 for the full proposal, 0.1 with `active` (the hybrid), and 0 (as before) with importance sampling.  New `amcmc.control$local.moves`: `"ASI"` (the default), ASI's proposal from the means of the learned proposal (each indicator flipped independently, more often the more uncertain its mean), with its own scale zeta adapted to an acceptance rate of 0.25 from its own acceptances (continuing from the burnin's with `burnin = "ASI"`), or `"add-delete-swap"`, the local moves before (the moves of `method = "MCMC"`).  A proposal that keeps learning from its own draws favours the regions it has visited (the bias under continual adaptation in the entry below); moves that do not depend on it correct this.

  Evidence (Accelerate BLAS, single-threaded; PIP MSE against long references, 10 runs, 2M counted iterations; efficiency = ASI's MSE x CPU time over the method's; geometric means).  Five p ~ 100 combinations, M = 2^16: `ridge_fixed(100)` + Bernoulli(0.05) (the priors of Garcia-Donato, Leon and Salmeron) on Boston103 and tecator100, and `ridge_hyper_g(3)` + BB(1, (p - 5)/5) on Boston103, concrete91 and tecator100.  Tier 1: the 11 cases with p <= 20 against enumeration, budgets 1 to 3, 10 runs.

  | full CABS | five combinations: efficiency vs ASI | accuracy vs ASI | tier 1: accuracy vs `local = 0` (budgets 1, 2, 3) | tier 1: efficiency vs ASI |
  |---|---|---|---|---|
  | `local = 0` (old default) | 1.10 | 1.72 | 1, 1, 1 | 5.7, 17.6, 47.8 |
  | add-delete-swap 0.1 | 1.42 | | 0.99, 1.13, 1.00 | 5.5, 19.2, 43.1 |
  | add-delete-swap 0.3 | 1.70 | 2.51 | 0.87, 0.89, 0.81 | 4.8, 15.0, 36.4 |
  | add-delete-swap 0.5 | 1.87 | 2.65 | 0.74, 0.64, 0.70 | |
  | ASI 0.3 (new default) | 1.83 | 2.80 | 0.98, 1.00, 0.92 | 4.9, 17.4, 42.8 |
  | ASI 0.5 | 1.93 | 2.90 | | |

  With the new default, against `local = 0`: GLS Boston103 5.17 (3.06), GLS tecator100 0.34 (0.15), hyper-g Boston103 9.53 (8.99), concrete91 1.39 (0.70), tecator100 0.88 (0.58); the bias share of the MSE on GLS tecator100 falls from 0.32 to 0.03.  On tier 1, `tecator20`, the one collinear case, gains 1.5 to 2.3 times.  For the hybrid (16 YWJ cases, n = 500 and 1000, p = 500, rho 0.6 and 0.9, SNR 0.5 to 3; efficiency vs ASI at M = 2^14 and 2^16), local moves did not help consistently: 1.19 and 1.11 with 0; ASI's moves 0.77 and 1.22 with 0.1, 0.74 and 0.97 with 0.3; add-delete-swap 0.52 and 0.90 with 0.3 (an add-delete-swap move picks one of 500 variables, of which 2 to 10 matter); the cases with SNR 0.5 and rho 0.9 vary most from run to run under every setting.  What matters is the spread of the posterior, not the hybrid: the YWJ posteriors are sparse (a median of 5 variables with 0.01 < PIP < 0.99) with little bias (a median bias share of the hybrid's MSE of 0.12), while with `active = 25` on the five p ~ 100 combinations the bias share without local moves is 0.39 to 0.81 on the hyper-g cases, and local moves help as for the full proposal (efficiency vs ASI, geometric mean): 0.95 with 0, 1.21 with ASI's moves at 0.1, 1.43 at 0.3, 1.46 with add-delete-swap at 0.3 (concrete91 0.34, 0.58, 0.92, 1.05).  Hence 0.1 for the hybrid, about neutral on the sparse posteriors and 27% better on the collinear ones.  At p ~ 100 the full proposal (1.82) beats the hybrid with any `local`.  With importance sampling, local moves act in the training only: on UScrime with `defensive = 1, defensive.delta = 0` (6 seeds, add-delete-swap) the PIP RMSE was 0.004 to 0.054 (median 0.019) with 0.3, against 0.004 to 0.034 (median 0.0085) with 0.  Tests: the defaults (0.3, 0.1 with `active`, 0 with importance sampling), and each kind of local move with the full proposal and the hybrid against enumeration (UScrime).

* `bas.lm(method = "AMCMC")`: new `amcmc.control$adapt`, `"always"` (the default, unchanged) or `"train"`: the proposal is fixed after the burnin and training iterations, and the rest of the run is Metropolis-Hastings with a fixed (coupled) kernel.  On tecator100 and concrete91 (p = 100 and 91, `ridge_hyper_g(3)` + BB(1, (p - 5)/5), 2^17 iterations, 8 runs) the PIPs of the always-adapting sampler are biased: the runs agree with each other but not with the reference (16 and 32 chains of 10^7 iterations of add-delete-swap MCMC and ASI, which agree with each other), bias^2 3.3e-4 and 6.0e-4 of PIP MSEs 4.3e-4 and 1.8e-3, the same pattern at M = 2^14 to 2^18, with one chain or two, with `batch = 1` and with `forget`, and smaller with `batch.growth = 1/8` (1.8e-4).  With `adapt = "train"` the bias is gone (bias^2 -9e-6 and 3e-7 with training 4M) but each run's proposal is learned from its own short training, and the variance between runs is larger: MSE 1.8e-3 and 3.9e-3 with training M/4, 2.8e-4 and 2.4e-3 with training M.  On 18 of the tecator variables (|r| 0.996, enumerated exactly) the always-adapting sampler is unbiased.  Over five combinations of case and prior (Boston103 and tecator100 with GLS's `ridge_fixed(100)` + Bernoulli(0.05); Boston103, concrete91 and tecator100 with `ridge_hyper_g(3)` + BB(1, (p - 5)/5); 2^17 iterations, 10 runs, Accelerate BLAS) no schedule beats the default: efficiency against ASI (geometric mean) 1.09 always adapting, 0.95 and 0.68 with `batch.growth` 1/8 and 1/4, 0.51 and 0.27 with `adapt = "train"` after training M and 2M; hence the default `"always"`.

* `bas.lm(method = "AMCMC")`: new `amcmc.control$delta.relative = r`.  With r > 0 the conditional inclusion probabilities of the coupled proposal are bounded to [d_j, 1 - d_j], d_j = min(`delta`, r min(m_j, 1 - m_j)), m_j the proposal's mean of variable j, rather than to [`delta`, 1 - `delta`]: with the constant bound every variable that is almost always in (or out of) the model is flipped with probability `delta` in every proposal, about n `delta` spurious flips (one for p = 500), most of them rejected.  The default is 0.5 with `active` (the hybrid) and 0 otherwise (unchanged).  The hybrid's default prior on the covariance of the indicators is now worth 64 times the size of the active set (the ridge 16 min(`active`, n)) rather than 64 n: it shrinks the regressions of at most `active` dependent variables, and with n = 500 and `active = 100` the old weight, 32 000 observations, kept the proposal close to independence for most of a run.  Without `active` nothing changes (the same draws as before in 11 configurations).

  Evidence (`tools/benchmarks/gls-pips.R`, YWJ n = 1000, p = 500, rho 0.6 and 0.9, SNR 1 and 2, `ridge_fixed(9)` + Bernoulli(10/p), 10 runs against long references; PIP MSE and CPU time relative to ASI, geometric means over the four cases; `-r`: `delta.relative = 0.5`; `-n8p`: a prior weight of 8p = 4000, close to the new 64 `active` = 6400):

  | hybrid (`active = 100`) | M = 2^14: accuracy | efficiency | M = 2^16: accuracy | efficiency |
  |---|---|---|---|---|
  | old defaults | 1.11 | 0.85 | 1.30 | 1.01 |
  | `delta.relative = 0.5` | 1.80 | 1.39 | 2.45 | 1.89 |
  | weight 8p | 1.44 | 1.11 | 2.22 | 1.73 |
  | both | 2.62 | 2.03 | 3.40 | 2.65 |

  Both at least 0.8 times ASI's efficiency in every case (up to 11 times; 4.4 to 5 on rho 0.9, SNR 1, where the full CABS is trapped).  With the new defaults on all 16 YWJ p = 500 cases (n = 500 and 1000, rho 0.6 and 0.9, SNR 0.5, 1, 2, 3; 10 runs): efficiency against ASI 1.29 (M = 2^14) and 1.14 (2^16) (geometric means), 1.1 to 11 where the predictors are dependent (rho 0.9, SNR >= 1), 0.6 to 1.0 on the rho 0.6 cases, and 0.04 and 0.11 on rho 0.9, SNR 0.5 at 2^16 (0.7 to 2.3 at 2^14); the prior weight 4000 instead of 6400 gives 1.32 and 1.09.  Without the hybrid at p = 500 the relative bound improves the accuracy per model 2 times, but the full CABS costs 7 to 9 times ASI per iteration.  With p of about 100 (tecator100, Boston103, protein88, concrete91, `ridge_hyper_g(3)` + BB(1, (p - 5)/5)) the default weight 64p is right (efficiency against ASI 1.85 and 2.10 at M = 2^14 and 2^16, 1.08 and 1.11 with 8p) and the relative bound gains 5%; on tier 1 (p <= 20, exact) it is neutral on average but 3.7 times worse on `sim_null` (a flat posterior) at one budget, hence the default 0 without `active`.

  Longer runs with the new defaults (10 runs each).  All 16 YWJ p = 500 cases at M = 2^18 and 2^20: efficiency against ASI 1.66 and 1.62, accuracy 1.91 and 1.80 (up to 25 times on rho 0.6, SNR 1, n = 1000, and 77 on rho 0.9, SNR 3, n = 1000, at 2^20, where most of ASI's runs miss part of the posterior; below 1 on the four SNR 0.5 cases, 0.48 to 0.96, on rho 0.9, SNR 2, n = 1000, 0.72 and 0.30, and on rho 0.9, SNR 1, n = 500, at 2^20, 0.76).  With p about 100 (the four cases above, M = 2^14, 2^16, 2^18) the hybrid is as good as the full CABS: 1.81, 1.90, 2.69 against ASI (full CABS 1.85, 2.11, 2.53); both lose to ASI on tecator100 and concrete91 at 2^18 (0.2 to 0.5), where ASI's error falls faster than 1/M.  With p = 20 000 (YWJ n = 1000, rho 0.6 and 0.9, SNR 1 and 2, M = 2^14 and 2^16) the hybrid costs about twice ASI per iteration: efficiency 0.65 and 0.34 (1.5 on rho 0.6, SNR 1; 0.9 on rho 0.6, SNR 2, whose reference is incomplete); on rho 0.9, SNR 1 its median run is 13 times more accurate than ASI's, but two of ten runs have 70 times ASI's mean error (0.03 at 2^16), the same failure as on rho 0.9, SNR 0.5 at p = 500.

* `bas.lm(method = "AMCMC")` with batched adaptation is faster: the buffer keeps the raw moments of the models visited (the counts of x x^T and x, O(k^2) for a model of k variables) rather than the centred vectors, whose sum of squares (`dsyrk`, O(n^2) per iteration) took about a third of the time at p = 500.  The sums of squares at a flush follow from the counts and the means at the start and end of the buffer (or the proposal mean, with `center`), so the models visited are the same as before (identical PIPs on UScrime, Hald and a simulation with p = 120, with and without `center`, `forget`, one chain, the ASI burnin, `batch = 64` and importance sampling).  CPU time with n = 1000, 2^16 iterations: 0.68 to 0.58 s at p = 100, 10.2 to 7.2 s at p = 500.

* `bas.lm(method = "AMCMC")`: the proposal is faster.  The dot products of its forward substitution (n^2/2 multiply-adds per proposal) use 2-wide vectors with eight partial sums (GCC and Clang vector extensions; four scalar partial sums otherwise), and are computed in blocks of 32 variables, the part on the earlier blocks four columns at a time; the clamps of the conditionals and the coupling probabilities are inline rather than calls to `fmin2()`/`fmax2()`; log q of the current model is computed as the proposal computes it, from products over blocks of 16.  The models visited are the same (identical PIPs in the 11 configurations of the entry above).  CPU time with n = 1000, 2^16 iterations, before the changes of this version to now (with the buffer of raw moments), and with `batch.growth = 1/8`: 0.70 to 0.53 s at p = 100; 10.2 to 5.4 and 3.6 s at p = 500; 47.9 to 25.5 and 15.5 s at p = 1000.  At p = 500 with `batch.growth = 1/8` the products of the proposal are about half of the time, near the rate at which R (1 MB) can be read from the cache.

* `bas.lm(method = "AMCMC")`: new `amcmc.control$batch.growth = b` (default 0, unchanged).  The buffer is still flushed and the proposal mean updated every `batch` iterations, but the Cholesky factor is computed again (O(n^3)) only every max(`batch`, b t) iterations at iteration t (and at the powers of 2), so that its cost per iteration vanishes as the adaptation settles.  Not with `active`.

  Evidence, paired seeds, PIP MSE against long references (10 runs; `tools/benchmarks/gls-pips.R --methods=CABS,CABS-G`), b = 1/8:

  | case, prior | M | CPU ratio | MSE ratio (old/new) | efficiency |
  |---|---|---|---|---|
  | YWJ n = 1000, p = 500 (rho 0.6, 0.9; SNR 1, 2), `ridge_fixed(9)` + Bernoulli(10/p) | 2^14, 2^16 | 1.28 to 1.48 | 0.82 to 2.9 | 1.06 to 3.75 (median 1.4) |
  | tecator100, Boston103, protein88, concrete91, `ridge_hyper_g(3)` + BB(1, (p - 5)/5) | 2^14, 2^16 | 1.00 to 1.05 | 0.45 to 1.16 | 0.46 to 1.18 |

  With p of about 100 and the hyper-g ridge the fits of the models dominate the time, and on Boston103 and concrete91, where the proposal is still learning late in the run, the older factor visits fewer models (a third to two thirds as many) and is less accurate; hence the default 0.  On the 11 tier 1 cases (p <= 20, against enumeration, 10 runs at M = 2^12 and 2^15) b = 1/8 is neutral (geometric mean MSE ratio 0.99, 11 better and 11 worse), b = 1/2 loses about 8%.  Refactoring rarely without moving the mean at every flush lost about 9% on tier 1 at b = 1/8.

* `bas.lm(method = "AMCMC")`: a hybrid proposal for large p, `amcmc.control$active = k`.  The burnin uses an independent proposal; at its end an active set of at most k variables (proposal mean at least `active.tol`, default 0.01) is fixed and put first in the order, and the covariance is learned on it only; the other variables keep independent conditionals (as ASI), so an iteration costs O(k^2 + p) rather than O(p^2).  `active.update = TRUE` chooses it again at each power of 2.  The active set is returned as `amcmc.active`, the burnin means as `amcmc.active.mean`.  With `active`, the defaults are `burnin = "ASI"` and `q0 = 10/p` for every chain: on the simulation with rho = 0.9 the coupled burnin from `initprobs` put both chains for the whole burnin in a mode of about 17 correlated variables (posterior size 1.8), PIP RMSE 0.0080; with the ASI burnin and sparse start 0.0012 (0.0007 updating A), as ASI.  The ASI burnin (`burnin = "ASI"`) now costs O(p) rather than O(p^2) per iteration, with the same draws.  The hybrid keeps no p x p matrices (the sums of squares of A, k x k, the diagonal for all variables and the first k columns of the factor: O(kp) memory), and the floor on the means of the proposal is min(0.001, 0.1/p) (unchanged for p <= 100; with 0.001 a proposal at p = 20000 added about 20 variables and was rejected).  At n = 1000, p = 20000 (with the lazy X'X) the hybrid ran 8192 iterations in 16.7 s with 2.2 GB, its PIPs close to ASI's (22.5 s); at p = 500 the hybrid now costs 0.42 s against ASI's 0.33 s (0.8 s with the p x p matrices), with the same errors.  On the simulation of Yang, Wainwright and Jordan (n = p = 500, rho = 0.6, SNR 1, 4 runs, M = 2^14) the PIP RMSE is that of full CABS (0.0006) at 0.75 s against 6.7 s (ADS 0.0085 at 0.23 s, ASI 0.0007 at 0.44 s); at rho = 0.9 it is 0.0080 (full CABS 0.0059, ASI 0.0012).  Exact on UScrime against enumeration (tests).

* `bas.lm(method = "AMCMC")`: the default `delta` is now `min(0.025, 1/p)` (unchanged for p <= 40).  It bounds the conditional inclusion probabilities of the proposal in [delta, 1 - delta], and with 0.025 the coupled proposal adds about 0.025 p variables that are not in the posterior to every proposal, so that for large p almost every proposal is rejected.  On the simulation of Yang, Wainwright and Jordan (2016; n = p = 500, rho = 0.6, SNR 1, `ridge_fixed(9, scaled.X = FALSE)` and `Bernoulli(10/p)`, M = 2^14, 4 runs) the PIP RMSE against a reference of 4 x 10^6 iterations is 0.042 with 0.025 (106 distinct models, mean size 6.4 against 4.1), 0.0016 with 0.01, and 0.0006 with 1/p (2363 models), at the same CPU time.  On tecator100 and FLS (p = 100) the error did not change beyond the noise of 4 runs.

* `bas.lm(method = "AMCMC")` is faster: new `amcmc.control$batch`, the number of iterations between updates of the learned covariance of the proposal and its Cholesky factor.  The models visited are buffered and added at once, and the factor is computed again.  Between updates the proposal is fixed, so the conditional probabilities of the current model are kept, and those of an accepted model are the ones the proposal has just computed.  This leaves one O(n^2) pass per iteration, where there were about five (two for the conditionals, one for log q of the counted model, and the rank-one updates of the sums of squares and the factor).  Each proposal (each chain's in the burnin, then the shared one) is still updated at every iteration for its first `batch` iterations: with its mean fixed from the start, the antithetic proposal from the initial model can be the same rejected model over and over.  The default is `max(32, n)`, n the number of variables sampled; `batch = 1` reproduces the earlier results exactly.

  Evidence (`tools/benchmarks/cabs-burnin.R`, M = 2^16, 10 runs each, two chains, against long references): CPU time and PIP RMSE with `batch = 1` and with `batch = 128` (about n for p = 100), and the efficiency (MSE x time) of `batch = 128` relative to `batch = 1`:

  | case, prior | CPU (s) | PIP RMSE | efficiency |
  |---|---|---|---|
  | tecator100, `ridge_fixed(100, scaled.X = FALSE)` + BB(1, 19) | 5.38 to 3.18 | 0.0016 to 0.0017 | 1.5 |
  | tecator100, ZS + beta-binomial(1, 1) | 3.44 to 1.81 | 0.099 to 0.113 | 1.5 |
  | sim_indep100, ZS + BB(1, 1) | 3.18 to 1.76 | 0.0011 to 0.0011 | 1.7 |
  | FLS, ZS + BB(1, 1) | 2.10 to 1.71 | 0.0092 to 0.0082 | 1.5 |
  | Boston103, `ridge_hyper_g(3)` + BB(1, 19.6) | 30.0 to 27.3 | 0.0079 to 0.0055 | 2.3 |
  | concrete91, `ridge_hyper_g(3)` + Bernoulli(0.05) | 15.3 to 14.2 | 0.156 to 0.174 | 0.86 |

  The error per iteration is unchanged within the noise of 10 runs (concrete91 has not converged at this budget); the gain is the time, largest where the marginal likelihood is cheap (tecator100 with the ridge prior and M = 2^18: 18.1 s with `batch = 1`, 11.1 s with 128).  The geometric mean of the efficiencies is 1.4 with `batch = 32` and 1.5 with 128; with 512 the proposal lags and the error on tecator100 with the ridge prior grows (0.0019).  Against the exact posterior of UScrime (p = 15, 2 x 10^5 iterations, 4 seeds) the RMS error of the PIPs is 0.0012 with `batch = 1`, 0.0011 with 16 and 0.0012 with 64.  On the n = p = 40 design of `test-bas-amcmc.R` a single chain is trapped in 20 of 20 seeds with `batch = 1` and with the default, and two chains are not (0 of 20).

* `bas.lm(method = "AMCMC")` with several chains returns `amcmc.chain.diff`: how far apart the chains' proposals are at the end of the burnin (the largest and the RMS difference between the chains of the inclusion probabilities of their proposals).  `amcmc.control$chain.tol` gives a warning above a threshold (default 1: none).  In the burnin experiment (`tools/benchmarks/cabs-burnin.R`, six cases, 20 runs) the difference did not predict the error of a run: its correlation with the PIP RMSE over runs ranged from -0.9 to 0.8.  With the default coupled burnin it exceeded 0.25 in 85 to 90% of the runs of FLS and sim_indep100, whose errors were small.

* `coef()` and `predict(se.fit = TRUE)` for `bas.lm()`: the posterior standard deviations of the coefficients, and the standard errors of fitted values and predictions, under the g-priors are now exact.  They also change `confint()` and `plot()`.  Before, the scale given each model (`conditionalsd`) was the standard error of the MLE times the square root of the shrinkage.  That used the residual variance of least squares, RSS/(n - p), and for a prior on g it ignored the uncertainty in g.  `postsd` also added the squared scales as variances, which they are not for a t distribution.

  With s = g/(1 + g), S = SSY (1 - s R2) and V = (X'X)^-1 (X centred), given g the coefficients are t with n - 1 degrees of freedom and scale^2 s S V_jj/(n - 1).  The intercept has scale^2 S/(n - 1)/sum(w).

  * For a fixed g (`"g-prior"`; `"EB-local"` and `"EB-global"` with their estimate of g), `conditionalsd` is now exactly this scale.
  * For a prior on g (`"hyper-g"`, `"hyper-g-n"`, `"JZS"`), the posterior variance given the model is SSY (E[s] - R2 E[s^2]) V_jj/(n - 3) + Var(s) beta-hat_j^2.  E[s^2 | Y] comes from the integrator of `src/g_mixture.c` (new C `shrinkage_moments_vect()`), and `conditionalsd` is the scale of the t with that variance.  The deprecated Laplace approximations `"ZS-null"` and `"hyper-g-laplace"` use the variance of s under `"JZS"` and `"hyper-g"`.  `"ZS-full"` takes Var(s) = 0.
  * `postsd` now uses the variance of each t, scale^2 df/(df - 2), for every prior of `bas.lm()`, including `"BIC"` and `"AIC"`.  Their scales, the standard errors of the MLEs with n - p degrees of freedom, are unchanged.
  * Models that fit the data exactly (MSE 0) keep the old scale.
  * `bas.glm()` is unchanged.
  * `predict()` with a fixed g was already exact (`se.fit`: the t scale S (1/sum(w) + s h)/(n - 1), h = x'(X'X)^-1 x).  It is unchanged, identical to 12 digits with weights.  For a prior on g, the variance of the mean given a model is now [SSY (1 - E[s] R2)/sum(w) + SSY (E[s] - R2 E[s^2]) h]/(n - 3) + Var(s) (x'beta-hat)^2.  `se.fit` is the t scale with that variance, and `se.pred` adds E[sigma^2].  Before, s^2 was used for E[s^2], and Var(s) was left out.
  * `se.bma.fit` and `se.bma.pred` now add the variance of each model's t, scale^2 df/(df - 2), not scale^2.

  The ridge priors (below) return the same t scales: for a prior on g, the SD of the mixture times sqrt((n - 3)/(n - 1)).

  Tests (`test-coef-exact-sd.R`):
  * The g-prior scales equal the exact posterior t scale (1e-10).
  * For hyper-g and JZS, the variances of the mean and of new observations under the 7-variable model of UScrime agree with `integrate()` over g to 1e-8 (1e-12 in a direct check).  For the half-Cauchy ridge they agree to 1e-13.  With orthogonal predictors, `se.bma.fit` and `se.bma.pred` of the ridge priors equal those of the g-priors to 1e-12.
  * The conditional variances of hyper-g, hyper-g-n and JZS for the 7-variable model of UScrime agree with `integrate()` over g to 1e-8 (1e-12 in a direct check).
  * With orthogonal predictors, `postsd` of `ridge_fixed(g)` and `ridge_hyper_g(a)` equal those of `"g-prior"` (n g) and `"hyper-g-n"` (a) to 1e-9.  The ridge code reaches them by another route.  Before this change they differed by 0.005 to 0.027.

  New `postsd` over old, median (range) over the coefficients, uniform model prior:

  | prior | UScrime, n = 47, p = 15 | Hald, n = 13 |
  |---|---|---|
  | `"g-prior"` | 0.99 (0.97 to 0.99), g = n | 1.18 (1.16 to 1.94) |
  | `"hyper-g"` | 1.02 (1.01 to 1.04) | 1.05 (1.02 to 1.20) |
  | `"JZS"` | 1.00 (1.00 to 1.01) | 1.04 (1.02 to 1.19) |
  | `"EB-local"` | 1.01 (1.01 to 1.02) | 1.02 (1.01 to 1.10) |
  | `"BIC"` | 1.01 (1.01 to 1.03) | 1.07 (1.05 to 1.13) |

* New ridge priors in `bas.lm()`: `prior = ridge_fixed(g, scaled.X = TRUE)`, `prior = ridge_half_cauchy(scale, scaled.X = TRUE)` and `prior = ridge_hyper_g(a, scaled.X = TRUE)`, or by name, `prior = "ridge-fixed"`, `"ridge-half-cauchy"` or `"ridge-hyper-g"` with `alpha` the g, the scale or a (defaults 1, 1 and 3, with `scaled.X = TRUE`).  `ridge_hyper_g(a)` puts the hyper-g prior on g, p(g) = ((a - 2)/2)(1 + g)^(-a/2), a > 2.  The coefficients of the predictors in a model are independent N(0, sigma^2 g) a priori, with a flat prior on the intercept and p(sigma^2) proportional to 1/sigma^2.  This is the prior of Schäfer and Chopin (2013) and of Griffin, Łatuszyński and Steel (2021): g = 100 on the centred but unscaled predictors (`ridge_fixed(100, scaled.X = FALSE)`); the published version of the latter puts a half-Cauchy prior on g, but the update of g in their Matlab code (Version 3.0, `ASI_sampler.m` and the other samplers) uses p(g) = (1 + g)^(-2), which is `ridge_hyper_g(4)`.  Both priors have a finite density at g = 0.  With `scaled.X = TRUE` the centred predictors are divided by their weighted root mean squares before the prior is applied, so that g = 1 is a unit-information prior on each coefficient.  The coefficients and standard errors (`mle`, `mle.se`) are then the posterior means and standard deviations given each model, put back on the scale of the original predictors, and `shrinkage` is 1.  With g fixed the marginal likelihood comes from a Cholesky factor of X'X + I/g.  With `coefficients = FALSE` the samplers skip the posterior moments of the coefficients and compute only the marginal likelihood, 25% faster under `ridge_hyper_g(3)` on `tecator100` (`MCMC`, `AMCMC` and `ASI`, 2^15 iterations; the same models and marginal likelihoods).  With a prior on g it comes from an eigendecomposition of X'X, with the trapezoid rule over log(g) around the mode, at O(q) a point.  The residual sum of squares S(g) is computed as the least-squares RSS plus a positive sum, so that models that fit the data exactly (p >= n - 1) are handled: the subtraction SSY - b'(X'X + I/g)^{-1} b cancelled to rounding error for large g.  The prior makes every model estimable, including those with p > n.  Internally, one C function, `lm_fit_marginal()` (`src/lm_ridge.c`), now gives the fit and marginal likelihood of a model for every prior.  It replaces the 18 pairs of `FitModel()` and `gexpectations()` in the samplers, and the g-prior results are unchanged.  The conditionals of the Rao-Blackwellized burnin of AMCMC and of ASI use the penalised rank-one updates (X'X + I/g, and the log determinant) with the ridge priors.  With a prior on g they use g at its posterior mode in each model, as a plug-in to train the proposal, so the Rao-Blackwellized estimates (`asi.control$RB`, `amcmc.control$RB.all`) are refused.  The posterior standard deviation of a coefficient along a null direction of X'X (p > n, or collinear predictors) is that of the prior, and is `Inf` when E[g | y] is infinite: with the hyper-g prior when r + a <= 4, for X'X of rank r.  `predict(se.fit = TRUE)` gives the t scales of the mean and of a new observation from the same quadrature (C `lm_ridge_predict()`, see the entry on exact posterior standard deviations above).  Refused with the ridge priors: `update()` to another prior, and the priors in `bas.glm()`.  Tests (`test-bas-ridge.R`):
  * The marginal likelihoods, posterior means and standard deviations of single models agree with data augmentation in R (`lm.fit` on X with the rows I/sqrt(g) appended, responses 0) to 1e-10, and the half-Cauchy marginal likelihoods agree with `integrate()` over log(g) to 1e-8.
  * By enumeration on Hald (scaled, g = 2; unscaled, g = 100) every model's log marginal likelihood matches the reference, as do the coefficients of the full model on the original scale.
  * On UScrime (p = 15) MCMC, MCMC+BAS, AMCMC, ASI and deterministic give the same log marginal likelihoods as enumeration for every model they visit.
  * `coef()` with `coefficients = FALSE` (refit) equals that with them stored.
  * AMCMC's `probne0.RB` with g fixed is within 0.0015 of the exact PIPs.
  * A model with 15 predictors and n = 12 matches `integrate()`; before the fix to S(g) these models had spurious PIPs of 1.
  * The hyper-g marginal likelihoods agree with `integrate()` to 1e-8.
  * With orthogonal predictors (X'X = n I after scaling) the ridge prior with g is the g-prior with n g.  `ridge_fixed(10)` matches `prior = "g-prior", alpha = 10 n`, and `ridge_hyper_g(a)` matches `prior = "hyper-g-n", alpha = a` (a = 2.5, 3, 4), checked against BAS's own g-prior code.  The log marginal likelihoods agree to 1e-10 or better, and the PIPs and posterior means to 1e-12 or better.  The ridge posterior standard deviations are the exact t scales: 0.30104 for the full model.  The g-priors' `coef()` gives 0.32702 there, because it scales the OLS standard errors (RSS/(n - p)) by the square root of the shrinkage.
  * Two identical columns give an infinite SD for a = 3 and a finite one for a = 3.5.

  Enumerating UScrime takes 0.06 s with g fixed and 1.3 s with the half-Cauchy prior, against 0.64 s with JZS.

* `method = "AMCMC"`: several chains, `amcmc.control$chains`, **default 2** (was one chain; `chains = 1` gives the old results, seed for seed), with mixed starts, `amcmc.control$q0` (the mean of each chain's first proposal, the same for every variable, or `NA` for `initprobs`; default with several chains `c(NA, min(1/2, 10/p))`, recycled).  The chains run in turn (the iterations are totals over the chains), all from `initial_model`; in the burnin each learns its own proposal (with its own moves: `burnin` may give one for each chain), and at its end their moments are pooled, with the spread between the chains, into a proposal they share, with one table of the models.  A single chain learns from its own early states: from q0 = 1/2 it can learn models of half the variables, which fit well when n is near p, and stay among them; from a sparse q0 it can learn one of several sparse modes and stay there.  With mixed starts the pooled proposal puts mass on both, and a trapped chain moves to where the other has been.  On tier 2 of `tools/benchmarks` (six cases, p = 41 to 100; `burnin.iterations = train.iterations = M/4`, `MCMC.iterations = 2M`; M = 2^12, 2^14, 2^16; 10 seeds; against four runs of MCMC of 10^7 iterations), PIP error (RMSE, MC frequencies), mean over seeds, one chain against two: `sim_indep100` (n = p = 100) 0.123 against 0.0047 at 2^12 and 0.0035 against 0.0016 at 2^14; FLS 0.123 against 0.019, 0.049 against 0.0098 and 0.0091 against 0.0047; `tecator100` 0.049 against 0.042 at 2^16; diabetes64, ozone54 and `sim_ar09_100` within noise.  Efficiency at equal CPU time against one chain (variance times time; above 1 better), geometric mean over the budgets: two chains 15.6 (FLS), 12.8 (`sim_indep100`), 0.98 to 1.34 elsewhere (the second chain costs no time, about 15% on `sim_indep100`); four chains 15.4 and 13.9, but 0.41 on `tecator100` (each burnin is a quarter as long); two chains with the same q0 0.89 and 0.67 (no help); the add-delete-swap burnin (`burnin = "add-delete-swap"`, against one chain in its own run) 1.9 (FLS) and 20 (`sim_indep100`), but 0.32 on `tecator100` and 0.74 on diabetes64.  In the full tier 2 rerun with two chains as the default (all samplers in one session), two chains are 1.5 to 7.5 times as efficient as MCMC at equal time on five cases, by case and budget, except `sim_indep100` at M = 2^12 (0.80), and 0.36 to 0.68 on `tecator100`; one chain was 0.10 and 0.12 on FLS at the two smaller budgets and 0.002 on `sim_indep100` at the smallest.  On tier 1 (p of 20 or less, against enumeration) one chain has 1.04, 1.02 and 1.02 of the PIP error of two at the three budgets, at 0.98 to 1.01 of the time.  With 20 or fewer predictors the second chain's q0, 1/2, is the default `initprobs`, and the two chains differ only in their draws.  A new test (n = p = 40) has PIP error above 0.1 with one chain or two with the same q0, and below 0.02 with two mixed.

* `method = "AMCMC"`: the Rao-Blackwellized burnin (`amcmc.control$RB = TRUE`, the default, and `RB.all = TRUE`) put the marginal likelihoods of the neighbours of each model, computed for the conditional inclusion probabilities by rank-one updates of the inverse of X'X of the model (without pivoting), into the hash table of models visited, from which the Metropolis-Hastings ratio takes the marginal likelihood of a model proposed again.  On nearly collinear designs these differ from those of `FitModel()` (pivoted Cholesky, which defines the posterior of all the samplers): on the 100 absorbances of `tecator` (tier 2 of `tools/benchmarks`), in 26 of the 88 neighbours of the best model they disagreed on the rank, and R2 differed by up to 0.0015 at R2 = 0.98 (about 7 on the log scale), so that the chain did not target the posterior.  There the default runs stayed among models of 51 to 57 variables, whose best had a log posterior 34 or more below that of MCMC's best (12 variables), and their PIPs were off by up to 0.6; the reference runs with `RB.all = TRUE` were trapped in the same way.  The conditionals now have their own table (with the same `MCMC.cache` limit), so the ratio uses only `FitModel()`.  On `tecator100` (M = 2^14 and 2^16, `burnin.iterations = train.iterations = M/4`, `MCMC.iterations = 2M`, 8 seeds, against four runs of MCMC of 10^7 iterations) the PIP error (RMSE) is now 0.112 and 0.053, with mean model size 13.6 and 12.8, against 0.112 and 0.050 for MCMC at the same budgets.  On the eleven tier 1 cases (`tools/benchmarks/run.R --tier=1`, 10 seeds) the results are identical seed for seed except on `tecator20` (20 of the absorbances), where the PIP error at the middle budget is 0.023 against 0.025 (frequencies) and 0.024 against 0.022 (`RB.all`, `probne0.RB`); the runs take about 5% to 20% longer.  A test with 30 predictors of rank 3 up to noise of 1e-5 checks that the add-delete-swap burnin (below) visits the same models with and without `RB` (with one table, 703 models against 1356).

* New `amcmc.control$burnin` and `amcmc.control$local` for `method = "AMCMC"`.  `burnin` is the moves of the burnin iterations: `"coupled"` (the default, as before: the coupled proposal from the start), `"add-delete-swap"` (the moves of `method = "MCMC"`, with `prob.rw`) or `"ASI"` (the proposal of ASI with one chain: each indicator flipped independently, with the scale zeta adapted to an acceptance rate of 0.25 and at least one expected change, as in `src/lm_asi.c`).  The proposal learns from the models of the burnin whatever the moves (the Rao-Blackwellized mean and the sums of squares), and the training iterations and the rest of the run use the coupled proposal; with `burnin.iterations = 0` the option changes nothing.  `local` (default 0) is the probability of an add-delete-swap move in place of the coupled proposal at each iteration after the burnin (not with importance sampling).  Against the default (same budgets and references as above, 8 seeds), the add-delete-swap burnin halves the PIP error on FLS (p = 41; 0.018 against 0.049 at M = 2^14, 0.0039 against 0.0075 at 2^16; MCMC 0.031 and 0.018) but doubles it on `tecator100` (0.180 against 0.112, and 0.105 against 0.053); with `local = 0.5` as well, 0.012 and 0.0046 on FLS and 0.132 and 0.069 on `tecator100`.  The defaults are unchanged until the tier 2 benchmark is rerun.  Tests: each kind of move, and `local`, on UScrime and Hald against enumeration (`prob.rw` 1, 0.5 and 0.2; with only swaps, `prob.rw = 0`, the chain cannot change the size of the model away from the null model and full model, as with `method = "MCMC"`).

* `amcmc.control$defensive` (default 0) and `amcmc.control$defensive.delta` (default 0.1): with importance sampling after AMCMC (`importance.sampling = TRUE` or `postprob.method` "HT", "HH" or "BFPS"), a defensive mixture (Hesterberg, 1995): with probability `defensive` a model is drawn from a defensive component rather than from the learned dependent proposal.  The component is the learned proposal with its conditional probabilities kept in [`defensive.delta`, 1 - `defensive.delta`] (heavier tails, the dependence kept), or with `defensive.delta = 0` the independent Bernoulli proposal with the same means.  The sampling probabilities (`sampleprobs`) and the marginals of the proposal (`Pq`) are those of the mixture; a test checks that the frequencies of the draws match `sampleprobs`, with and without the mixture.  The default leaves importance sampling as it was, as the mixture is not a reliable fix.  The frozen proposal can nearly exclude models of some posterior probability, and a rare draw of one gives the estimates a large error (tier 1, `tools/benchmarks/bfps-models.R`, middle budget: the HT PIP error x1000 of the worst of 10 seeds is 131 on `bodyfat` and 470 on `tecator20`, against medians of about 15 and 23).  The mixture removes these (17 and 40 with `defensive = 0.1`), and over the eleven cases with `defensive = 0.1, defensive.delta = 0.2` the HT PIP error is 0.78, 0.67 and 0.85 of that without it at the three budgets (TV 0.89 to 0.94), at 1.13 to 1.15 times the CPU time; the independent component (`defensive.delta = 0`) gives 0.96, 0.82 and 1.13.  But on 200 seeds of `UScrime` and `protein` the mixture makes the tail worse: the RMSE of the HT PIPs (x1000) goes from 27.0 to 31.2 (`UScrime`) and from 17.3 to 34.0 (`protein`), with the same medians, as the rare models that dominate the error lie where the defensive component has little mass too.

* `method = "AMCMC"` in `bas.lm()` is now the coupled adaptive sampler of the AMCMC paper (`tools/papers/amcmc`, Algorithm 1), in C (`src/lm_amcmc_growable.c`, `src/amcmc-funs.c`).  The local random-walk MCMC of the first stage is gone: the sampler is adaptive from the first iteration.  Its proposal is a dependent Bernoulli distribution, the product of the conditional inclusion probability of each variable given those before it, from the ridge regressions of the indicators on those before them (the running mean and centred sums of squares of the models visited, with the inverse-Wishart prior of `lambda`).  The Cholesky factor of the sums of squares is updated by a rank-one update after every iteration (`dch1up` from qrupdate, `src/dch1up.f`, now used; it agrees with a new factorization to 5e-14 after 500 updates), and the conditionals come from it by forward substitution, without the inverse.  It starts as an independent-Bernoulli proposal (that of ASI) and learns the dependence as it runs.  The proposal is coupled with the current model, so that it is reversible with respect to q and accepted with the independence-sampler ratio: with the new `amcmc.control` (`zeta = 1`, `eps = 0.05`, `forget = FALSE`, `reorder = 0.1`, `RB = TRUE`, `RB.all = FALSE`, `center = TRUE`) each indicator changes with the largest probability that keeps its conditional distribution (the antithetic coupling, the dependent analogue of the informed proposal of Griffin et al., 2021), and with probability 0.05 a model is drawn from q independently of the current one.  With `forget = TRUE` the weight of the models visited so far is halved at iterations 16, 32, 64, ... (forgetting the start of the chain).  The variables are reordered, the most certain first, in the first tenth of the run only.  `burnin.iterations` and `train.iterations` are adaptive and not counted; `MCMC.iterations` are counted every `thin` iterations from the first after them.  With `importance.sampling = TRUE` the adaptation stops after the training, and the draws are from the frozen q.  The default `lambda` for AMCMC is now 65 n + 1 (n the number of variables sampled), a prior worth 64 n observations; it was n + 2, one observation, which lets a dependence learned from the first models reinforce itself.  `lambda` must be greater than n + 1.  `prob.rw` is no longer used by AMCMC.  The defaults are those of the R prototype (`tools/papers/amcmc/R/adaptive-sampler.R`) on ten targets with p = 8 and 12 against enumeration, where with them the PIP error was 0.96, 0.69 and 0.37 of ASI's at 2500, 10^4 and 4 x 10^4 iterations (geometric means), against 3.5, 3.8 and 1.2 with the prior worth one observation; tuning zeta to an acceptance rate of 0.234 drove it to 1 within 100 iterations on every target, and a random zeta was worse.  In the burnin the mean of the proposal averages the Rao-Blackwellized conditional probabilities of inclusion of each variable given the others in the current model, as ASI does, rather than its indicators (`amcmc.control$RB = TRUE`, the default); the marginal likelihoods of the neighbours this needs, and of the proposals rejected, are kept in the hash table of models visited that `method = "MCMC"` uses (`MCMC.cache`; it replaces the tree in AMCMC, and the results with `RB = FALSE` are identical to those with the tree).  The sums of squares are centred at the mean of the proposal (in the burnin the Rao-Blackwellized one) rather than at the running mean of the models (`center = TRUE`).  With `RB.all = TRUE` the conditional probabilities are averaged throughout the run, and their averages over the iterations counted are returned as `probne0.RB`, the Rao-Blackwellized estimates of the inclusion probabilities (as ASI's `asi.control$RB`).  On the eleven tier 1 cases (`tools/benchmarks/bfps-models.R --min-models=512`: p <= 20, 10 seeds, budgets M = 2^p/128, 2^p/32 and 2^p/8 but at least 512, with 2M counted iterations), as geometric means of the ratio to ASI at the same budget, the PIP error of AMCMC is 0.61, 0.48 and 0.37 (MCMC: 1.92, 1.64 and 1.31), at 0.16 to 0.28 of ASI's time and 1.4 to 1.5 times MCMC's; with four times the budget, less than half of ASI's time, 0.38 and 0.26.  Without the Rao-Blackwellized burnin it is 1.59, 0.91 and 0.55 at 0.7 of the time (on `bodyfat` at the middle budget, 0.213 against 0.019); before the hash table the burnin made the run up to 17 times slower (`sim_null`, 3.0 s against 0.19 s now).  With forgetting it is 0.74, 0.56 and 0.43.  Centring at the running mean instead (`center = FALSE`) gives 1.01, 1.04 and 1.05 times the error overall: centring at the mean of the proposal costs about 5% on most cases (from 0.93 to 1.16 times the error on the ten other than `tecator20`), but on `tecator20` it gives 0.45 to 0.67 times the error (0.025 against 0.046 at the middle budget).  `RB.all = TRUE` takes 1.8 to 2.2 times as long; its `probne0.RB` have 0.29, 0.22 and 0.16 of the PIP error of ASI's frequencies, and 0.56, 0.42 and 0.30 of that of ASI's `probne0.RB`, at 0.07 to 0.15 of its time; against the default with four times the budget (about the same time) they have 0.76 and 0.85 of its PIP error, but the model probabilities, from the frequencies, are worse (total variation 1.28 and 1.48).  `update_Cov()` no longer has the argument `print`.
* Sampling without replacement from a tree (`method = "BAS"`, the BAS stage of `"MCMC+BAS"`, `bas.lm()` and `bas.glm()`) could sample a model again near the end of an enumeration: the probability of a branch whose models had all been sampled was left by the subtraction at rounding level (about 1e-16) rather than 0, and renormalizing as the other branches were exhausted scaled it up, until the models left had q below that level.  With the dependent tree on `UScrime` (`n.models = 2^15`, every model), 5 of 20 runs without tree updates and 1 of 20 with them sampled 1 to 9 models twice and missed as many, so that `sampleprobs` summed to more than 1 (1.005) and the estimates counted those models twice; none with the independent tree or `method = "BAS"` in these runs.  The tree now marks a node when every model below it has been sampled, and sets the probability of such a branch to exactly 0 after each draw and after each update of the tree, so that no model is sampled twice (0 of 80 runs).  Other samples are unchanged up to rounding (node probabilities within 1e-13 over 1000 draws).  Issue #120.
* The samplers with output vectors of a fixed size (`GROW = FALSE`) were removed: `src/lm_sampleworep.c` (BAS in `bas.lm()`), `src/lm_amcmc.c` (AMCMC), `src/glm_sampleworep.c` and `src/glm_mcmc.c` (BAS and MCMC in `bas.glm()`).  Before removing them, the growable samplers were checked to give the same results with the same seed, over the priors on coefficients and models, `update`, `include.always`, `force.heredity`, `thin`, `renormalize`, importance sampling and a single model (identical for `bas.lm()`; for `bas.glm()` identical models and frequencies, with differences in the MLEs of at most 2e-7 relative, where IRLS stops at its tolerance).  `GROW` is deprecated and ignored.  The tests of the growable vectors now check that how the vectors grow (`n.models`, `expand`) does not change the results; one found that ASI wrote past its output vectors when `n.models` was smaller than the number of chains, now fixed.
* New `method = "ASI"` in `bas.lm()`: the adaptively scaled individual adaptation (ASI) sampler of Griffin, Latuszynski and Steel (2021, Biometrika), following their Matlab code (`ASI_sampler.m`, Version 3.0, without tempering or the update of g) as closely as possible, with the priors, marginal likelihoods and storage of models of BAS (in C, `src/lm_asi.c`).  The chains (`asi.control = list(nchains = 25, tau = 0.25, nu = 1, adapt = "always")`, the settings of their examples) start from models drawn with the prior inclusion probability and propose to add or drop each variable independently with probabilities from the shared estimates of the inclusion probabilities, scaled by a factor adapted to the target acceptance rate `tau`.  In the burnin the estimates average the Rao-Blackwellized conditional probabilities of each variable given the others in the current model (computed for all variables with rank-one updates of the inverse of X'X of the model), and after it the indicators; with `adapt = "burnin"` the proposal is fixed after the burnin (their `adap_type = 0`).  The estimates are the frequencies after the burnin (or renormalized), with the acceptance rate (`accept`) and final scale (`zeta`).  `asi.control$start = "initial"` (an extension) starts every chain at `initial_model` rather than at a model drawn with the prior inclusion probability: with an inclusion probability of 0.5 (the default beta-binomial(1, 1) prior) and 25 chains, a chain that starts at a large model can be trapped there, as the proposal drops most of its variables at once and the correction for the reverse move rejects it (on 18 of the 64 variables of `diabetes`, 1 of 25 chains never moved, which biased the PIPs by 0.04).  `asi.control$RB = TRUE` (an extension) also returns `probne0.RB`, the averages after the burnin of the conditional probabilities.  `force.heredity` is not implemented and is ignored with a warning.
* New argument `postprob.method` in `bas.lm()` and `bas.glm()`, for every method, replaces `estimator` (new in this version) and `renormalize`, which are deprecated (`lifecycle::deprecate_soft()`; they still work).  The values are `"MC.freq"` (the frequencies of the Markov chain: `"MCMC"`, `"ASI"` and `"AMCMC"` without importance sampling, their default; was `renormalize = FALSE`), `"normalize.ML"` (the marginal likelihoods times the priors of the models sampled, renormalized: the only one for `"BAS"` and `"deterministic"`, the default for `"MCMC+BAS"`; was `renormalize = TRUE` and `estimator = "renormalized"`), `"HT"` and `"HH"` (`"AMCMC"` with importance sampling, which they now imply) and `"BFPS"` (`"AMCMC"` with importance sampling and `"MCMC+BAS"`; was `estimator = "Bayes_Basu"`, `"BFPS"` and `"Bayes_HT"`).  `"HT"` is refused for `"MCMC+BAS"`: the inclusion probabilities are not known for sampling without replacement from the tree (its form is available through `bfps.model`, below).  The results have `postprob.method` in place of `estimator`.
* New argument `keep.first.stage` in `bas.lm()` (`"AMCMC"` and `"MCMC+BAS"`) and `bas.glm()` (`"MCMC+BAS"`): whether the models of the first stage (burnin and training) are kept for the estimates, or only the models of the second stage are used, so that the estimates are those of one sampler.  It is always `FALSE` with the estimators that use q (`"HT"`, `"HH"`, `"BFPS"`), as the models of the first stage were not drawn from q, which the first stage estimates; the default is `TRUE` only for `"MCMC+BAS"` with `"normalize.ML"` (the previous behaviour) and for `"AMCMC"` with `MCMC.iterations = 0`.  With `FALSE`, the MCMC stage of `"MCMC+BAS"` runs all of its iterations, and the BAS stage samples `n.models` models from a new tree (it may draw the models of the MCMC stage again), so that the BAS stage is longer than before (`n.models` was the total of the two stages); the models of the first stage not drawn again are dropped, and `n.Unique` is their number.  For `"AMCMC"`, the models visited only by the local MCMC (`freq` 0) are dropped.  This replaces the certainty stratum of `estimator = "BFPS"` (earlier in this version), which kept the models of the MCMC stage in the sum over the sample but not in Basu's ratio (with them in the ratio, log C was off by +2.2 on 20 wavelengths of `tecator`).  On `UScrime` (p = 15, uniform prior, `train.iterations = 2 * n.models`, 10 seeds), the RMSE of the marginal inclusion probabilities against enumeration with `"BFPS"` (Basu, q) is 0.028 (independent tree) and 0.023 (dependent) with 500 models, and 0.017 and 0.015 with 1000 models, against 0.076, 0.068, 0.055 and 0.045 with `"normalize.ML"` (first stage kept), for about 25% more time (0.046 s against 0.036 s, 500 models, independent tree).  With few models of the second stage relative to the model space, Basu's ratio overestimates the missing mass: with heredity on `crabs` (38 models), 20 models give a missing mass of 0.13 to 0.16 (true 0.003 to 0.011), and 30 models are exact to 1e-6.
* New argument `bfps.model` in `bas.lm()` and `bas.glm()` for `postprob.method = "BFPS"`: the super-population model m = x beta + x e, var(e) = sigma^2 / v, flat prior on beta, whose posterior mean of C is the sum of m over the models sampled plus X beta-hat (the weighted mean of m / x, times the total X of x over the models not sampled).  `list(variance, size)`: `size = "q"` (the default; x = q, X = 1 - sum q over the sample) or `"pi"` (x = 1 - exp(-tau q), Rosen's approximation to the inclusion probabilities of sampling proportional to size, with tau such that the sizes sum to the number of models sampled; X = tau (1 - sum q)); `variance = "Basu"` (the default; v = 1) or `"GS"` (Ghosh and Sinha; v = 1 - x).  `list(variance = "GS", size = "pi")` is the Horvitz-Thompson form as a super-population model, C = sum m / x, now available for `"MCMC+BAS"` (sampling without replacement) as well as AMCMC; it replaces `estimator = "Bayes_HT"`, which used the exact inclusion probabilities of AMCMC.  The PIPs and BMA weights use the same model (stratified by each variable for the PIPs).  `compute_FPS_estimates()` takes codes 4 to 7 for the four models, and agrees with the R reference `.fps.estimates()` to 1e-14.  Against enumeration on the eleven tier 1 linear models (p <= 20, 10 seeds, budgets M = 2^p/128, 2^p/32, 2^p/8; `tools/benchmarks/bfps-models.R`, tables in `tools/notes/BFPS.tex`), as geometric means over the cases relative to the Monte Carlo frequencies of MCMC with the same budget: MCMC+BAS with the dependent tree and BFPS (Basu, q) has 0.31, 0.14 and 0.05 of the PIP error, 0.32, 0.17 and 0.06 of the error of the BMA fitted values, and 0.28, 0.11 and 0.02 of the total variation of the model probabilities, at 2.0 to 4.4 times the time; against MCMC with four times the budget (about the same time) it has 0.65 and 0.30 of the PIP error and 0.44 and 0.18 of the total variation.  ASI's frequencies have 0.44 to 0.77 of MCMC's PIP error at 5 to 9 times the time; AMCMC-IS with HT 0.94, 0.58 and 0.28 at about MCMC's time; and BFPS improves on renormalizing both stages of MCMC+BAS (dependent tree, PIP error 0.31 against 0.80 at the smallest budget).  GS with q agrees with Basu with q to three decimals; Basu with q underestimates the missing mass, GS with pi errs in either direction and usually by less; Basu with pi overestimates it and is kept for comparison only.  The estimators with q need enough training to learn q: on `diabetes` (p = 10, budgets of 16 to 128 models) none does well.
* `postprob.method = "BFPS"` with `method = "MCMC+BAS"`, the dependent tree or `force.heredity = TRUE`: the marginals of q, P_q(gamma_j = 1) (`Pq`, used for the PIPs), now come from the tree at the end of the BAS stage, whose nodes hold q restricted to the models not sampled: they are exact over the nodes of the tree and simulated only in the branches that no sampled model took, so that the Monte Carlo error is a fraction of R = 1 - sum q over the sample, and `Pq` is exact when every model is sampled.  Before, P_q was simulated from the root (10^4 draws) with an error of about 2e-3 whatever R, larger than R itself once R was below about 0.01.  On `UScrime` (dependent tree, against the exact marginals) the RMSE of `Pq` is 3.7e-4, 5.7e-5 and 6.0e-7 at n.models = 2^10, 2^12, 2^14 (R about 0.24, 0.04, 0.0004), against 1.6e-3 to 1.8e-3 before; with heredity (five variables and their interactions, independent tree) 2e-6 against 3e-4.  On the eleven tier 1 linear models (`tools/benchmarks/bfps-models.R`, same samples), the PIP error of BFPS with the dependent tree is 0.93, 0.82 and 0.59 (Basu, q) and 0.85, 0.72 and 0.48 (GS, pi) of what it was at the three budgets; the other estimates do not use P_q.  Each run is also about 25% faster (UScrime, n.models = 4096: 0.24 to 0.18 s; 20 variables, n.models = 2^17: 7.7 to 5.8 s).  The internal `simulate_AMC_marginals()`, `simulate_heredity_marginals()` and `bound_marginals_by_sample()` were replaced by `tree_marginals_unsampled()`.
* With `tree.prob = "dependent"`, the tree is updated in the BAS stage of `"MCMC+BAS"` every `update` models (by default every `n.models / 10`): the means and covariance of the indicators pool, with equal weight, those of the MCMC stage and those under the renormalized probabilities of the models sampled.  This helps when the MCMC stage is short (the RMSE of the PIPs on `Boston` with 256 models, from 0.083 to 0.021) and makes little difference when it is long enough.  Use `update = n.models + 1` for no updates.
* New argument `train.iterations` in `bas.lm()` for `method = "MCMC+BAS"` and `"AMCMC"`: the iterations of the MCMC stage (MCMC+BAS) or local MCMC (AMCMC), after the burnin, that estimate the importance sampling distribution or proposal.  `burnin.iterations` is now a burnin in the usual sense for these methods, whose models are kept but which is not counted (it was the whole of the MCMC stage of MCMC+BAS, and the whole of the local MCMC of AMCMC).  The defaults are `n.models` for MCMC+BAS and `p * 25` for AMCMC (the previous default length of the local MCMC); with `estimator = "BFPS"` the error of the inclusion probabilities fell by a factor of 3 to 10 from `n.models / 2` to `2 * n.models` training iterations in the benchmarks of `tools/benchmarks/mcmcbas-length.R`.  To reproduce the previous behaviour, use `burnin.iterations = 0` and `train.iterations` = the previous `burnin.iterations`.
* `estimator = "BFPS"` with the independent tree (`method = "MCMC+BAS"`, `bas.lm()` and `bas.glm()`): q is now the probability of each model under the tree that sampled it, the product of the tree's sampling probabilities (those kept between 0.025 and 0.975 by the updates), and the marginals `Pq` are these probabilities.  q was the product of Bernoulli probabilities from the marginal inclusion probabilities of the models sampled, which are not the tree's: a variable not visited in the MCMC stage had probability 0, so that the models of the BAS stage that included it had q = 0 and were left out of the estimates.  On `UScrime` (exact posterior by enumeration, 10 seeds) the RMSE of the marginal inclusion probabilities with BFPS fell from 0.123 to 0.044 with 500 models, and from 0.098 to 0.022 with 1000 (worst run from 0.31 to 0.058), against 0.081 and 0.060 renormalized; on `Pima.tr` with `bas.glm()` and 32 of 128 models, from 0.053 to 0.028.  With `force.heredity = TRUE`, q is the product of the probabilities at the nodes of the tree, 0 without a parent and 1 with a level of the same factor, a distribution over the models that satisfy the constraints; the product of Bernoulli probabilities ignored them and summed to much less than 1 over these models, so that BFPS estimated a missing mass of about 1 (`crabs`, `color * spine * width + weight`, 38 models).  The marginals of q are then estimated by simulating 10000 models from the tree, bounded by the exact contribution of the models sampled (so that they are exact when all of the models are sampled); with all 38 models BFPS now gives the enumeration.  `compute_sampleprobs_modelspace_Bernoulli()` and `compute_sample_probs_bernoulli()` are no longer used and are removed.
* New arguments `tree.prob`, `estimator`, `lambda` and `delta` in `bas.glm()` for `method = "MCMC+BAS"`, as in `bas.lm()` (in C, `src/glm_mcmcbas.c`): the dependent tree (`tree.prob = "dependent"`, estimated from the training iterations, with the updates of the BAS stage every `update` models) and Basu's estimator (`estimator = "BFPS"`, with the models of the MCMC stage a certainty stratum), with the results `postprobs.bma`, `logC`, `missing.mass`, `Pq`, `estimator` and `tree.prob`.  On `Pima.tr` (logistic, BIC, 128 models) with `n.models = 32`, `burnin.iterations = 20` and `train.iterations = 64`, the RMSE of the marginal inclusion probabilities against enumeration, averaged over 20 seeds, is 0.029 with the dependent tree and BFPS, against 0.036 renormalized with the dependent tree, 0.038 renormalized with the independent tree (the previous method) and 0.028 with BFPS and the independent tree (see below for q of the independent tree).  With all of the models sampled, BFPS gives the enumeration (missing mass 0), and with fewer it agrees with the R reference `.fps.estimates()` to 1e-10 (tests in `test-bas-FPS.R`).  `estimator = "BFPS"` is not available with `betaprior = Jeffreys()`, which drops the null model after sampling.
* `thin` is now used by `method = "MCMC+BAS"` in `bas.glm()`, as in `bas.lm()`: the training iterations are counted every `thin` iterations, and a model accepted on an iteration that is thinned out is stored if the chain is still at it when it is counted.  With the same seed and no burnin, the MCMC stage visits the same models with the same frequencies as `method = "MCMC"` with the same `thin`.
* `bas.glm(method = "MCMC+BAS")`: `n.Unique` is the number of models from the MCMC stage, as in `bas.lm()`; it was overwritten with the number of all of the models.  `sampleprobs` is the probability of each model under the sampling probabilities of the tree at the end of the BAS stage, as in `bas.lm()`; it was the probability left in the tree after each model of the BAS stage was drawn, and 0 for the models of the MCMC stage.  The BAS stage now stops, rather than giving an error, if it has visited all of the probability before `n.models` models.
* `tree.prob = "dependent"` with `force.heredity = TRUE` (`method = "MCMC+BAS"`) sampled models that violate the constraints when they include a factor: the probability of a level of a factor whose other levels were included was the dependent probability (in [`delta`, 1 - `delta`]) rather than 1, so that the levels were included separately.  On `crabs` (`color * spine * width + weight`), 21 of 38 models from `bas.lm()` violated the constraints; now none do, and with `n.models = 38` the models are the 38 that satisfy them (BFPS is then exact).
* New argument `train.iterations` in `bas.glm()` for `method = "MCMC+BAS"`, as in `bas.lm()`: the iterations of the MCMC stage, after the burnin, that estimate the inclusion probabilities from which the BAS stage samples (`probs.MCMC` and `freq`).  `burnin.iterations` is now a burnin, whose models are kept but which is not counted; it was the whole of the MCMC stage, and `MCMC.iterations` was passed to the sampler but not used.  The default is `n.models`; 0 skips the training.  With the same seed, `burnin.iterations = 1000, train.iterations = 10000` visits the same models, with the same marginal likelihoods, as `method = "MCMC"` with `burnin.iterations = 1000, MCMC.iterations = 10000` (Poisson regression on `crabs`, 5315 models).  The default MCMC stage is longer (p * 25 + `n.models` iterations, from p * 25); to reproduce the previous behaviour, use `burnin.iterations = 0` and `train.iterations` = the previous `burnin.iterations`.
* New argument `tree.prob` in `bas.lm()` for `method = "MCMC+BAS"`: with `"dependent"` the tree of models sampled in the BAS stage has the probabilities of the dependent proposal of `"AMCMC"`, the conditional probability of each variable given those before it in the tree, from the regressions of the indicators on those before them estimated in the MCMC stage (with the inverse-Wishart shrinkage of `lambda`, and bounded by `delta`), rather than the product of independent Bernoulli probabilities (`"independent"`, the default).  These are also the sampling probabilities q of `estimator = "BFPS"`, with the marginals of the proposal estimated by simulating from it.  With `force.heredity = TRUE` a variable whose parent is missing has probability 0, so that q is a distribution over the models that satisfy the constraints.  On `UScrime` with 1000 models, the RMSE of the marginal inclusion probabilities with `"BFPS"` is 0.015 with the dependent tree, against 0.41 with the independent tree and 0.049 renormalized.  `update_tree_AMC()`, written for this but not used, set the indicators of each model once for all models, so that the path of each model included the variables of the models before it.
* New argument `estimator` in `bas.lm()` for the estimators of the posterior probabilities of models, marginal inclusion probabilities and BMA quantities from a sample of models (Clyde, "Estimating posterior model probabilities via Bayesian model based sampling"), computed in C on the log scale by `compute_FPS_estimates()`:
  * with `method = "AMCMC"` and `importance.sampling = TRUE`: `"HT"` (the default and the previous estimator; Horvitz-Thompson ratio estimators), `"HH"` (Hansen-Hurwitz, self-normalized importance sampling), `"Bayes_HT"` (the super-population model whose posterior mean of the normalizing constant is the Horvitz-Thompson estimate, Ghosh and Sinha 1990: the probability of a sampled model is its marginal likelihood times prior over that estimate, rather than with an importance weight; the BMA estimates are those of `"HT"`) and `"Bayes_Basu"` (Basu's 1971 super-population model with the proposal probabilities as the size variable; the marginal inclusion probabilities from the model stratified by each variable's inclusion, with the marginals of the proposal estimated by the average of the conditional probabilities used in the draws);
  * with `method = "MCMC+BAS"`: `"renormalized"` (the default) or `"BFPS"`, Basu's estimator with the independent Bernoulli sampling probabilities.  This replaces `FPS = "Bayes_HT"` (`FPS` is deprecated), whose marginal inclusion probabilities allocated the probability of the models not sampled in proportion to 1 - rho_j, the probability of excluding variable j, rather than to the probability of the models not sampled that include it; they were off by up to 0.8 on `UScrime`.  The functions it used, `compute_modelprobs_Bayes_HT()` and `compute_margprobs_Bayes_BAS_MCMC()`, which were not covered by the tests (the test was skipped), are removed.
  * The results have `missing.mass` (the estimated posterior probability of the models not sampled), `logC` (the log of the estimated normalizing constant), `Pq` (the marginals of the proposal) and, for `"Bayes_HT"`, `"Bayes_Basu"` and `"BFPS"`, `postprobs.bma`, the weights used by `coef()` and `predict()`; `postprobs` are then the probabilities of the sampled models, which sum to one less the missing mass.  `postprobs.RN` and `probne0.RN` are the renormalized estimates (they were copies of the HT estimates with importance sampling).  `print()` reports the estimator and the missing mass.
* The log prior probabilities of the models are initialized to -Inf (probability 0) in every sampler, so that the slots not filled when a sampler stops early are dropped; with the log scale they were 0 (probability 1).
* Prior probabilities of the models are computed on the log scale, as the probabilities underflowed to 0 for large p: the prior of each model under `Bernoulli(rep(0.5, p))` is 2^-p, which is 0 in double precision for p > 1074, and the beta-binomial and truncated priors are 0 for models of moderate size with smaller p.  A model with prior probability 0 was never accepted by the MCMC samplers ("initial model has 0 prior probability"), and was dropped from the results (BAS returned no models with `Bernoulli(rep(0.5, 1100))`, and 100 of 500 with `beta.binomial(1, 1)`).  The results have a new component `logprior`, the log prior probabilities; `priorprobs` is `exp(logprior)`, which may still be 0.  `force.heredity.bas()`, `update()`, `EB.global()` and the Jeffreys prior in `bas.glm()` renormalize the probabilities on the log scale (two of them scaled the marginal likelihoods by their minimum rather than their maximum, which could overflow).
* `method = "AMCMC"` in `bas.lm()` rejected every model proposed after the burnin when p is about 1000 or more (or the initial inclusion probabilities are small): the check for heredity constraints took the product over the variables of `got_parents()`, which without constraints is the initial probability of the variable, and the product underflowed to 0.  The check is now made only with constraints, and for each variable.
* `method = "MCMC+BAS"` in `bas.lm()`: the MCMC stage never returned to its initial model.  The tree did not record where the initial model was stored, so that proposing it again read the log marginal likelihood and prior probability before the start of their vectors, and the prior probability found there was 0.  With the initial model the best model of Hald (posterior probability 0.25) its frequency was 0.002.  The tree of models is also updated at the end of the MCMC stage whether or not the inclusion probabilities changed, as `bas.glm()` does, since that update removes the probability of the models already visited from the sampling of the BAS stage.
* Fixed the frequencies of the models from the MCMC samplers (`method = "MCMC"` and `"AMCMC"` in `bas.lm()`, `"MCMC"` in `bas.glm()`, and the MCMC stage of `"MCMC+BAS"` in `bas.lm()`) with `thin > 1`.  A model accepted on an iteration that was thinned out was not stored, and its visits were counted in the next empty slot, which the next model stored then overwrote: the inclusion probabilities from `freq` and `which` differed from `probne0.MCMC` by about 0.02 on `UScrime` with `thin = 3`.  Such a model is now stored when the chain is still at it on an iteration that is counted, so that the stored models are the states of the thinned chain.
* The burnin of the MCMC samplers is no longer counted in `freq`, `postprobs.MCMC` and `probne0.MCMC`, as documented for `bas.glm()` ("iterations to discard"); the models visited in the burnin are kept, with frequency 0, and are used with `renormalize = TRUE`.  `bas.glm()` with `thin > 1` now counts every `thin` iterations, as `bas.lm()` does, rather than every iteration.  The initial model was also counted twice in `freq` (but once in `probne0.MCMC`).  With `MCMC.iterations = 0` the probabilities are from the marginal likelihoods of the models visited (as with `renormalize = TRUE`).  The MCMC results change accordingly (the same models, with the same marginal likelihoods).
* `bas.lm(method = "MCMC+BAS")` started the BAS stage from inclusion probabilities that left out the last model of the MCMC stage (`compute_modelprobs()` was given `nUnique - 1` models).
* `bas.glm()` did not drop `deviance` and `intercept` with the models it drops (those with prior probability 0), so that the intercepts used by `predict()` for the models after a dropped one were those of other models; it also did not drop `postprobs.RN`.
* `method = "AMCMC"` in `bas.lm()`:
  * the conditional inclusion probabilities of the adaptive proposal are kept between `delta` and `1 - delta`, as intended; only values at or beyond 0 and 1 were truncated, so that a probability such as 1e-12 gave the proposal, and the importance weights, extreme values;
  * the probability of a model under the proposal is computed on the log scale, as the product underflowed to 0 for large p, after which the chain could not move; the Horvitz-Thompson estimates with `importance.sampling = TRUE` use log(1 - (1 - q)^T) computed without cancellation for small q;
  * an error is given when the estimated covariance of the indicators is not positive definite (for example with `lambda` below p + 1 and a short burnin), rather than continuing with the values left by the failed Cholesky decomposition;
  * with `importance.sampling = TRUE` the models kept are those drawn from the proposal (`freq > 0`), rather than those with `sampleprobs` different from 0, which underflows for large p.
* With `force.heredity = TRUE`, `print()`, `summary()`, `image()` and `plot(which = 4)` show a factor (and its interactions) as one term rather than a row for each level, and each degree of `poly()` as its own term; `by.term = FALSE` gives the columns as before.  The fitted objects keep the `parents` matrix and the `assign` attribute for this. [GitHub issue #20](https://github.com/merliseclyde/BAS/issues/20)
* Fixed biased MCMC with `force.heredity = TRUE` (`method = "MCMC"`, and the MCMC phase of `"MCMC+BAS"`, in `bas.lm()`
and `bas.glm()`).  The proposals flipped one column and then added its parents or dropped the terms that require it,
which has no reverse move of the same kind (the null model to `x1 + x2 + x1:x2` in one step, but not back), with a
Metropolis-Hastings ratio of 1; the frequencies overstated the models with interactions (two to three times their
probability for `y ~ x1 * x2 * x3` with no signal).  The proposals now add, drop or swap whole terms (the levels of a
factor, or one degree of `poly()`) chosen uniformly among the moves possible in the model, with the ratio of the
numbers of moves in the acceptance probability; the frequencies agree with the exact probabilities.  As the moves
add all the levels of a factor at once, MCMC also mixes better over models with factors.  GitHub issue #20

* `force.heredity = TRUE` includes the columns of `poly(x, degree)` by degree: degree 2 only with degree 1, also in
interactions such as `poly(x, 2):z`, rather than all the columns of the polynomial or none; the levels of a factor are
still included together, and a multivariate polynomial `poly(x, z, degree = 2)` as a whole.  `poly(x1, 3) + x2` has 8
models rather than 4.  GitHub issue #20

* `force.heredity = TRUE` is supported with `method = "MCMC+BAS"` in `bas.lm()` and `bas.glm()`: the updates of the
sampling probabilities in the tree keep the constraint.  It is still not implemented for `method = "deterministic"`
(or `"AMCMC"` in `bas.lm()`), and is now ignored there with a warning rather than silently.  GitHub issue #20

* Fixed `method = "MCMC+BAS"` stopping with an error ("BAS finished sampling at ... models") when the MCMC phase stayed
at its initial model: the tree of sampling probabilities was not updated for a single model, as new nodes had the
stamp of the first model, so its nodes kept a placeholder probability.  GitHub issue #20

* Fixed `method = "BAS"` with `force.heredity = TRUE` returning models that violate the heredity constraint when an
interaction was sorted before one of its main effects: the samplers sort the variables by how far their inclusion
probabilities are from 0.5, and checked the constraint only against the variables sorted earlier, so an interaction with
`initprobs` further from 0.5 than its main effects, or a tie that `qsort()` ordered differently (as on macOS), could
be sampled without them.  With heredity constraints the variables are now ordered so that each comes after the terms it
requires, and ties are broken by the order of the columns on every platform.  GitHub issue #20

* With `force.heredity = TRUE`, terms in `include.always` are always included with the terms they require (the main
effects and lower order interactions of an interaction), with a warning if these were not in `include.always`.
Before, forcing an interaction without its main effects made the initial model fail the heredity check, so it was
reset to the null model and the forced term was dropped.  GitHub issue #20

* With `force.heredity = TRUE`, `bas.lm()` and `bas.glm()` allocate space for the number of models that satisfy the
heredity constraints and include the terms in `include.always` (at most `n.models`), counted from the same matrix of
parents that the samplers use, so that the levels of a factor and the columns of `poly()` count as one term, as in the
samplers.  `bas.lm()` counted from the terms of the formula without `include.always`, and `bas.glm()` did not count.
The count takes 0.01 s for 30 predictors with a four way interaction (11 billion models).  GitHub issue #20

* New argument `coefficients` in `bas.lm()` and `bas.glm()` (default `TRUE`).  With `coefficients = FALSE` the
coefficients and standard errors of each model (`mle` and `mle.se`) are not stored, only the summaries of each model
(log marginal likelihood, shrinkage, R2 or deviance, rank and size, probabilities); `coef()`, `predict()`, `fitted()`,
`confint()` and `list2matrix.bas()` compute the coefficients of the models they use with the same C code as the samplers,
by default the top models with posterior probability 0.999 (at most 10,000).  Enumerating 21 predictors (2 million
models) with `bas.lm()` takes a 377 MB object and 1.4 GB at most, rather than 1.1 GB and 4.5 GB, and `coef()` takes 0.4 s
rather than 19 s.  GitHub issue #20

* Fixed a memory leak in the linear model samplers: the Cholesky decomposition with pivoting kept its work arrays
(about 1.4 KB) for every model fit until the sampler returned, so that enumerating 21 predictors with `bas.lm()` needed
more than 8 GB; it now needs 4.5 GB with the coefficients stored.  The numerical integration for the CCH priors kept
its work arrays the same way.  GitHub issue #20

* Fixed a crash (segfault) in `bas.glm(method = "MCMC+BAS")` when `bestmodel` was not the null model: the update of the
sampling probabilities after the MCMC phase read past the last model.

* `bayesglm.fit()` gives an error for priors other than `bic.prior()`, `aic.prior()` and `IC.prior()`, which are the
ones it implements: `g.prior()` crashed R and the others gave obscure errors.  `bic.prior()` without `n` used `n` rather
than `log(n)` as the penalty, and the standard errors of aliased coefficients were not set.  Unsupported families
and links give the same errors as in `bas.glm()`.

* `initprobs = "marg-eplogp"` in `bas.glm()` gave an error for a factor response.

* `predict()` with `newdata` used the default contrasts rather than those given to `bas.lm()` (always) or `bas.glm()`
(when some weights are zero), as the contrasts were taken from the model matrix after centering or subsetting.

* `hypergeometric1F1(a, a, x)` returns `x` (the log of `exp(x)`); for large `x` it gave `-Inf`.

* Removed code that was not used: the old linear model MCMC sampler (`lm_mcmc.c`).

* `method = "MCMC"` in `bas.lm()` and `bas.glm()` finds the models it has already stored with a hash table rather than
the tree used for sampling without replacement (`method = "BAS"`), which took up to p nodes of about 56 bytes for each
model: up to 56 KB per model when p = 1000, against about 280 bytes in the table.  For `bas.lm()` with p = 1000 and
500,000 iterations, the peak memory drops by 185 MB and the run time from 12.9 s to 2.3 s.  Results are unchanged.
GitHub issue #20

* The `"MCMC"` samplers in `bas.lm()` and `bas.glm()`, and `"MCMC+BAS"` in `bas.glm()`, keep the log marginal
likelihoods of the models that they fit but do not store, such as rejected proposals, so that a model proposed again is
not refit; such a model that is accepted later is refit for its coefficients and standard errors.  The models are kept
in the same hash table as a bit set (`8 * ceiling(p/64) + 12` bytes, with the table at most half full; about 370,000
models in the default 100 MB when p = 1000) up to a memory limit set by the new argument `MCMC.cache` (megabytes,
default 100; 0 turns it off).  Results are unchanged.  For a Poisson regression with n = 5190 and 12 predictors, 10,000
MCMC iterations take 0.6 s rather than 7.4 s with `bic.prior()`, and 3 s rather than 9 s with the `CCH()` and
`EB.local()` priors.  GitHub issue #20

* `tools/regression` has scripts that compare results with the release on CRAN (or any git commit), model by model,
with intended changes listed in `tools/regression/known-changes.R`; `.github/workflows/regression.yaml` runs them on
pushes and pull requests.  The cases include the data from the BACE replication (Porwal and Raftery).

* Faster model fitting in `bas.glm()`: each IRLS iteration solves the weighted least squares problem by the Cholesky
decomposition of X'WX (BLAS and LAPACK) rather than the LINPACK QR decomposition, which is kept as a fallback for
rank-deficient or ill-conditioned problems; IRLS starts from the fitted values of the previous model fit to the same
data, which roughly halves the number of iterations (refitting from the family's initial values if it does not
converge); and the standard errors are computed once, at the final fitted values, rather than at every iteration. For a
Poisson regression with n = 5190 and 12 predictors, enumerating the 4096 models takes about half as long. Results agree
with previous versions to the convergence tolerance of IRLS (`epsilon` in `glm.control()`), which for the Gamma and
negative binomial families (non-canonical links, for which IRLS converges linearly) determines the coefficients to about
sqrt(epsilon); the standard errors are more accurate.

* New families for `bas.glm()` to account for overdispersion in GLMs.   
Fully Bayes (`_FB`), integrates out the dispersion parameters or empirical Bayes (`_EB`) plugs
in the estimate maximizing the marginal likelihood of each model).  Families are: `Gamma_EB()`, `Gamma_FB()`,
`gaussian_EB()`, `gaussian_FB()`, `quasipoisson_EB()` and `quasipoisson_FB()`, 
 the `stats` families `Gamma()`,
`gaussian()` and `quasipoisson()` are the fully Bayes versions (faster as a default); 
and the negative binomial, `negbin_EB()` (also `negbin()`,
the default) and `negbin_FB()`, with `variance = "mu + mu^2/theta"` or `"NB2"`), 
the default of `MASS::glm.nb()`  or `variance = "phi * mu"` (or `"NB1"`), 
approximated by quasi-Poisson. For NB2 the EB estimate of theta
maximizes the marginal likelihood of each model (the MLE for AIC and BIC), 
and the FB version integrates over theta with
a half-Cauchy(0, 1) prior on 1/theta.  Addresses GitHub issues #15 and #106

* `bas.glm()` with `method = "BAS"` returned posterior probabilities of zero when constraints (`force.heredity = TRUE`)
left fewer models than requested: the probabilities were computed in vectors that had been replaced when the output was
resized. The model inclusion probabilities were correct. GitHub issue #118

* `bas.glm()` accepts the `quasipoisson()` family (log link) for over-dispersed counts: the Poisson fit with the
unknown dispersion integrated out (or estimated by empirical Bayes) as for the Gamma family, with the extended
quasi-likelihood of Nelder and Pregibon (1987) as the likelihood, which is also that of the negative binomial model
with variance phi mu (NB1). Standard errors of the MLEs use the Pearson estimate of the dispersion, as in `glm()`, and
`confint(parm = "pred")` draws new counts from the negative binomial distribution with variance dispersion * mu when
the dispersion exceeds 1. GitHub issue #15

* For the `Gamma()` family, `bas.glm()` now integrates the unknown dispersion out of the marginal likelihoods under the
reference prior 1/phi, with the g-prior on the coefficients scaled by the dispersion, rather than plugging in the
model-specific estimate deviance / sum(weights) and treating it as known. With the saddlepoint (extended
quasi-likelihood) form of the likelihood the result is in closed form in g, (1 + g)^(-p/2) (D + Q/(1 + g))^(-(n-1)/2)
for the deviance D and Wald statistic Q at unit dispersion, and the mixtures of g-priors are computed by the same
numerical integration as for the other families. The family `Gamma_EB()` uses instead the empirical Bayes
(marginal maximum likelihood) estimate of the dispersion for each model. The estimate of the dispersion for each model
is returned in the new component `dispersion` and is used by `predict()` and `confint()`. The AIC, BIC and test-based
Bayes factor priors are unchanged. This changes the marginal likelihoods, posterior probabilities and `Q` for Gamma
models with the other priors. GitHub issue #106

* For the `Gamma()` family the dispersion is integrated out of the exact likelihood rather than its saddlepoint form,
which drops the terms of Stirling's series for log Gamma(1/phi) beyond the first and understated log Bayes factors by
about n (phi_0 - phi_M)/12 (1 to 1.5 for n = 60 and shape 4). The correction is computed by adaptive Gauss-Hermite
quadrature, exactly for the g-prior and local EB and to second order in D + Q u for the mixtures of g-priors (errors of
about 1e-6 in the log marginal likelihood for n = 60 and 5e-4 for n = 15). It adds 5 to 50 percent to the time of a
Gamma fit. The EB estimate of the
dispersion uses an O(1) form of the Gamma log-likelihood. GitHub issue #106

* `bas.glm()` accepts the `gaussian()` family with the identity link, for which the results above are exact: the
marginal likelihoods, posterior probabilities, shrinkage and predictions agree with `bas.lm()` for the g-prior,
hyper-g, hyper-g/n and local EB priors. GitHub issue #106

* Credible intervals for predictions from `bas.glm()` on the response scale (`confint()` for `predict(...,
type = "response", se.fit = TRUE)`) are now obtained by simulation for all estimators, as an approximation to what a
full MCMC analysis would give: a model is drawn with its posterior probability (the selected model for HPM, MPM and
BPM), the linear predictor is drawn from its approximate posterior, and the inverse link is applied. Intervals for the
mean are HPD intervals; previously, for HPM, MPM and BPM, the endpoints of the interval for the linear predictor were
transformed, which gives an equal-tailed interval. GitHub issue #117

* Prediction intervals for new observations from `bas.glm()` (`parm = "pred"`) are now HPD sets of draws from the
posterior predictive distribution of the family given the mean (binomial with the number of trials given by the new
`weights` argument of `predict.basglm()`, Poisson, or Gamma), computed from the estimated probability mass function for
the binomial and Poisson families, with coverage at least the nominal level. Previously they were based on a
delta-method standard deviation on the link scale, which gave intervals for a probability rather than for a binary
outcome or a count. `se.pred` and `se.bma.pred` are now the posterior predictive standard deviations of a new
observation on the response scale, sqrt(Var(mu) + E[dispersion V(mu) / weights]), and are `NULL` for `type = "link"`,
for which `confint(parm = "pred")` gives an error. GitHub issue #117

* For the binomial and Poisson families, where the dispersion is 1, intervals use the normal distribution for the
linear predictor rather than a t distribution with n - rank degrees of freedom (`df` is `Inf`). GitHub issue #117

* The `laplace` arguments of `bas.glm()` and `hypergeometric1F1()` are deprecated (with `lifecycle::deprecate_soft()`)
and ignored. The Laplace approximation to the integral over g was inaccurate (errors of up to 136 in the log
marginal likelihood, and 1.6 in log 1F1 for Wald statistics below 1000) and not faster for a whole fit: it saves about
1 microsecond per integral, which is negligible beside fitting the GLM for each model (the 2^15 models of a logistic
regression for UScrime take 1.7 s either way). The integrals are now computed by a series or numerical integration.
GitHub issue #116

* `prior = "hyper-g-laplace"` in `bas.lm()` and `newprior = "hyper-g-laplace"` in `update()` are deprecated (with
`lifecycle::deprecate_soft()`) in favour of `"hyper-g"`, which is exact. The Laplace approximation has errors of about
0.1 in the log marginal likelihood and up to about 0.035 in the shrinkage for all n. GitHub issue #115

* `prior = "hyper-g-n"` in `bas.lm()` now obtains the marginal likelihood and the posterior mean of the shrinkage factor
g/(1 + g) by numerical integration over log(g) rather than a Laplace approximation, so results change slightly (by
about 0.1 in the log marginal likelihoods; marginal inclusion probabilities for UScrime change by less than 0.001).
GitHub issue #115

* `bas.lm()` and `update()` give an error if `alpha` is not greater than 2 for the hyper-g priors (for which the prior
is otherwise improper) or not positive for `"JZS"`. GitHub issue #115

* The default prior in `bas.lm()` is now `prior = "JZS"` (Jeffreys-Zellner-Siow), which obtains marginal likelihoods
and posterior means of the shrinkage factor g/(1 + g) by numerical integration, rather than `prior = "ZS-null"`, which
uses a Laplace approximation for the same prior. Results with the default prior will change slightly (e.g. marginal
inclusion probabilities for the Hald and UScrime examples change by up to about 0.02); use `prior = "ZS-null"` for the old
results. `prior = "ZS-null"` in `bas.lm()` and `newprior = "ZS-null"` in `update()` are deprecated (with
`lifecycle::deprecate_soft()`), and examples, the vignette and tests now use `"JZS"`. GitHub issue #114

* The argument `bestmodel` of `bas.lm()` and `bas.glm()` is renamed `initial_model`, as it is the model used to start
sampling (and to fit a single model with `n.models = 1`) rather than a "best" model. `bestmodel` still works but is
deprecated (with `lifecycle::deprecate_soft()`, which warns once per session when `bestmodel` is used directly, but not
when it is used by another package, such as JASP); giving both is an error. BAS now imports the lifecycle package.
The help pages and vignette describe how the initial model is used, with examples of restarting MCMC at the highest
probability model and fitting a single model. GitHub issue #42

* `method = "deterministic"` never uses `initial_model`, as it enumerates models in order of their probability under
`initprobs`; a warning is now given if `initial_model` (or `bestmodel`) is supplied. Variables with `initprobs` of
exactly 0.5 now start out of the model rather than in it, so that with `n.models = 1` the deterministic sampler returns
the model with the variables whose `initprobs` are greater than 0.5 (the same rule as the median probability model)
rather than the full model (e.g. the null model for the default `initprobs = "Uniform"`). This changes which models
are returned only when `n.models` is less than the number of models and some `initprobs` are 0.5. GitHub issue #42

## New Features

* `extract_model()` returns a `bas` or `basglm` object for a single model: the highest probability model, median
probability model or best predictive model (`"HPM"`, `"MPM"` or `"BPM"`), or a model given by a formula, column names
or a 0/1 vector. The model is refit with the same prior distributions and other arguments as the original object, so
that `coef()`, `confint()`, `predict()`, `summary()` and other methods give inference conditional on that model.
GitHub issue #53

* `predict()` has a new argument `bpm` for `estimator = "BPM"` with `newdata`. With `bpm = "newdata"` (the default and
the previous behaviour) the best predictive model is the model whose predictions are closest to the BMA predictions at
`newdata`, so it may depend on `newdata`; with `bpm = "insample"` it is the model whose fitted values are closest to
the BMA fitted values for the data used in fitting, as for `coef()` and `extract_model()`, and predictions at `newdata`
are from that model. GitHub issue #49

## Bug Fixes

* Tests now cover every line if `src/glm_sampleworep.c` and `src/glm_sampleworep_grow.c`, 
where uncovered lines returned posterior probabilities that were zero when constraints (`force.heredity = TRUE`)
left fewer models than requested. GitHub issue #118


* Tests now cover every reachable line of `R/predict.R`: an unknown `estimator`, `newdata` given as a matrix or vector
(whose error message now reads "deprecated"), the Pearson dispersion for Gamma GLMs (against `predict.glm()`) and a
saturated model with estimated dispersion; lines that cannot be reached are marked `# nocov` with a note. GitHub issue
#117


* `robust()` in `bas.glm()` gave `NaN` for a Wald statistic Q of 0; Q is now at least machine epsilon. GitHub issue
#116

* The marginal likelihoods and shrinkage for the `CCH()` priors in `bas.glm()`, including the default `CCH(0.5, n, 0)`,
`hyper.g()`, `Jeffreys()` and `beta.prime()`, and the exported `hypergeometric1F1()`, now use the tCCH integral (with r =
0) rather than the Cephes 1F1 function. Cephes overflowed for Wald statistics Q above about 1000 to 1400, returning a
finite but wrong value (so that the fallback to the Laplace approximation was not used): log marginal likelihoods were
wrong by 100 to 49,000 and the shrinkage could be outside [0, 1]; in a logistic regression with n = 20,000 the
inclusion probabilities of noise variables under `hyper.g(3)` were three times too large (0.113 rather than 0.036). It
was also inaccurate for some parameters with small Q (errors up to 0.15 in the log marginal likelihood for
`hyper.g()`). For moderate Q a positive-term series for Kummer's transformation is used (about 0.5 microseconds), and
the scaled numerical integration otherwise, so that `bas.glm()` is not slower; both agree with `integrate()` to about
1e-10. GitHub issue #116

* `beta.prime()` gave `NaN` log marginal likelihoods for models with p >= n - 1.5, for which its prior is improper;
these models now have zero posterior probability.

* `bas.glm()` gave the error "REAL() can only be applied to a 'numeric', not a 'integer'" for integer hyperparameters,
such as `CCH(0.5, nrow(data))`; they are now converted to double.

* The tCCH integral used by `bas.glm()` for the `hyper.g.n()`, `intrinsic()` and `tCCH()` priors, and by `trCCH()`,
was computed without scaling and with an absolute tolerance of 1.2e-4, which was met by the first, inaccurate, estimate
whenever the integral was small (large numbers of predictors or large Wald statistics), with errors in the log
marginal likelihood of 0.01 to 55 and in the shrinkage of up to 0.003. It is now integrated over the logit of u = 1/(1
+ g), centred at the mode and scaled by the curvature, with a relative tolerance; this removes the endpoint
singularities (such as (1 - v u)^(-1/2) for the intrinsic prior) and agrees with `integrate()` to about 1e-8 over p up to
200 and Wald statistics up to 1e5. The last few values are cached, as the prior's normalizing constant and the numerator
of the marginal likelihood are needed again for the shrinkage, so that `bas.glm()` is not slower. Inclusion
probabilities can change slightly (for example by 0.006 with `tCCH()` in a logistic regression with n = 20,000). GitHub
issue #116

* `resizeVector()` in `src/resizeVectors.c`, used by the samplers to grow and shrink their output, did not set the new
elements of a double vector to `NA` (the loop bounds were reversed), and did not protect the new names vector from
garbage collection; new elements now have empty names, as for `length<-`, rather than `NA`. Neither bug affected
results: the samplers write every new element before it is used, and their vectors have no names. An internal wrapper,
`BAS:::.resize_vector()`, now lets the function be tested from R; the tests compare it with `length<-` for logical,
integer, double, complex, character, list, raw and pairlist vectors.

* `diagnostics()` gave the error "argument is of length zero" unless `method` was given explicitly in the call (for
example with the default `method = "MCMC"` of `bas.glm()`), and refused `method = "AMCMC"`, which also stores the MCMC
estimates. It now checks for the MCMC estimates in the object.

* Tests now cover every reachable line of `R/bas_lm.R`, including missing data (results are the same as with
`na.omit()`), an unknown sampling method, `initprobs = "eplogp"` when p >= n, and `initprobs = "uniform"`; lines that
cannot be reached are marked `# nocov` with a note.

* `update()` for `bas.lm()` objects (tests now cover every prior, with and without weights):
  - `"ZS-full"` ignored the weights in the R2 of the full model, giving the wrong marginal likelihoods for weighted
  fits, and the sum of squares of the response was not weighted.
  - `newprior = "EB-global"` did not change `object$prior`.
  - The default `alpha` is now the same as in `bas.lm()`: n for `"g-prior"`, `"BIC"` and `"ZS-full"`, 3 for the
  hyper-g priors, 2 for the EB priors and 1 for `"JZS"`. Previously `alpha` had to be given for the g-prior and the
  hyper-g priors, and was 0 for the others.
  - An unknown `newprior` now gives an error listing the available priors, rather than "missing value where TRUE/FALSE
  needed", and updating an object with non-finite log marginal likelihoods (e.g. BIC for a perfect fit) no longer
  gives an error from `.C()`.

* Marginal likelihoods and shrinkage for the hyper-g priors in `bas.lm()` (GitHub issue #115):
  - `"hyper-g"` set the log marginal likelihood to 0 for models with n - d <= `alpha` residual degrees of freedom (d
  is the rank including the intercept), although the Gauss hypergeometric function is valid there; for
  `bodyfat[1:14, ]` this was wrong by up to 9.6 on the log scale. When the hypergeometric function overflows (e.g. n =
  5000 and R2 > 0.25) `"hyper-g"` now uses numerical integration rather than the Laplace approximation.
  - `"hyper-g-n"` gave shrinkage greater than 1 (up to several thousand) for models with n - d <= 2, and for
  near-perfect fits (e.g. R2 = 1 - 1e-10) set the log marginal likelihood to 0 with infinite shrinkage.
  - `"JZS"`, `"hyper-g"` and `"hyper-g-n"` now share one numerical integration over log(g), centred and scaled at
  the mode, which agrees with `integrate()` to about 1e-9 for n from 5 to 1e6 and R2 up to 1 - 1e-10, and is faster
  for `"JZS"`. Models with one residual degree of freedom are now integrated rather than given a Bayes factor of 1
  under `"JZS"`.
  - Saturated models (rank n, when p >= n) fit the data exactly and their likelihood does not depend on g, so their
  Bayes factor is 1 and their shrinkage is now the prior mean of g/(1 + g) (2/alpha for `"hyper-g"`; by numerical
  integration for `"JZS"` and `"hyper-g-n"`) rather than 1 (or 2/(2 + alpha) for `"hyper-g-laplace"`).
  - Perfect fits with residual degrees of freedom (R2 = 1 with rank less than n) have infinite Bayes factors under
  these priors (this is how they resolve the information paradox), but were given a Bayes factor of 1. R2 is now
  capped at 1 - `.Machine$double.eps`, so that exact fits (for which 1 - R2 is rounding error) have very large Bayes
  factors and dominate the posterior, and `bas.lm()` and `update()` give a warning, detecting exact fits with a
  tolerance for rounding error that scales with the mean of the response relative to its standard deviation. Values of R2 slightly greater than 1 from rounding error are set to 1 rather than giving `NA`.
  - The help page for `bas.lm()` has a new section, "Saturated models, perfect fits and p > n", on these cases, the
  rank restriction suggested by Liang et al (2008), which is not needed for the Bayes factors or shrinkage to be
  finite, and when truncated priors on the model space such as `tr.beta.binomial()` are useful.
  - A regression test reproduces the marginal inclusion probabilities for the US crime data in Table 2 of Liang et al
  (2008) to within 0.01 (the paper reports two decimal places).
  - The help page for `bas.lm()` now gives the hyper-g prior as g/(1 + g) ~ Beta(1, alpha/2 - 1) (Liang et al, 2008),
  as implemented, rather than Beta(1, alpha/2).

* The numerical integration for `prior = "JZS"` is rewritten (GitHub issue #114). The posterior mean of the shrinkage
factor g/(1 + g) was integrated over g without rescaling, so that for large n it overflowed and was set to 1 (e.g.
for n = 20000), it was `NaN` for some models when n < p, and for saturated models it was not 1. The log marginal
likelihood and the shrinkage are now obtained together by integrating over log(g), scaled at the mode, which also
makes `"JZS"` faster (up to about twice as fast; it is still about 10 times slower than the `"ZS-null"` approximation).

* `update(object, newprior = "JZS")` without `alpha` used `alpha = 0` rather than the default `alpha = 1` used by
`bas.lm()`, giving marginal likelihoods of `-Inf`. `update()` also returned `probne0` as a one-column matrix rather
than a vector as in `bas.lm()`. GitHub issue #114

* The `lifecycle` badge for the deprecated `bestmodel` argument now renders in the help pages for `bas.lm()` and
`bas.glm()`.

* `bas.glm()` with `family = Gamma(link = "log")` used the Poisson information `weights * mu` for the linear predictor
instead of the Gamma information `weights / dispersion`, and its log-likelihood used `1/(mu * dispersion)` as the
scale of the Gamma distribution instead of `mu * dispersion` (the third argument of `dgamma()` in R's C API is the
scale). Both enter the marginal likelihoods, so posterior probabilities for Gamma models were incorrect; the
coefficients and standard errors were not affected. The dispersion is estimated by `deviance / sum(weights)`, as in the
`aic` function of `Gamma()`. GitHub issue #113

* In `bas.glm()` the null model, used for `R2` and for `loglik_null` (used by `testBF.prior()`), is now fit with the
prior weights. Previously the weights were omitted, so that `R2` compared a weighted deviance with an unweighted null
deviance. `loglik_null` is now the log-likelihood of the null model on the same scale as the log-likelihoods of the
other models; previously it was `-0.5` times the null deviance, which is the log-likelihood only for a binary response,
so that `testBF.prior()` was incorrect for Poisson responses and binomial responses with more than one trial. The null
model also no longer evaluates `family` from the call, which failed when `family` was a variable inside a function.
GitHub issue #112

* Observations with zero weight are now dropped for fitting in `bas.lm()` and `bas.glm()`, so that the residual degrees
of freedom and the sample size used by priors that depend on n (e.g. BIC, `g = n`, `robust()` and `hyper.g.n()`)
count only the observations with positive weights, as in `lm()` and `glm()`. Previously they were counted, giving
standard errors, marginal likelihoods and posterior probabilities that differed from fitting only the observations with
positive weights. All observations are still kept in the object, so fitted values are available for every
observation. Negative or missing weights are now an error. GitHub issue #111

* `bas.lm()` with `importance.sampling = TRUE` dropped models for methods other than `"AMCMC"`, as models with a
sampling probability of zero were removed after sampling: `method = "BAS"` dropped the initial model (one model fewer
than requested, and none with `n.models = 1`) and `method = "MCMC"` dropped every model. Importance sampling is only
implemented for `method = "AMCMC"`, so for other methods `importance.sampling = TRUE` is now ignored with a warning
and the results are the same as without it. GitHub issue #110

* `coef()` with `estimator = "BPM"` now returns the coefficients of the best predictive model instead of an error.
GitHub issue #49

* `coef()` and `predict()` with `estimator = "MPM"` now refit the median probability model with `extract_model()`,
using all of the arguments of the original call. Previously the model was refit with `bas.lm()` using only some of
them, so that `predict()` failed for `bas.glm()` objects, `coef()` returned results from a linear model for
`bas.glm()` objects, and results ignored the value of `alpha` for the g-prior and arguments such as `include.always`.
When the median probability model was the null model, `coef()` returned the coefficients of the highest probability
model. GitHub issue #49

* `bas.glm()` and `bas.lm()` with `method = "MCMC"` (and `bas.lm()` with `method = "AMCMC"`) failed with
`n.models = 1` and `bestmodel`, used to fit a single model, with errors such as
`attempt to set index 1/1 in SET_VECTOR_ELT`. The growable samplers wrote past the end of their output when `n.models`
was small, as the initial size did not leave room beyond `bestmodel` and `(int) (expand * n.models)` did not increase
small sizes (e.g. `1.05 * 2`). The samplers with `GROW = FALSE` stopped before any iterations, giving `NaN` for the
MCMC estimates of the inclusion probabilities. A single model (`n.models = 1`) is now fit with `method = "BAS"` for
`method = "MCMC"`, `"MCMC+BAS"` and `"AMCMC"`, as repeated MCMC sampling at one model adds no information, and
`object$call$method` is set to `"BAS"`. The growable samplers now always have room for new models, so results for
other values of `n.models` are unchanged.
GitHub issue #107 reported by @vandenman; added the example as a unit test in `test-single-model.R`.

* The default `expand` in `bas.lm()` is now 1.25, as documented and as in `bas.glm()` (previously 1.05), so that the
output of the MCMC samplers grows in fewer steps. Each expansion is also capped at the number of unique models that
can still be added in the remaining iterations, so the output is not expanded past what can be used.

# BAS 2.1.0

## Bug Fixes

* `predict.bas()` and `predict.basglm()` with `se.fit = TRUE` did not account for weights in the covariance matrix
of the coefficients, so that `se.fit`, `se.pred`, `se.bma.fit`, `se.bma.pred` and intervals from `confint()` were
incorrect in weighted regression and in GLMs. The standard errors now use `(X^T W X)^{-1}` where `W` contains the prior
weights for linear models and the prior weights times the IRLS weights at the MLE for GLMs, the residual variance uses
the weighted total sum of squares, and the intercept variance uses `1/sum(W)` rather than `1/n`. Added unit tests in
`test-weights-se.R` that compare to `lm()`, `glm()`, `predict.lm()` and `predict.glm()`. GitHub issue #52

* `predict.basglm()` with `se.fit = TRUE` and `estimator = "BMA"` failed with the error
`'data' must be of a vector type, was 'NULL'`. GitHub issue #95 reported by @vandenman; added the example as a unit test
in `test-predict.R`.

* `predict.bas()` with `se.fit = TRUE` and `estimator = "BMA"` failed with the error `'a' must be square` if any of
the models were not full rank, as when `n < p` with `method = "BAS"` or `method = "deterministic"`. Standard errors
of fitted values now use a pivoted Cholesky decomposition of `X^T W X` (as in the `C` code used for fitting) and drop
aliased columns. GitHub issue #70 reported by @petersen-f; added the example as a unit test in `test-predict.R`.

* `confint()` for predictions from `predict.basglm()` with `type = "response"` mixed means on the scale of the linear
predictor with standard errors on the response scale. Intervals are now constructed on the scale of the linear
predictor and transformed with the inverse link function, so that intervals for probabilities are in (0, 1).

* `predict.basglm()` with `se.fit = TRUE` no longer fails for `estimator = "HPM"`, `"MPM"` or `"BPM"`, and standard
errors with `type = "response"` are now computed with the derivative of the inverse link evaluated at the linear
predictor (and for `estimator = "BMA"` for `se.bma.fit` and `se.bma.pred` as well).

* `predict.bas()` and `coef.bas()` with `estimator = "MPM"` failed if `weights` was a variable in `data`.

* `bas.lm()` now returns the `weights` and `bas.glm()` the `offset` used in fitting.

# BAS 2.0.2

## Bug Fixes

* minor patch to address rchk warnings about unprotected variables when calling allocating functions. 
Added `PROTECT samplemarg` in `model_probabilities.c` 

# BAS 2.0.1

## Bug Fixes

* minor patch to initialize variables flagged using `valgrind`

# BAS 2.0.0

## Features

* in function `bas.lm()` and `bas.glm()` replace use of non-API call to `SETLENGTH` for MCMC sampling with 
new C function `resizeVectors` to truncate when overallocated (closes issue #82). This should reduce memory allocation
for large problems when `n.models` was much larger than needed, as the longer vectors are available for 
garbage collection, although there may be a slight increase in memory usage while copying the to the new vector. This 
uses the `C` function `resizeVectors` based on the `R` internal function `xlenghtgets`, but uses `memcpy` to copy the 
data to the new vector for efficiency in the case of real and integer SEXP vectors.

* in `bas.lm()` and `bas.glm`, added logical option `GROW"` for `method = "MCMC", to allow output vectors to grow as needed
(closes issue #91) rather than over-allocating based on `n.models` and truncating.  This should reduce memory usage
when the number of unique models visited is much smaller than the default for `n.models`.  
Additional options `expand` and `n.models.init` control the growth rate and initial size of the output vectors. 
By default, `GROW = TRUE`, `expand = 1.25` and `n.models.init = 2500`. See documentation for more details.

* in `bas.lm` and `bas.glm`, MCMC sampling now stops after `MCMC.iterations`, even if `n.models` is reached, 
improving estimation based on MCMC frequencies.  


## Bug Fixes

* `R2` is calculated correctly in models where the number of columns in the design matrix was greater than
`n`, but the model was full rank. Closes issue #96  reported by A. Womack.

* Fixes issues #97 reported by A. Womack where the truncated Poisson and truncated power prior probabilities 
did not account for the number of models of a given size.


# BAS 1.7.5

## Features

Version 1.7.5 of the `BAS` package adds an internal function to count the number of models
that satisfy "hereditary" constraints.  This is used in the `force.heredity` option 
in `bas.lm` to reduce the number of models considered in the sampling process and should
reduce the memory requirements and speed up the sampling process.  This currently works only
for factors included in the model formula, but not with factors always included in the model
orwith other hereditaty constraints such as with polynomials. (the`force.heredity` option
does work with these other constraints).  This is a first step in reducing the number of models
aallocated in the sampling process.  Future updates will include other hereditary constraints.

* added hexagon sticker

* add copyright to source files to satisfy OpenSSF Best Practice


## Bug Fixes

* fixed (issue #89) reported as Error on CRAN Check page for compiling BAS under R-devel
with clang19.  Removed legacy definitions of `MACHEPS` and `MAXNUM` from Cephes
and replaced with `DLB_EPSILON` and `DBL_MAX` in `R`. Files in `src/`  `mconf.h` and `const.c` are no longer
used and will be removed from in the future.

* fixed (issue #87) prior inclusion probabilities using a Bernoulli prior other than 0.5
were incorrect if `include.always` was used to include some variables always.  
Added unit test in `test-priorprobs.R`



# BAS 1.7.3

* reverted back to code using `SETLENGTH` (issue #82) to address stack imbalance issues seen in interactive checks and not flagged in `R CMD check`.

# BAS 1.7.2

* added `method="AMCMC"` for `bas.lm` to use adaptive independent Metropolis Hastings for sampling
models.  With option `importance.sampling = TRUE` the adaptive independent proposal 
and be used for importance sampling with improved estimation of model probabilities and inclusion probabilities based on the Horivitz-Thompsom / Hajek estimator.

* added unit tests for link functions implemented in `family.c`

* fixed (issue #81) Removed legacy definitions of ‘PI’ and ‘Free’ and replaced with‘M_PI’ and ‘R_Free’ to comply with ‘STRICT_R_HEADERS’ prevent package removal on 9/23/2024

* fixed (issue #82) avoid SETLENGTH as non-API function when truncating vectors

# BAS 1.7.1

## Minor Improvements and Fixes

- Initialized vector `se`  via `memset` and `disp = 1.0` in  `fit_glm.c` (issue #72)

- Initialized variables in `hyp1f1.c` from `testthat` (issue #75) 

- Removed models that have zero prior probability in `bas.lm` and `bas.glm` (issue #74)

- Fixed error in `bayesglm.fit` to check arguments `x` or `y` for correct type before calling C  and added unit test (issue #67) 



# BAS 1.6.6

## New Features

* Added support for `Gamma` regression for `bas.glm`, with unit tests and 
  example  (Code contributed by @betsyberrson)
  



* added error if supplied initial model for the `bas.lm` sampling methods "MCMC" and "MCMC+BAS" had prior probability zero.  

* fixed printing problems as identified via [checks](https://cran.r-project.org/web/checks/check_results_BAS.html)

* fixed indexing error for `bas.lm` and `method = "MCMC+BAS"` as `bas.lm` using `method = "MCMC+BAS"` crashed with a segmentation fault if `bestmodel` is not NULL or the null model.  GitHub issue #69 

* fixed error in `predict.bas` with `se.fit=TRUE` if there is only one predictor. GitHub issue #68 reported by @AleCarminati
added unit test to `test-predict.R`

* Fixed error in `coef` for `bas.glm` objects when using a `betaprior` of class
  IC, including AIC and BIC Github issue #65

* Fixed error  when using `Jeffreys` prior in `bas.glm` with the 
`include.always` option and added unit test in `test-bas-glm.R`.  
 Github issue #61

* Fixed error for extracting coefficients from the median probability model
  when a formula is passed as an object rather than a literal, and added
  a unit test to `test-coefficients.R`  Github issues #39 and #56
  

# BAS 1.6.4

## Changes

* skipped test on CRAN that fails to show a warning in the non full rank case 
when `pivot=FALSE` for `bas.lm` as default uses pivoting and documentation 
indicates that `pivot=FALSE` should only be used in the full rank case so that
users should not encounter this issue in practice.  Users will continue to see 
a warning of NA's are returned, but should be aware that not all platforms may
produce a warning (such as M1mac).  Github issue #62

# BAS 1.6.3

## Changes

* Added checks and unit-tests to see if modelprior is of class 'prior' resolving Github Issue #57

* Removed `polevl.c`, `psi.c`  and `gamma.c` from Cephes as no longer used after switching to `R`'s internal functions


# BAS 1.6.2

* replaced deprecated `DOUBLE_EPS` with `DBL_EPSILON` for R 4.2.0 release (in two places) so restore on CRAN

# BAS 1.6.1

## Changes

* replaced deprecated `DOUBLE_EPS` with `DBL_EPSILON` for R 4.2.0 release

* fixed warnings from CRAN checks for under R devel  (use of | and  `if` with `class`)


* added a function `trCCH` that uses integration to compute the normalizing constant in the 
  Truncated Compound Confluent Hypergeometric distribution that provides the
  correct normalizing constant for Gordy (1998) and is more stable for large values 
  compared to the current `phi1` function.  This is now used in the `TCCH` prior for `bas.glm`.


* Rewrote `phi1` function to use direct numerical integration (`phi1_int`) when Wald statistic is large so that marginal likelihoods are not NA as suggested by Daniel Heeman and Alexander Ly (see below).  This should improve stability of estimates of Bayes Factors and model probabilities from `bas.glm` that used the `HyperTwo` function, including coefficient priors for `hyper.g.n()`, `robust()`, and `intrinsic()`.  Added additional unit tests.

* Added `thin` as an option for `bas.glm`

* added unit tests and examples to show the connections between the special 
 functions `trCCH`, `phi1`, `1F1` and `2F1`

## Bug Fixes

* added internal function for `phi1_int` when the original `HyperTwo` function returns NA [Issue #55](https://github.com/merliseclyde/BAS/issues/55)  See more details above.

* corrected the shrinkage estimate under the `CCH` prior that did not include
  terms involving the `beta` function.



# BAS 1.6.0

## Changes

* update FORTRAN code to be compliant with `USE_FC_LEN_T`  for character strings

## Bug Fixes 

* fixed warning in src code for `log_laplace_F21` which had an uninitialized variable 
leading to NaN being returned from `R` function `hypergeometric2F1`

# BAS 1.5.5

##  Changes

* Fixed WARNING under fedora-clang-devel. Added climate.dat file to package for
building vignette so that package does not violate CRAN's policy 
for accessing internet resources and is more permanent if file location/url 
changes locally.

* Fixed testthat errors under Solaris.  Default settings for `force.heredity` is
set back to FALSE in `bas.lm` and `bas.glm` so that methods work on all 
platforms.  For Solaris, users who wish to impose the `force.heredity` 
constraint may use the post-processing function.


# BAS 1.5.4

## Features

* Modified prior probabilities to adjust for the number of variables always
included when using include.always.  [Pull request #41](https://github.com/merliseclyde/BAS/pull/41) by Don van de Bergh.  [Issue #40](https://github.com/merliseclyde/BAS/issues/40)

## Bug Fixes 

* Fixed valgrind error in src/ZS_approx_null_np.c for invalid write noted in CRAN checks

* fixed function declaration type-mismatch and argument errors identified by LTO noted in CRAN checks

* Added `contrast=NULL` argument to `bas.lm` and `bas.glm` so that non-NULL contrasts do not
trigger warning in `model.matrix` as of R 3.6.0.  [Bug #44](https://github.com/merliseclyde/BAS/issues/44)

* Added check for sample size equal to zero due to subsetting or missing data
[Bug #37](https://github.com/merliseclyde/BAS/issues/37)

## Other 

* Put ORCID in quotes in author list (per R-dev changes)


#  BAS 1.5.3

## Bug Fixes  

Fixed errors identified on cran checks https://cran.r-project.org/web/checks/check_results_BAS.html

* initialize R2_m = 0.0 in lm_mcmcbas.c  (lead to NA's with clang on debian and fedora )

* switch to default of `pivot = TRUE` in `bas.lm`, adding `tol` as an argument to control tolerance in `cholregpovot` for improved stability across platforms with singular or nearly singular designs.

* valgrind messages: Conditional jump or move depends on uninitialized value(s). Initialize vectors allocated via R_alloc in lm_deterministic.c and glm_deterministic.c.

# BAS 1.5.2  

## Features

* Included an option `pivot=TRUE` in `bas.lm` to fit the models using a pivoted Cholesky decomposition to allow models that are rank-deficient.  [Enhancement #24](https://github.com/merliseclyde/BAS/issues/24) and [Bug #21](https://github.com/merliseclyde/BAS/issues/21).  Currently coefficients that are not-estimable are set to zero so that `predict` and other methods will work as before.  The vector `rank` is added to the output (see documentation for `bas.lm`) and the degrees of freedom methods that assume a uniform prior for obtaining estimates (AIC and BIC) are adjusted to use `rank` rather than `size`.  

* Added option `force.heredity=TRUE`to force lower order terms to be included if higher order terms are present (hierarchical constraint) for `method='MCMC'` and `method='BAS'` with `bas.lm` and `bas.glm`.  Updated Vignette to illustrate. [enhancement #19](https://github.com/merliseclyde/BAS/issues/19).  Checks to see if  _parents_ are included using `include.always` pass  [issue #26](https://github.com/merliseclyde/BAS/issues/26).

* Added option `drop.always.included` to `image.bas` so that variables that are always included may be excluded from the image. By default all are shown [enhancement #23](https://github.com/merliseclyde/BAS/issues/23)

* Added option `drop.always.included` and `subset` to `plot.bas` so that variables that are always included may be excluded from the plot showing the marginal posterior inclusion probabilities (`which=4`). By default all are shown [enhancement #23](https://github.com/merliseclyde/BAS/issues/23)

* update `fitted.bas` to use predict so that code covers both GLM and LM cases with `type='link'` or `type='response'`

* Updates to package for [CII Best Practices Badge](https://bestpractices.coreinfrastructure.org/projects/2055)  certification

* Added [Code Coverage](https://app.codecov.io/gh/merliseclyde/BAS) support and more extensive tests using `test_that`.

## Bugs

* fixed [issue #36](https://github.com/merliseclyde/BAS/issues/36) Errors in prior = "ZS-null" when R2 is not finite or out of range due to model being not full rank. Change  in `gexpectations` function in file `bayesreg.c`

* fixed  [issue #35](https://github.com/merliseclyde/BAS/issues/35) for `method="MCMC+BAS"` in `bas.glm`  in `glm_mcmcbas.c` when no values are provided for `MCMC.iterations` or `n.models` and defaults are used.  Added unit test in `test-bas-glm.R`

* fixed  [issue #34](https://github.com/merliseclyde/BAS/issues/34) for `bas.glm` where variables in `include.always` had marginal inclusion probabilities that were incorrect.  Added unit test in `test-bas-glm.R`

* fixed [issue #33](https://github.com/merliseclyde/BAS/issues/33)  for Jeffreys prior where marginal inclusion probabilities were not renormalized after dropping intercept model 

* fixed [issue #32](https://github.com/merliseclyde/BAS/issues/32) 
to allow vectorization for `phi1` function in R/cch.R
and added unit test to "tests/testthat/test-special-functions.R"

* fixed  [issue #31](https://github.com/merliseclyde/BAS/issues/30) to coerce `g` to be a REAL for `g.prior` prior and `IC.prior` in `bas.glm`; added unit-test "tests/testthat/test-bas-glm.R"

* fixed  [issue #30](https://github.com/merliseclyde/BAS/issues/30) added n as hyper-parameter if NULL and coerced to be a REAL for `intrinsic` prior in `bas.glm`; added unit-test

* fixed  [issue #29](https://github.com/merliseclyde/BAS/issues/29) added n as hyper-parameter if NULL and coerced to be a REAL for `beta.prime` prior in `bas.glm`; added unit-test

* fixed  [issue #28](https://github.com/merliseclyde/BAS/issues/28)  fixed length of MCMC estimates of marginal inclusion probabilities; added unit-test


* fixed  [issue #27](https://github.com/merliseclyde/BAS/issues/27) where expected shrinkage with the JZS prior was greater than 1.  Added unit test.

* fixed output `include.always` to include the intercept [issue #26](https://github.com/merliseclyde/BAS/issues/26) always so that `drop.always.included = TRUE` drops the intercept and any other variables that are forced in.    `include.always` and `force.heredity=TRUE` can now be used together with `method="BAS"`.

* added warning if marginal likelihoods/posterior probabilities are NA with default model fitting method with suggestion that models be rerun with `pivot = TRUE`.  This uses a modified Cholesky decomposition with pivoting so that if the model is rank deficient or nearly singular the dimensionality is reduced.  [Bug #21](https://github.com/merliseclyde/BAS/issues/21).   

* corrected count for first model with `method='MCMC'` which lead to potential model with 0 probability and errors in `image`.

* coerced predicted values to be a vector under BMA (was a matrix)

* fixed `size` with using `method=deterministic` in `bas.glm` (was not updated) 

* fixed problem in `confint` with `horizontal=TRUE` when intervals are point mass at zero.

## Other

*  suppress `warning` when sampling probabilities are 1 or 0 and the number of models is decremented  
[Issue #25](https://github.com/merliseclyde/BAS/issues/25)

* changed `force.heredity.bas` to  re-normalize the prior probabilities  rather than to use a new prior probability based on heredity constraints.  For future,  add new priors for models based on heredity.  See comment on  [issue #26](https://github.com/merliseclyde/BAS/issues/26).

* Changed License to GPL 3.0

# BAS 1.5.1  June 6, 2018

## Features

* added S3 method `variable.names` to extract variable names in the highest probability model, median probability
model, and best probability model for objects created by `predict`.

## Bugs

* Fixed incorrect documentation in `predict.basglm` which had that  `type = "link"` was the default for prediction [issue #18](https://github.com/merliseclyde/BAS/issues/18)

# BAS 1.5.0  May 2, 2018

## Features

* add na.action for handling NA's for predict methods 
[issue #10]( https://github.com/merliseclyde/BAS/issues/10)

* added `include.always` as new argument to `bas.lm`.  This allows a formula to specify which terms should always be included in all models.  By default the intercept is always included.

* added a section to the vignette to illustrate weighted regression and the 
`force.heredity.bas` function to group levels of a factor so that they enter 
or leave the model together.



## Bugs

* fixed problem if there is only one model for `image` function;  
github [issue #11](https://github.com/merliseclyde/BAS/issues/11)

* fixed error in `bas.lm` with non-equal weights where R2 was incorrect.
 [issue #17](https://github.com/merliseclyde/BAS/issues/17)
## Deprecated 
 
* deprecate the `predict` argument in `predict.bas`, `predict.basglm` and internal functions as it is not utilized


#  BAS 1.4.9 March 24, 2018

## Bugs

* fixed bug in `confint.coef.bas` when parm is a character string
* added parentheses in betafamily.c line 382 as indicated in CRAN check for R devel
 
## Features

* added option to determine k for `Bayes.outlier` if prior 
probability of no outliers is provided

#  BAS 1.4.8 March 10, 2018

## Bugs 

* fixed issue with scoping in eval of data in `predict.bas` if dataname is defined in local env.

* fixed issue 10 in github (predict for estimator='BPM'
failed  if there were NA's in the X data.  Delete NA's
before finding the closest model.

* fixed bug in 'JZS' prior - merged pull request #12 from vandenman/master

* fixed bug in bas.glm when default betaprior (CCH) is used and inputs were INTEGER instead of REAL

* removed warning with use of 'ZS-null' for backwards compatibility

## Features added

* updated print.bas to reflect changes in print.lm

* Added Bayes.outlier function to calculate posterior probabilities of outliers using the method from 
Chaloner & Brant for linear models.

#  BAS 1.4.7 October 22, 2017

## Updates

* Added new method for `bas.lm` to obtain marginal likelihoods with the Zellner-Siow Priors for "prior= 'JZS' using QUADPATH routines for numerical integration.  The optional hyper parameter alpha may now be used to adjust the scaling of the ZS prior where g ~ G(1/2, alpha*n/2) as in the `BayesFactor` package of Morey, with a default of alpha=1 corresponding to the ZS prior used in Liang et al (2008).  This also uses more stable evaluations of log(1 + x) to prevent underflow/overflow.

* Priors `ZS-full` for bas.lm is planned to be deprecated.  

* replaced math functions to use portable C code from Rmath and consolidated header files

#  BAS 1.4.6 May 24, 2017

## Updates

*  Added force.heredity.interaction function to allow higher order interactions to be included only if their "parents" or lower order interactions or main effects were included.   Currently tested with two way interactions.  This is implemented post-sampling; future  updates will add this at the sampling stage which will reduce memory usage and sampling times by reducing the number of models under consideration.

## Bugs

* Fixed unprotected ANS in C code in glm_sampleworep.c and sampleworep.c after call to PutRNGstate and possible stack imbalance in glm_mcmc.

* Fixed problem with predict for estimator=BPM when newdata was one row 


#  BAS 1.4.5 March 28, 2017

## Bugs

* Fixed non-conformable error with `predict` when new data was from a dataframe with one row.

* Fixed problem with missing weights for prediction using the median probability model with no new data.

#  BAS 1.4.4 March 14, 2017

## Updates 

* Extract coefficient summaries, credible intervals and plots for the `HPM` and ` MPM` in addition to the default `BMA` by adding a new `estimator` argument to the `coef` function. The new `n.models` argument to `coef` provides summaries based on the top `n.models` highest probability models to reduce computation time. 'n.models = 1' is equivalent to the highest probability model.

* use of newdata that is a vector is now deprecated for predict.bas; newdata must be a dataframe or missing, in which case fitted values based on the dataframe used in fitting is used

* factor levels are handled as in `lm` or `glm` for prediction when there may be only level of a factor in the newdata

## Bugs

* fixed issue for prediction when newdata has just one row

* fixed missing id in plot.bas for which=3

#  BAS 1.4.3  February 18, 2017

## Updates

* Register symbols for foreign function calls
* bin2int is now deprecated
* fixed default MCMC.iteration in `bas.lm` to agree with documentation
* updated vignette to include more examples, outlier detection, and finding the best predictive probability model
* set a flag for MCMC sampling `renormalize` that selects whether the Monte Carlo frequencies are used to estimate posterior model and marginal inclusion probabilities (default `renormalize = FALSE`) or that marginal likelihoods time prior probabilities that are renormalized to sum to 1 are used.  (the latter is the only option for the other methods); new slots for probne0.MCMC, probne0.RN, postprobs.RN and postprobs.MCMC.

## Bug fixes

 *  fixed problem with prior.bic, robust, and hyper.g.n where default had missing n that was not set in hyperparameters
 * fixed error in predict and plot for GLMs when family is provided as a function
 

# BAS 1.4.2   October 12, 2016

## Updates

* added df to the object returned by bas.glm to simplify `coefficients` function.

## Bug Fixes
* corrected expected value of shrinkage for intrinsic, hyper-g/n and TCCH priors for glms

# BAS 1.4.1   September 17, 2016

## Bug Fixes

* the modification in 1.4.0 to automatically handle NA's led to
  errors if the response was transformed as part of the formula; 
  this is fixed 

## Features
* added subset argument to `bas.lm` and `bas.glm`

# BAS 1.4.0   August 25, 2016

## New features

* added `na.action` for `bas.lm` and `bas.glm` to omit missing data.
* new function to plot credible intervals created by `confint.pred.bas` or `confint.coef.bas`.   See the help files for an example or the vignette.
* added `se.fit` option in `predict.basglm`.
* Added `testBF` as a `betaprior` option for `bas.glm` to implement Bayes Factors based on the likelihood ratio statistic's distribution for GLMs.
* DOI for this version is http://dx.doi.org/10.5281/zenodo.60948


# BAS 1.3.0   July 15, 2016

## New Features

A vignette has been added at long last!  This illustrates several of the new features in `BAS` such as
  
* new functions for computing credible intervals for fitted and predicted values  `confint.pred.bas()`
* new function for adding credible intervals for coefficients  `confint.coef.bas()` 
* added posterior standard deviations for fitted values and predicted values in  `predict.bas()`
  


## Deprecation 
* deprecated use of `type` to specify estimator in fitted.bas	and replaced with `estimator` so that `predict()` and `fitted()` are compatible with other S3 methods. 
* updated functions to be of class `bas` to avoid NAMESPACE conflicts with  other libraries
	

# BAS 1.2.2 June 29, 2016

## New Features
* added option to find "Best Predictive Model" or "BPM" for `fitted.bas` or `predict.bas`
* added local Empirical Bayes prior and fixed g-prior for `bas.glm`
* added `diagnostic()` function for checking convergence of `bas` objects created with `method = "MCMC"`"
* added truncated power prior as in Yang, Wainwright & Jordan (2016)

##	Minor Changes

* bug fix in `plot.bas` that appears with Sweave
* bug fix in `coef.bma` when there is just one predictor
	
	

# BAS 1.2.1  April 16, 2016
* bug fix for method="MCMC" with truncated prior distributions
	where MH ratio was incorrect allowing models with 0 probability to
	be sampled.
* fixed error in Zellner-Siow prior (ZS-null) when n=p+1 or
	saturated model  where log marginal likelihood should be 0 

# BAS 1.2.0  April 11, 2016
* removed unsafe code where Rbestmarg (input) was being
	overwritten in .Call which would end up in corruption of the
	constant pool of the byte-code  (Thanks to Tomas Kalibera for
	catching this!)
* fixed issue with dimensions for use with Simple Linear Regression

# BAS 1.1.0   March 31, 2016

## New Features
* added truncated Beta-Binomial prior and truncated Poisson (works
	only with MCMC currently)
* improved code for finding fitted values under the Median 
* deprecated method = "AMCMC" and issue warning message

## Minor Changes
* Changed S3 method for plot and image to use class `bas` rather than
	 `bma` to avoid name conflicts with other packages

# BAS 1.09
	- added weights for linear models
	- switched LINPACK calls in bayesreg to LAPACK finally should be
	faster
	- fixed bug in intercept calculation for glms
	- fixed inclusion probabilities to be a vector in the global EB
	methods for linear models
# BAS 1.08
	- added intrinsic prior for GLMs
	- fixed problems for linear models for p > n and R2 not correct
# BAS 1.07
	- added phi1 function from Gordy (1998)  confluent hypergeometric
	function of two variables  also known as one of the Horn
	hypergeometric functions or Humbert's phi1
	- added Jeffrey's prior on g
	- added the general tCCH prior and special cases of the hyper-g/n.
	- TODO check shrinkage functions for all	
# BAS 1.06
	- new improved Laplace approximation for hypergeometric1F1
	- added class basglm for predict
	- predict function now handles glm output
	- added dataframe option for newdata in predict.bas and predict.basglm
	- renamed coefficients in output to be 'mle' in bas.lm to be consistent across
	lm and glm versions so that predict methods can handle both
	cases.  (This may lead to errors in other external code that
	expects object$ols or object$coefficients)
	- fixed bug with initprobs that did not include an intercept for bas.lm
	
# BAS 1.05
	- added thinning option for MCMC method for bas.lm
	- returned posterior expected shrinkage for bas.glm
	- added option for initprobs = "marg-eplogp" for using marginal
	SLR models to create starting probabilities or order variables
	especially for p > n case
	- added standalone function for hypergeometric1F1 using Cephes
	library and a Laplace approximation
	-Added class "BAS" so that predict and fitted functions (S3
	methods) are not masked by functions in the BVS package: to do
	modify the rest of the S3 methods.
	
# BAS 1.04

	- added bas.glm for model averaging/section using mixture of g-priors for
	GLMs.  Currently limited to Logistic Regression
	- added Poisson family for glm.fit

# BAS 1.0	
	- cleaned up  MCMC method code
	
# BAS 0.93

	- removed internal print statements in bayesglm.c
	- Bug fixes in AMCMC algorithm

# BAS 0.92

	- fixed glm-fit.R  so that hyper parameter for BIC is numeric

# BAS 0.91

	- added new AMCMC algorithm

# BAS 0.91

	- bug fix in bayes.glm

# BAS 0.90

	- added C routines for fitting glms

# BAS 0.85

	- fixed problem with duplicate models if n.models was > 2^(p-1) by
   restricting n.models

	- save original X as part of object so that fitted.bma gives the
   correct fitted values (broken in version 0.80)
 
# BAS 0.80

	- Added `hypergeometric2F1` function that is callable by R
	- centered X's in bas.lm so that the intercept has the correct
  shrinkage
	- changed `predict.bma` to center newdata using the mean(X)
	- Added new Adaptive MCMC option (method = "AMCMC")  (this is not
  stable at this point)

# BAS 0.7

	-Allowed pruning of model tree to eliminate rejected models
 
# BAS 0.6

	- Added MCMC option to create starting values for BAS (`method = "MCMC+BAS"`)

# BAS 0.5

	-Cleaned up all .Call routines so that all objects are duplicated or
 allocated within code

# BAS 0.45

	- fixed ch2inv that prevented building on Windows in bayes glm_fit

# BAS 0.4

	- fixed FORTRAN calls to use F77_NAME macro 
	- changed  allocation of objects for .Call to prevent some objects from being overwritten.  
  
# BAS 0.3

	- fixed EB.global function to include prior probabilities on models
	- fixed update function 

# BAS 0.2

	- fixed predict.bma to allow newdata to be a matrix or vector with the
  column of ones for the intercept optionally included.
	- fixed help file for predict 
	- added modelprior argument to bas.lm so that users may now use the
	beta-binomial prior distribution on model size in addition to the
	default uniform distribution
	- added functions uniform(), beta-binomial() and Bernoulli() to create
	model prior objects
	- added a vector of user specified initial probabilities as an option for
	argument initprobs in bas.lm and removed the separate argument user.prob

