# Splitting the AMCMC draft into three papers (2026-12-18)

`amcmc/amcmc.Rnw` (35 pages) was trying to be three papers. It stays as the
master copy until Paper 2 is trimmed; Paper 1 now lives in `coupling/`.

| Paper | Journal | Directory | One-line claim |
|---|---|---|---|
| 1. Coupled Bernoulli proposals and defensive mixtures | Biometrika (short regular paper; Miscellanea if cut to ~10 pp) | `coupling/coupling.Rnw` | ASI, MC³, SSVS and the independence sampler are couplings; the coupled *dependent* proposal is q-reversible; a mixture is never much worse than its best component; the x2/x3 pair shows why it matters |
| 2. CABS at scale: the hybrid sampler | JCGS | `amcmc/amcmc.Rnw` (to be trimmed) | Learning dependent proposals cheaply (rank-one Cholesky, shrinkage, schedule, local moves, several chains, the hybrid for large p), and the empirical case at equal CPU time; software in BAS |
| 3. Finite-population and importance-sampling estimators for BMA | TBD (JASA T&M / Bayesian Analysis?) | `bfps/` (to create, from `tools/notes/BFPS.tex`) | HT, Basu and BFPS estimators with samples from a learned q (MCMC+BAS, AMCMC-IS, i.i.d. draws from q) |

## Where each part of `amcmc.Rnw` goes (line numbers as of d35d4da1)

| Lines | Section | Paper 1 | Paper 2 | Notes |
|---|---|---|---|---|
| 127–204 | Abstract, author note | new abstract | rewrite | |
| 206–364 | Introduction | condense, lead with the pair | condense, lead with scale | Contributions split between the two |
| 365–422 | Dependent-Bernoulli proposals; efficiency (IAT) | ✓ | short recap | |
| 423–700 | Coupled proposals (3.1–3.4) | ✓ (core) | cite Paper 1; one paragraph | |
| 701–739 | Exact proposals, Lemma (independent flips) | ✓ | cite | |
| 740–752 | Independence sampler (rate 1/w*) | ✓ | cite | |
| 753–827 | Defensive mixtures (Prop.) | ✓ (core) | cite; justifies `local` | |
| 828–898 | Dependent blocks (B⁻² gap) | ✓ | cite | |
| 899–926 | ESJD is not efficiency; random ζ | ✓ (may cut) | | |
| 927–1045 | Adaptation, ergodicity, moment matching | ergodicity prop. + one remark | ✓ full | |
| 1046–1089 | Learning the conditionals (linear vs logistic) | | ✓ | |
| 1090–1149 | Recursive regressions, the q definition | ✓ (definition only) | ✓ | Paper 1 owns the notation |
| 1150–1400 | Shrinkage, self-reinforcement, centring, order, rank-1 updates, cost | | ✓ | |
| 1401–1551 | Exact comparisons, p = 8 (Table: exact) | ✓ | | |
| 1552–1658 | The x2/x3 pair, exact | ✓ (key example) | | |
| 1659–1769 | Linear or logistic conditionals | | ✓ | |
| 1770–1991 | The adaptive samplers (R prototype studies) | | ✓ (or supplement) | |
| 1992–2247 | Efficiency measures, designs, tier 1 | small tier 1 table (optional) | ✓ | |
| 2248–2547 | Tier 2 | | ✓ | |
| 2548–2699 | Prior choice and difficulty | | ✓ (or supplement) | |
| 2700–2721 | Discussion | new | rewrite | |
| — | The hybrid (`active`) | one sentence | **to write**: active set, ridge 64·active, relative clamp, local 0.1 | Nearly absent from the draft |
| — | YWJ p = 500 (ρ 0.6) | the pair case + defensive runs | all 8 cases, long runs | ρ 0.9 → supplement (trapping) |
| — | Local moves and the adaptation-bias evidence | as defensive mixture | ✓ defaults and evidence (NEWS.md) | |
| — | Reference methodology | note on ADS IAT | ✓ long/many chains, inverse-variance weighting | |
| — | BFPS / IS / i.i.d. from q | | | Paper 3 (`tools/notes/BFPS.tex`, `bfps-models.R`) |

## Gaps by paper

**Paper 1**
- Rewrite the introduction (todo in the file) and the abstract numbers.
- Section "The adaptive sampler in brief" (one page; todo).
- Section "The example at p = 500": from `~/bas-bench/night/defmix` (queued 2026-12-17).
- Citation for the Dirichlet-form comparison of asymptotic variances (todo).
- Optional theory: is the antithetic rule Peskun-optimal among coupling rules when q = π is dependent?
- Check the bib entries marked CHECK (Lindvall, Hoeffding, Fréchet, Hammersley–Morton, Neal, Hesterberg).

**Paper 2**
- Write the hybrid section; remove or summarize what moved to Paper 1 and cite it.
- Tier 1 and tier 2 with the current build and Accelerate: `~/bas-bench/night/tier1`, `tier2` (queued 2026-12-17).
- YWJ ρ 0.6 long runs at the current hybrid default: `~/bas-bench/night/longdef` (queued).
- Real p ≈ 100 cases (`active = 25` results in NEWS.md), PCR once the filter is chosen.
- Reference chains weighted by between-chain variance (no new runs).
- Families of conditionals (Section "Linear or logistic conditionals"): add Schäfer and Chopin's (2013, arXiv v4 Sec. 5.4) other families and why they were set aside. The quadratic exponential q ∝ exp(γ'Aγ) has no tractable normalizing constant or sequential conditionals, so it can be neither sampled nor evaluated. The thresholded normal can be sampled but not evaluated. The Bahadur-type additive model can be negative. Contrast the fitting cost: logistic is Newton–Raphson per conditional (warm starts, sparsity, ridge ε), linear recursive regressions are closed form with rank-one updates. Clamping [δ, 1−δ] is needed for any family, to bound w* (uniform ergodicity), not only for validity.

**Paper 3**
- Start from `tools/notes/BFPS.tex` and `bfps-models.R`; i.i.d. sampling from the learned q against ASI/CABS on tier 1 (not yet run).

## Overnight runs queued 2026-12-17 (`~/bas-bench/night.sh`, BAS d35d4da1 in `lib-night`)

- A (Paper 1): hybrid with `local` 0, 0.1, 0.3, 0.5, 0.7, 0.9 (ASI moves) vs ASI; the pair case, 50 reps at 2^16 and 2^18; the other 7 ρ 0.6 cases, 10 reps at 2^16.
- B (Paper 2): hybrid default vs ASI, 2^18 and 2^20, 8 ρ 0.6 cases, 10 reps.
- C (Paper 2): tier 1 (10 cores) and tier 2 (8 cores, references from tier2-v2), methods MCMC, MCMC+BAS-dep, AMCMC, AMCMC-l0, ASI.
