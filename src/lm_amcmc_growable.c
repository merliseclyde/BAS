// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

/* Importance sampling with a defensive mixture (Hesterberg 1995): the
   draws come from (1 - a) q + a q_def, q the frozen dependent proposal, so
   that the weights pi / q of the models that q nearly excludes are bounded
   by pi / (a q_def).  q_def is either the same dependent proposal with its
   conditionals bounded by a larger delta' (flattened: heavier tails, the
   dependence kept), or with delta' = 0 the independent-Bernoulli proposal
   with the same means, q_ind.  The log probabilities of the model x (vars
   order) under q_ind, under the dependent proposal with bound delta, and
   under the mixture: */
/* the log prior of a model, -Inf if it breaks heredity (force.heredity:
   AMCMC's proposals do not move whole terms, so the models they propose
   that break it are rejected) */
static double amc_logprior(int *model, int pm, int p, SEXP modelprior, int noInclusionIs1,
                           SEXP Rparents) {
  if (!heredity_ok(model, Rparents)) return R_NegInf;
  return compute_prior_probs(model, pm, p, modelprior, noInclusionIs1);
}

/* the log posterior (log marginal likelihood + log prior) of a model for
   the PARNI moves of the burnin: from the table of models if there, else
   fitted and added to the table (not stored as a model of the output);
   -Inf with prior probability 0 */
static double amc_logpost_eval(int *model, int pm, int p, int it, model_cache *cache,
                               struct Var *vars, SEXP modelprior, int noInclusionIs1,
                               SEXP Rparents, XtXmat *XtX, double *XtY, double *XtYwork,
                               double *XtXwork, double yty, double SSY, int pivot,
                               double tol, double alpha, int imethod, double RSquareFull,
                               int nobs) {
  double lp = amc_logprior(model, pm, p, modelprior, noInclusionIs1, Rparents);
  if (lp == R_NegInf) return R_NegInf;
  double lm, shr, mse;
  int cw, rk;
  if (model_cache_lookup(cache, model, vars, &lm, &cw)) return lm + lp;
  SEXP Rmodel_m = PROTECT(allocVector(INTSXP, pm));
  SEXP Rcoef_m = PROTECT(NEW_NUMERIC(pm));
  SEXP Rse_m = PROTECT(NEW_NUMERIC(pm));
  int *model_m = GetModel_m(Rmodel_m, model, p);
  lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pm, p,
                  nobs, it, &mse, &rk, pivot, tol, alpha, imethod, RSquareFull, &lm, &shr);
  UNPROTECT(3);
  model_cache_insert(cache, model, vars, lm);
  return lm + lp;
}

/* PARNI's logit with epsilon and its inverse (lm_parni.c) */
static double amc_logit_e(double x, double e) {
  if (x > 1.0 - 2.0 * e) x = 1.0 - 2.0 * e;
  if (x < 2.0 * e) x = 2.0 * e;
  return log(x - e) - log(1.0 - x - e);
}
static double amc_inv_logit_e(double y, double e) {
  return e + (1.0 - 2.0 * e) / (1.0 + exp(-y));
}

static double amc_logq_ind(const double *x, const double *pr, int n) {
  double lq = 0.0;
  for (int i = 0; i < n; i++) lq += (x[i] == 1.0) ? log(pr[i]) : log1p(-pr[i]);
  return lq;
}

static double amc_logq_dep(double *x, int n, double *pr, double *Cov, double delta) {
  double lq = 0.0;
  for (int i = 0; i < n; i++) {
    double cp = cond_prob(x, i, n, pr, Cov, delta);
    lq += (x[i] == 1.0) ? log(cp) : log1p(-cp);
  }
  return lq;
}

/* log((1 - a) exp(ld) + a exp(li)); exactly ld when a = 0 */
static double amc_logq_mix(double ld, double li, double a) {
  double u = ld + log1p(-a), v = li + log(a), mx = fmax2(u, v);
  return mx + log(exp(u - mx) + exp(v - mx));
}


/* batched adaptation (amcmc.control$batch = B > 1): the proposal of chain
   `chain` (object ob: the chain's own in the burnin, the shared one after)
   is fixed between flushes, so the conditionals of the chain's current
   model, and its log q, are kept (ch_acur, ch_lq) until the proposal
   changes (q_ver).  Computes them if they are not current; returns log q. */
/* the hybrid proposal: the active set A, the variables with the largest
   means mu (at least atol, at most kmax), first in the order ord (within A
   the most certain first, amc_order), then the others by decreasing mean;
   inA flags its members.  Work: idx, tord (n ints), w, tmu (n doubles) */
static int amc_select_active(const double *mu, int n, int kmax, double atol, int *Alist,
                             int *inA, int *ord, int *idx, int *tord, double *w,
                             double *tmu) {
  int kA = 0;
  for (int i = 0; i < n; i++) { w[i] = mu[i]; idx[i] = i; inA[i] = 0; }
  revsort(w, idx, n);
  while (kA < kmax && w[kA] >= atol) kA++;
  for (int a = 0; a < kA; a++) { Alist[a] = idx[a]; inA[idx[a]] = 1; }
  if (kA > 0) {
    for (int a = 0; a < kA; a++) tmu[a] = mu[Alist[a]];
    amc_order(tmu, tord, kA, w);
    for (int a = 0; a < kA; a++) ord[a] = Alist[tord[a]];
  }
  for (int i = kA; i < n; i++) ord[i] = idx[i];
  return kA;
}

/* the hybrid: R = chol(k I + S_A[ord, ord]) for the first kd positions of
   the order (the active set), S_A its sums of squares (kmax x kmax, indexed
   by the position in A, posA); leading dimension of R n */
static void amc_refactor_A(double *R, const double *SA, int kmax, const int *posA,
                           const int *ord, int n, int kd, double k) {
  int info = 0;
  if (kd <= 0) return;
  for (int c = 0; c < kd; c++) {
    for (int r = 0; r < kd; r++)
      R[(size_t) c * n + r] = (r <= c) ?
        SA[(size_t) posA[ord[c]] * kmax + posA[ord[r]]] : 0.0;
    R[(size_t) c * n + c] += k;
  }
  F77_NAME(dpotrf)("U", &kd, R, &n, &info FCONE);
}

static double amc_current_lq(int chain, int ob, const double *x, const double *mq,
                             const double *R, const int *ord, int n, int kdep, double delta,
                             double rel, double *ch_acur, double *ch_lq, int *ch_obj, int *ch_ver,
                             const int *q_ver, double *zw, amc_hered *H) {
  double *ac = ch_acur + (size_t) chain * n;
  if (ch_obj[chain] != ob || ch_ver[chain] != q_ver[ob]) {
    amc_conditionals(x, mq, R, ord, n, kdep, delta, rel, ac, zw, H);
    ch_lq[chain] = amc_logq_blocks(x, ord, ac, n);
    ch_obj[chain] = ob; ch_ver[chain] = q_ver[ob];
  }
  return ch_lq[chain];
}

// [[register]]
SEXP amcmc_grow(SEXP Y, SEXP X, SEXP Rweights, SEXP Rprobinit, SEXP RnModels,
              SEXP incint, SEXP Ralpha, SEXP method, SEXP modelprior, SEXP Rupdate,
              SEXP Rbestmodel, SEXP Rcontrol, SEXP BURNIN_Iterations,
              SEXP MCMC_Iterations, SEXP LAMBDA, SEXP DELTA,
              SEXP Rthin, SEXP Rparents, SEXP Rpivot, SEXP Rtol, SEXP RIS, SEXP Rexpand, SEXP RnModelsMax,
              SEXP TRAIN_Iterations, SEXP Rdrop, SEXP RcacheMB)
{
  /* AMCMC: the adaptive Metropolis-Hastings sampler with the coupled
     dependent-Bernoulli proposal (Algorithm 2 of the AMCMC paper,
     tools/papers/amcmc), which starts as a product proposal and learns the
     dependence between the indicators; a burnin and training iterations,
     whose models are kept but not counted, then the MCMC_Iterations */
  int burn = INTEGER(BURNIN_Iterations)[0], ntrain = INTEGER(TRAIN_Iterations)[0];
  int Bt = burn + ntrain;

  int nModels0 = INTEGER(RnModels)[0];  // initial guess on number of models to return
  int nModels = initial_nModels(nModels0);
  int nModelsMax = INTEGER(RnModelsMax)[0];  // maximum number of unique models to store
  int *counts;
  
  double expand = REAL(Rexpand)[0]; // increase to grow vectors 
  
  // allocate return objects
  int nProtected = 0;
  
  SEXP ANS = PROTECT(allocVector(VECSXP, 21)); ++nProtected;
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 21)); ++nProtected;
  
  SEXP Rprobs = duplicate(Rprobinit); 
  SET_VECTOR_ELT(ANS, 0, Rprobs);
  SET_STRING_ELT(ANS_names, 0, mkChar("probne0"));
  
  SEXP modelspace = allocVector(VECSXP, nModels); 
  SET_VECTOR_ELT(ANS, 1, modelspace);
  SET_STRING_ELT(ANS_names, 1, mkChar("which"));
  
  SEXP Rlogmarg = allocVector(REALSXP, nModels); 
  memset(REAL(Rlogmarg), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 2, Rlogmarg);
  SET_STRING_ELT(ANS_names, 2, mkChar("logmarg"));
  
  SEXP modelprobs = allocVector(REALSXP, nModels);  
  memset(REAL(modelprobs), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 3, modelprobs);
  SET_STRING_ELT(ANS_names, 3, mkChar("postprobs"));
  
  SEXP priorprobs = allocVector(REALSXP, nModels); 
  for (int i_ = 0; i_ < nModels; i_++) REAL(priorprobs)[i_] = R_NegInf;  /* log prior: -Inf (probability 0) for slots not filled */
  SET_VECTOR_ELT(ANS, 4, priorprobs);
  SET_STRING_ELT(ANS_names, 4, mkChar("priorprobs"));
  
  SEXP sampleprobs = allocVector(REALSXP, nModels); 
  memset(REAL(sampleprobs), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 5, sampleprobs);
  SET_STRING_ELT(ANS_names, 5, mkChar("sampleprobs"));
  
  SEXP mse = allocVector(REALSXP, nModels); 
  memset(REAL(mse), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 6, mse);
  SET_STRING_ELT(ANS_names, 6, mkChar("mse"));
  
  SEXP beta = allocVector(VECSXP, nModels); 
  SET_VECTOR_ELT(ANS, 7, beta);
  SET_STRING_ELT(ANS_names, 7, mkChar("mle"));
  
  SEXP se = allocVector(VECSXP, nModels);
  SET_VECTOR_ELT(ANS, 8, se);
  SET_STRING_ELT(ANS_names, 8, mkChar("mle.se"));
  
  SEXP shrinkage = allocVector(REALSXP, nModels); 
  memset(REAL(shrinkage), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 9, shrinkage);
  SET_STRING_ELT(ANS_names, 9, mkChar("shrinkage"));
  
  SEXP modeldim =  allocVector(INTSXP, nModels); 
  memset(INTEGER(modeldim), 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 10, modeldim);
  SET_STRING_ELT(ANS_names, 10, mkChar("size"));
  
  SEXP R2 = allocVector(REALSXP, nModels); 
  memset(REAL(R2), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 11, R2);
  SET_STRING_ELT(ANS_names, 11, mkChar("R2"));
  
  SEXP rank = allocVector(INTSXP, nModels); 
  memset(INTEGER(rank), 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 12, rank);
  SET_STRING_ELT(ANS_names, 12, mkChar("rank"));
  
  SEXP Rcounts =  allocVector(INTSXP, nModels); 
  counts = INTEGER(Rcounts);
  memset(counts, 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 13, Rcounts);
  SET_STRING_ELT(ANS_names, 13, mkChar("freq"));
  
  SEXP MCMCprobs= duplicate(Rprobinit);
  SET_VECTOR_ELT(ANS, 14, MCMCprobs);
  SET_STRING_ELT(ANS_names, 14, mkChar("probne0.MCMC"));
  
  SEXP NumUnique = allocVector(INTSXP, 1); 
  SET_VECTOR_ELT(ANS, 15, NumUnique);
  SET_STRING_ELT(ANS_names, 15, mkChar("n.Unique"));
  /* set at the end: the estimators of importance sampling (see
     compute_FPS_estimates()) */
  SET_STRING_ELT(ANS_names, 16, mkChar("postprobs.bma"));
  SET_STRING_ELT(ANS_names, 17, mkChar("logC"));
  SET_STRING_ELT(ANS_names, 18, mkChar("missing.mass"));
  SET_STRING_ELT(ANS_names, 19, mkChar("Pq"));
  SET_STRING_ELT(ANS_names, 20, mkChar("probne0.RB"));

  
  setAttrib(ANS, R_NamesSymbol, ANS_names);
  
  int pivot = LOGICAL(Rpivot)[0];
  double tol = REAL(Rtol)[0];

  SEXP RXwork = PROTECT(duplicate(X)); nProtected++;
  SEXP RYwork = PROTECT(duplicate(Y)); nProtected++;

  double *Xwork, *Ywork, *wts, *probs, shrinkage_m,
    mse_m, MH = 0.0, logprior_m = 0.0,
    R2_m, RSquareFull, logmarg_m, postold, postnew;

  double *Cov = NULL, *marg_probs;
  int i, m, n, pmodel_old, *model_m, *bestmodel, rank_m;
  int mcurrent, n_sure;
  /* 0 for the adaptive Metropolis-Hastings sampler; otherwise importance
     sampling with the estimator 1 HT, 2 HH, 4 - 7 BFPS (see
     compute_FPS_estimates()) after the burnin and training, from the
     proposal frozen at their end */
  int estimator = INTEGER(RIS)[0];
  bool IS = estimator > 0;
  /* sums over the draws after burnin of the conditional probabilities of
     the frozen proposal, whose means estimate its marginals
     P_q(gamma_j = 1) (importance sampling) */
  double *Pq = NULL;

  //get dimensions of all variables
  int nobs = LENGTH(Y);
  int p = INTEGER(getAttrib(X,R_DimSymbol))[1];
  double lambda = REAL(LAMBDA)[0];
  double delta = REAL(DELTA)[0];
  double alpha = REAL(Ralpha)[0];
  int thin = INTEGER(Rthin)[0];
  int nMCMC = INTEGER(MCMC_Iterations)[0];
  /* the settings of the coupled proposal (amcmc.control in bas.lm):
     zeta, the weight of the antithetic coupling; eps, the probability of a
     draw from q itself (the independence proposal); forget, halve the
     weight of the draws so far at t = 2^m; reorder, the fraction of the
     adaptive iterations in which the variables are reordered; RB, in the
     burnin the mean of the proposal averages the Rao-Blackwellized
     conditional probabilities of the current model rather than its
     indicators (as ASI) */
  double zeta = REAL(Rcontrol)[0], eps = REAL(Rcontrol)[1];
  int forget = (int) REAL(Rcontrol)[2];
  double reorder = REAL(Rcontrol)[3];
  int doRB = (int) REAL(Rcontrol)[4];
  int rb_all = (int) REAL(Rcontrol)[5], center = (int) REAL(Rcontrol)[6];
  /* defensive: with importance sampling, the weight a of the
     independent-Bernoulli component of the proposal (above) */
  double defensive = REAL(Rcontrol)[7], ddelta = REAL(Rcontrol)[8];
  int defdep = ddelta > 0.0;   /* the defensive component is dependent */
  /* the draws from each component, and for a dependent defensive component
     the sums of its conditionals (its marginals, as Pq) */
  double ndep = 0.0, ndef = 0.0, *Pqdef = NULL;
  /* the kernel of the burnin iterations: 0 the coupled proposal; 1
     add-delete-swap (the moves of method = "MCMC", a swap with probability
     problocal); 2 ASI's proposal (one chain: each indicator flipped
     independently, with the mean of the proposal and zeta adapted to an
     acceptance rate of 0.25 as in lm_asi.c); 3 PARNI's move (lm_parni.c,
     with the means of the proposal as its estimates).  The kernel is used
     for the first bfrac of the burnin (burnin.fraction), and the coupled
     proposal for the rest.  The proposal learns from the states of the
     burnin whatever the kernel; the training and the MCMC_Iterations use
     the coupled proposal. */
  int bkernel = (int) REAL(Rcontrol)[9];
  double problocal = REAL(Rcontrol)[10];
  /* local: after the burnin, the probability of an add-delete-swap move in
     place of the coupled proposal (adaptive iterations only), so that the
     chain moves where the proposal puts little mass on the current model */
  double plocalmix = REAL(Rcontrol)[11];
  /* several chains (amcmc.control$chains): K chains in turn, one iteration
     each, so that the iterations are totals over the chains.  In the burnin
     each chain learns its own proposal, from its own q_0 (chain_q0[c], the
     mean of the first proposal for every variable; < 0 the initial
     inclusion probabilities) and with its own kernel (chain_kernel[c], as
     bkernel); at the end of the burnin their moments are pooled, with the
     spread between the chains, so that the dependent proposal they then
     share puts mass where each chain has been, and a chain trapped in a
     poor region can leave it by an independence-type move to the others.
     One hash table of the models for all chains. */
  int K = (int) REAL(Rcontrol)[12];
  if (K < 1) K = 1;
  const double *chain_q0 = REAL(Rcontrol) + 13;
  const double *chain_kernel = REAL(Rcontrol) + 13 + K;
  int sepburn = (K > 1 && burn > 0);
  /* batched adaptation: the moments and the factor of the proposal are
     updated every B iterations (B = 1: every iteration, by rank-1 updates;
     0: B = max(32, n), set below once n is known) */
  int B = (int) REAL(Rcontrol)[13 + 2 * K];
  if (B < 0) B = 1;
  /* the hybrid proposal (amcmc.control$active): at most kmax variables, those
     whose proposal mean at the end of the burnin is at least atol, are
     dependent (the active set A, first in the order); the others keep
     independent conditionals, their means.  In the burnin the proposal is
     independent (no sums of squares are kept); 0: off */
  int kmax = (int) REAL(Rcontrol)[14 + 2 * K];
  double atol = REAL(Rcontrol)[15 + 2 * K];
  /* active.update: choose A again at each refactor at a power of 2 */
  int aupdate = (int) REAL(Rcontrol)[16 + 2 * K];
  /* batch.growth: the buffer is flushed and the mean moves every B
     iterations, but the factor is computed again (O(n^3)) only every
     max(B, bgrow t) iterations of the schedule t (and at the powers of 2),
     so that its cost vanishes per iteration as the adaptation settles (not
     for the hybrid) */
  double bgrow = REAL(Rcontrol)[17 + 2 * K];
  /* delta.relative: the bound of each conditional of the coupled proposal
     is min(delta, drel min(mu_j, 1 - mu_j)) (0: delta) */
  double drel = REAL(Rcontrol)[18 + 2 * K];
  /* adapt = "train": the proposal is fixed after the burnin and training
     (the rest of the run is Metropolis-Hastings with a fixed kernel) */
  int fixkern = (int) REAL(Rcontrol)[19 + 2 * K];
  /* local.moves = "ASI": the local moves are ASI's proposal (each indicator
     flipped independently, from the mean of the learned proposal) rather
     than add-delete-swap, with their own zeta, adapted to an acceptance
     rate of 0.25 from their own acceptances (continuing from the burnin's
     with burnin = "ASI"); local.moves = "PARNI": PARNI's move, as in the
     burnin with burnin = "PARNI", from the means of the learned proposal,
     with omega continuing from the burnin's (0 add-delete-swap, 1 ASI,
     2 PARNI) */
  int lkind = (int) REAL(Rcontrol)[20 + 2 * K];
  /* 3: both PARNI's and ASI's moves, PARNI's with probability pfrac among
     the local moves (local.moves = c("PARNI", "ASI")) */
  int lasi = (lkind == 1 || lkind == 3), lparni = (lkind == 2 || lkind == 3);
  double pfrac = REAL(Rcontrol)[23 + 2 * K];
  /* burnin.fraction: the burnin kernel (add-delete-swap, ASI or PARNI) is
     used for the first bfrac x burnin iterations (over the chains), and
     each chain's coupled proposal for the rest of the burnin */
  double bfrac = REAL(Rcontrol)[21 + 2 * K];
  int bsw = (int) floor(bfrac * (double) burn + 0.5);
  if (bsw > burn) bsw = burn;
  /* parni.size: PARNI's neighbourhood probabilities are scaled by
     min(1, parni.size / sum_i 2 min(pi_i, 1 - pi_i)), the expected size of
     the neighbourhood when the model is drawn from the estimates pi; a
     factor that does not depend on the model leaves the ratio of the
     neighbourhood's probabilities unchanged, so the move stays reversible */
  double psize = REAL(Rcontrol)[22 + 2 * K];
  int any_asi = 0;
  for (int c = 0; c < K; c++) if ((int) chain_kernel[c] == 2) any_asi = 1;

  Ywork = REAL(RYwork);
  Xwork = REAL(RXwork);
  wts = REAL(Rweights);

  XtXmat *XtX;
  double *XtXwork, *XtYwork, *XtY, yty,SSY;
  PrecomputeData(Xwork, Ywork, wts, &XtXwork, &XtYwork, &XtX, &XtY, &yty, &SSY, p, nobs, 1);

  struct Var *vars = (struct Var *) R_alloc(p, sizeof(struct Var)); // Info about the model variables.
  probs =  REAL(Rprobs);
  n = sortvars(vars, probs, p);

  for (i =n; i <p; i++) REAL(MCMCprobs)[vars[i].index] = probs[vars[i].index];
  for (i =0; i <n; i++) REAL(MCMCprobs)[vars[i].index] = 0.0;

  int noInclusionIs1 = no_prior_inclusion_is_1(p, probs);

  /* the inverse-Wishart prior of the covariance of the indicators: lambda
     degrees of freedom and scale k I with k = (lambda - n - 1) / 4, worth
     n0 = lambda - n - 1 observations of a Bernoulli(1/2); the default
     n0 = 64 n (the ridge of the regressions of the proposal is k); for the
     hybrid, n0 = 64 min(kmax, n), in proportion to the number of variables
     that are dependent, the size of the active set, not to n */
  double kridge;
  if (lambda == 0.0) {
    double nd = (kmax > 0 && kmax < n) ? (double) kmax : (double) n;
    kridge = 16.0 * nd;
  } else {
    kridge = 0.25 * (lambda - (double) n - 1.0);
  }
  if (n > 0 && !(kridge > 0.0))
    error("AMCMC needs lambda > n + 1 = %d, the number of variables sampled plus one",
          n + 1);

  //  allocate working model and fill in the sure things
  int *model = ivecalloc(p);
  memset(model, 0, p * sizeof(int));

  for (i = n, n_sure = 0; i < p; i++)  {
    model[vars[i].index] = (int) vars[i].prob;
    if (model[vars[i].index] == 1) ++n_sure;
  }
  /* force.heredity: the constraints in the coupled proposal (NULL without),
     and the variables a term requires before it in the order */
  amc_hered *H = amc_hered_build(vars, n, p, model, Rparents);
  int *hwork = (int *) R_alloc(n > 0 ? n : 1, sizeof(int));

  SEXP Rse_m = NULL, Rcoef_m = NULL, Rmodel_m=NULL;
  RSquareFull = CalculateRSquareFull(XtY, XtX, XtXwork, XtYwork, Rcoef_m, Rse_m, p, nobs, yty, SSY);

  /* the moments of the indicators (vars order) and the proposal */
  int nn = (n > 0) ? n : 1;
  if (B == 0) B = (n > 32) ? n : 32;
  double tmom = 0.0;
  double *gbar = (double *) R_alloc(nn, sizeof(double));
  /* the hybrid (amcmc.control$active) keeps no n x n matrices: the sums of
     squares of the active set (SA below) and the first kmax columns of the
     factor, O(kmax n) */
  int hyb0 = (kmax > 0 && n > 0 && B > 1);
  int kcol = hyb0 ? ((kmax < nn) ? kmax : nn) : nn;
  size_t nSS = hyb0 ? 1 : (size_t) nn * nn;
  double *SS = (double *) R_alloc(nSS, sizeof(double));
  double *Rf = (double *) R_alloc((size_t) nn * kcol, sizeof(double));
  double *mu = (double *) R_alloc(nn, sizeof(double));
  double *mu0 = (double *) R_alloc(nn, sizeof(double));
  double *acur = (double *) R_alloc(nn, sizeof(double));
  double *zw = (double *) R_alloc(nn, sizeof(double));
  double *uw = (double *) R_alloc(nn, sizeof(double));
  double *uo = (double *) R_alloc(nn, sizeof(double));
  double *ww = (double *) R_alloc(nn, sizeof(double));
  double *xcur = (double *) R_alloc(nn, sizeof(double));
  double *yprop = (double *) R_alloc(nn, sizeof(double));
  int *ord = (int *) R_alloc(nn, sizeof(int));
  int *varin = (int *) R_alloc(p, sizeof(int));
  int *varout = (int *) R_alloc(p, sizeof(int));
  /* ASI's kernel: the identity (no dependence), and zeta on the scale of
     lm_asi.c, logit((zeta - a) / (b - a)) in [-3, 3], a = 0.1 / n,
     b = 1 - a, starting at zeta = 1 / (w n) (w the prior inclusion
     probability; nu = 1) */
  int asi_burn = 0;
  double asi_a = 0.1 / (double) nn, asi_lz = 0.0, asi_zeta = 1.0;
  marg_probs = (double *) R_alloc(nn, sizeof(double));
  memset(gbar, 0, nn * sizeof(double));
  memset(SS, 0, nSS * sizeof(double));
  /* the mean of the proposal: the running mean (sumpi / countpi) of the
     indicators, or in the burnin with RB of the conditional probabilities
     p(gamma_j = 1 | gamma_{-j}, Y) of the current model, shrunk to the
     initial inclusion probabilities with the weight of one draw, and kept
     in [kappa, 1 - kappa].  The covariance is that of the indicators. */
  /* kappa: 0.001, or 0.1 / n for n > 100, so that the floor adds about
     0.1 variables to a proposal (as GLS's epsilon = 0.1 / p): with 0.001 and
     n = 20000 every proposal added about 20 and was rejected */
  const double n_pi = 1.0, kappa = fmin2(0.001, 0.1 / (double) nn);
  double *sumpi = (double *) R_alloc(nn, sizeof(double));
  double countpi = 0.0;
  memset(sumpi, 0, nn * sizeof(double));
#define AMC_MEAN(out) for (i = 0; i < n; i++) {                              \
    (out)[i] = (n_pi * mu0[i] + sumpi[i]) / (n_pi + countpi);              \
    (out)[i] = fmin2(fmax2((out)[i], kappa), 1.0 - kappa); }
  /* work space for the conditionals (as ASI); rbstatus: 1 computed for the
     current model, -1 X_g'X_g singular, 0 to compute */
  const char *family = CHAR(STRING_ELT(getListElement(modelprior, "family"), 0));
  int bernoulli = (strcmp(family, "Bernoulli") == 0);
  double *hyper = REAL(getListElement(modelprior, "hyper.parameters"));
  int nadapt_rb = (INTEGER(RIS)[0] > 0) ? Bt : Bt + nMCMC;
  SEXP RRBprobs = R_NilValue;
  double *RBprobs = NULL;
  int *Swork = NULL, *posS = NULL, rbstatus = 0;
  double *Awork = NULL, *bwork = NULL, *betawork = NULL, *wwork = NULL, *rbcond = NULL;
  int rb_until = rb_all ? nadapt_rb : burn;
  if (doRB && rb_until > 0 && n > 0) {
    Swork = (int *) R_alloc(p, sizeof(int));
    posS = (int *) R_alloc(p, sizeof(int));
    Awork = NULL;  /* asi_conditionals() uses X'X's workspace */
    bwork = (double *) R_alloc(p, sizeof(double));
    betawork = (double *) R_alloc(p, sizeof(double));
    wwork = (double *) R_alloc(p, sizeof(double));
    rbcond = (double *) R_alloc((size_t) K * n, sizeof(double));  /* one per chain */
    if (rb_all && nadapt_rb > Bt) {
      RRBprobs = PROTECT(allocVector(REALSXP, p)); ++nProtected;
      RBprobs = REAL(RRBprobs);
      for (i = 0; i < p; i++) RBprobs[i] = REAL(MCMCprobs)[i];
    }
  }
  /* q_0: the mean of chain c's first proposal */
#define AMC_Q0(c, i) ((chain_q0[c] < 0.0) ? vars[i].prob : chain_q0[c])
  for (i = 0; i < n; i++) {
    mu0[i] = 0.0;
    for (int c = 0; c < K; c++) mu0[i] += AMC_Q0(c, i) / (double) K;
    ord[i] = i;
  }
  amc_hered_order(ord, 0, n, H, hwork);
  /* q_0 = the product of the means: R = sqrt(k) I */
  if (n > 0 && !hyb0) amc_refactor(Rf, SS, ord, n, kridge);
  /* the proposal of each chain in the burnin (sepburn); the shared one
     (above) after it */
  double *gbar_sh = gbar, *SS_sh = SS, *Rf_sh = Rf, *sumpi_sh = sumpi, *mu0_sh = mu0;
  int *ord_sh = ord;
  double *ch_tmom = NULL, *ch_count = NULL, *ch_gbar = NULL, *ch_SS = NULL,
    *ch_Rf = NULL, *ch_sumpi = NULL, *ch_mu0 = NULL;
  int *ch_ord = NULL, *ch_it = NULL;
  if (sepburn && n > 0) {
    ch_tmom = (double *) R_alloc(K, sizeof(double));
    ch_count = (double *) R_alloc(K, sizeof(double));
    ch_it = (int *) R_alloc(K, sizeof(int));
    ch_gbar = (double *) R_alloc((size_t) K * n, sizeof(double));
    ch_sumpi = (double *) R_alloc((size_t) K * n, sizeof(double));
    ch_mu0 = (double *) R_alloc((size_t) K * n, sizeof(double));
    ch_ord = (int *) R_alloc((size_t) K * n, sizeof(int));
    if (!hyb0) {
      ch_SS = (double *) R_alloc((size_t) K * n * n, sizeof(double));
      ch_Rf = (double *) R_alloc((size_t) K * n * n, sizeof(double));
      memset(ch_SS, 0, (size_t) K * n * n * sizeof(double));
    }
    memset(ch_gbar, 0, (size_t) K * n * sizeof(double));
    memset(ch_sumpi, 0, (size_t) K * n * sizeof(double));
    for (int c = 0; c < K; c++) {
      ch_tmom[c] = 0.0; ch_count[c] = 0.0; ch_it[c] = 0;
      for (i = 0; i < n; i++) {
        ch_mu0[c * n + i] = AMC_Q0(c, i);
        ch_ord[c * n + i] = i;
      }
      amc_hered_order(ch_ord + c * n, 0, n, H, hwork);
      if (!hyb0)
        amc_refactor(ch_Rf + (size_t) c * n * n, ch_SS + (size_t) c * n * n,
                     ch_ord + c * n, n, kridge);
    }
  }
  /* ASI's kernel: the scale of each chain that uses it */
  double *ch_lz = (double *) R_alloc(K, sizeof(double));
  for (int c = 0; c < K; c++) ch_lz[c] = 0.0;
  if (n > 0 && ((any_asi && burn > 0) || (lasi && plocalmix > 0.0))) {
    asi_burn = any_asi && burn > 0;
    for (int c = 0; c < K; c++) {
      double wstar = 0.0;
      for (i = 0; i < n; i++) wstar += AMC_Q0(c, i);
      wstar /= (double) n;
      double zh = 1.0 / (wstar * (double) n);
      if (zh > 1.0) zh = 0.1;
      if (zh <= asi_a) zh = 2.0 * asi_a;
      if (zh >= 1.0 - asi_a) zh = 1.0 - 2.0 * asi_a;  /* a finite logit */
      ch_lz[c] = log(zh - asi_a) - log(1.0 - asi_a - zh);
    }
    asi_lz = ch_lz[0];
  }

  /* PARNI's moves in the burnin (burnin = "PARNI") and as the local moves
     (local.moves = "PARNI"): for each chain omega,
     on PARNI's logit_e scale, from 0.5, adapted by Robbins-Monro to an
     acceptance rate of 0.65 (step i^-0.7, PARNI's "rm"), and the number of
     its PARNI iterations; the estimates of the inclusion probabilities are
     the means of the chain's proposal (the Rao-Blackwellized conditionals
     with RB), kept in [0.001, 0.999] as in PARNI */
  int any_parni = 0;
  for (int c = 0; c < K; c++) if ((int) chain_kernel[c] == 3) any_parni = 1;
  double parni_e = 0.1 / (double) nn, parni_kappa = 0.001;
  double *ch_lw = (double *) R_alloc(K, sizeof(double));
  int *ch_pit = (int *) R_alloc(K, sizeof(int));
  for (int c = 0; c < K; c++) { ch_lw[c] = amc_logit_e(0.5, parni_e); ch_pit[c] = 0; }
  int *ptemp = NULL, *pkset = NULL;
  if ((any_parni || (lparni && plocalmix > 0.0)) && n > 0) {
    ptemp = (int *) R_alloc(p, sizeof(int));
    pkset = (int *) R_alloc(nn, sizeof(int));
  }

  /* batched adaptation: for each proposal (K chains in the burnin, then the
     shared one, index K) its mean q_mu, fixed between flushes, the buffer
     of the vectors u (n x B) and the version; for each chain the cached
     conditionals of its current model */
  int batched = (B > 1 && n > 0);
  double *q_mu = NULL, *q_C = NULL, *q_s = NULL, *q_g0 = NULL, *q_t0 = NULL,
    *ch_acur = NULL, *ch_lq = NULL, *bnew = NULL;
  int *q_nb = NULL, *q_ver = NULL, *ch_ver = NULL, *ch_obj = NULL, *q_idx = NULL,
    *q_ref = NULL;
  if (batched) {
    q_mu = (double *) R_alloc((size_t) (K + 1) * n, sizeof(double));
    /* the buffer of each proposal: raw moments (amc_update_buffered()) */
    if (!hyb0) {
      q_C = (double *) R_alloc((size_t) (K + 1) * n * n, sizeof(double));
      q_s = (double *) R_alloc((size_t) (K + 1) * n, sizeof(double));
      q_g0 = (double *) R_alloc((size_t) (K + 1) * n, sizeof(double));
      q_t0 = (double *) R_alloc(K + 1, sizeof(double));
      q_idx = (int *) R_alloc(n, sizeof(int));
      memset(q_C, 0, (size_t) (K + 1) * n * n * sizeof(double));
      memset(q_s, 0, (size_t) (K + 1) * n * sizeof(double));
    }
    q_nb = (int *) R_alloc(K + 1, sizeof(int));
    q_ref = (int *) R_alloc(K + 1, sizeof(int));  /* the iteration of the last refactor */
    q_ver = (int *) R_alloc(K + 1, sizeof(int));
    ch_acur = (double *) R_alloc((size_t) K * n, sizeof(double));
    ch_lq = (double *) R_alloc(K, sizeof(double));
    ch_ver = (int *) R_alloc(K, sizeof(int));
    ch_obj = (int *) R_alloc(K, sizeof(int));
    bnew = (double *) R_alloc(n, sizeof(double));
    for (int o = 0; o <= K; o++) {
      q_nb[o] = 0; q_ver[o] = 0; q_ref[o] = 0;
      for (i = 0; i < n; i++) {
        double q0 = (o < K) ? AMC_Q0(o, i) : mu0[i];
        q_mu[(size_t) o * n + i] = fmin2(fmax2(q0, kappa), 1.0 - kappa);
      }
    }
    for (int c = 0; c < K; c++) { ch_ver[c] = -1; ch_obj[c] = -1; }
  }
  int ob = K, coupled_it = 0;
  double lqnew = 0.0;
  /* the hybrid: the active set (vars indices, in a fixed labelling), the
     buffer of the vectors u restricted to it (kA x B) and the work space of
     its sums of squares */
  int hybrid = batched && kmax > 0, kA = 0, nbA = 0, kdep_now = n;
  int *Alist = NULL, *inA = NULL, *hidx = NULL, *htord = NULL, *posA = NULL, *Aold = NULL;
  double *UA = NULL, *GA = NULL, *Abmean = NULL, *hw = NULL, *htmu = NULL;
  double *SA = NULL, *SAold = NULL, *dS = NULL;
  SEXP RAbmean = R_NilValue;
  if (hybrid) {
    if (kmax > n) kmax = n;
    RAbmean = PROTECT(allocVector(REALSXP, p)); ++nProtected;
    Abmean = REAL(RAbmean);
    for (i = 0; i < p; i++) Abmean[i] = NA_REAL;
    Alist = (int *) R_alloc(kmax > 0 ? kmax : 1, sizeof(int));
    inA = (int *) R_alloc(n > 0 ? n : 1, sizeof(int));
    hidx = (int *) R_alloc(n > 0 ? n : 1, sizeof(int));
    htord = (int *) R_alloc(n > 0 ? n : 1, sizeof(int));
    hw = (double *) R_alloc(n > 0 ? n : 1, sizeof(double));
    htmu = (double *) R_alloc(n > 0 ? n : 1, sizeof(double));
    UA = (double *) R_alloc((size_t) (kmax > 0 ? kmax : 1) * B, sizeof(double));
    GA = (double *) R_alloc((size_t) (kmax > 0 ? kmax : 1) * (kmax > 0 ? kmax : 1),
                            sizeof(double));
    /* S on A (by position in A, kmax x kmax), the diagonal of S for all
       variables (active.update) and the position of each variable in A */
    SA = (double *) R_alloc((size_t) kmax * kmax, sizeof(double));
    SAold = (double *) R_alloc((size_t) kmax * kmax, sizeof(double));
    memset(SA, 0, (size_t) kmax * kmax * sizeof(double));
    Aold = (int *) R_alloc(kmax, sizeof(int));
    dS = (double *) R_alloc(n, sizeof(double));
    memset(dS, 0, n * sizeof(double));
    posA = (int *) R_alloc(n, sizeof(int));
    for (i = 0; i < n; i++) posA[i] = -1;
  }

  GetRNGstate();


  m = 0;
  bestmodel = INTEGER(Rbestmodel);
  INTEGER(modeldim)[m] = n_sure;

  for (i = 0; i < n; i++) {
    model[vars[i].index] = bestmodel[vars[i].index];
    INTEGER(modeldim)[m] += bestmodel[vars[i].index];
  }

  int pmodel = INTEGER(modeldim)[m];
  PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
  memset(INTEGER(Rmodel_m), 0, pmodel * sizeof(int));
  PROTECT(Rcoef_m = NEW_NUMERIC(pmodel));
  PROTECT(Rse_m = NEW_NUMERIC(pmodel));

  model_m = GetModel_m(Rmodel_m, model, p);

  R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pmodel,
                  p, nobs, m, &mse_m, &rank_m, pivot, tol,
                    alpha, INTEGER(method)[0], RSquareFull, &logmarg_m, &shrinkage_m);
  INTEGER(rank)[0] = rank_m;


  logprior_m  = amc_logprior(model, pmodel, p, modelprior, noInclusionIs1, Rparents);
  if (logprior_m == R_NegInf)  error("initial model has 0 prior probabilty\n");
  SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
              Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,	beta, se, modelspace, mse, R2, m);

  int nUnique = 0, newmodel = 0, nsamples = 0;
  double *real_model = vecalloc(nn);
  int *modelold = ivecalloc(p);
  int old_loc = 0;
  int new_loc;
  pmodel_old = pmodel;
  nUnique = 1;
  INTEGER(Rcounts)[0] = 0;  /* counted when the chain is at it on a kept iteration */
  postold =  REAL(Rlogmarg)[m] + REAL(priorprobs)[m];
  memcpy(modelold, model, sizeof(int)*p);
  for (i = 0; i < n; i++) xcur[i] = (double) modelold[vars[i].index];
  /* the state of each chain (several chains): all start at the initial
     model; with one chain these are not used */
  int *ch_model = NULL, *ch_pmodel = NULL, *ch_loc = NULL, *ch_rb = NULL;
  double *ch_x = NULL, *ch_post = NULL, *ch_pig = NULL, *rbcond_all = rbcond;
  if (K > 1) {
    ch_model = (int *) R_alloc((size_t) K * p, sizeof(int));
    ch_x = (double *) R_alloc((size_t) K * nn, sizeof(double));
    ch_pmodel = (int *) R_alloc(K, sizeof(int));
    ch_loc = (int *) R_alloc(K, sizeof(int));
    ch_rb = (int *) R_alloc(K, sizeof(int));
    ch_post = (double *) R_alloc(K, sizeof(double));
    ch_pig = (double *) R_alloc(K, sizeof(double));
    for (int c = 0; c < K; c++) {
      memcpy(ch_model + (size_t) c * p, modelold, sizeof(int) * p);
      memcpy(ch_x + (size_t) c * nn, xcur, sizeof(double) * nn);
      ch_pmodel[c] = pmodel_old; ch_loc[c] = old_loc; ch_rb[c] = 0;
      ch_post[c] = postold; ch_pig[c] = 0.0;
    }
  }
  /* the models visited, as in MCMC: where the stored models are, and the
     log marginal likelihoods of models fit but not stored (proposals
     rejected or thinned out, and the neighbours of the current model whose
     conditionals the Rao-Blackwellized burnin computes; model_cache.c) */
  model_cache *cache = model_cache_create(n, REAL(RcacheMB)[0]);
  /* the conditionals of the Rao-Blackwellized burnin (and RB.all) have
     their own table: their marginal likelihoods of the neighbours, from
     rank-one updates of the inverse of X_g'X_g without pivoting, can differ
     from those of FitModel() (pivoted Cholesky) on nearly collinear
     designs, by several units on the log scale and in the rank, and the
     Metropolis-Hastings ratio must use FitModel()'s, the posterior of the
     other samplers */
  model_cache *rbcache = (rbcond != NULL) ? model_cache_create(n, REAL(RcacheMB)[0]) : NULL;
  model_cache_store(cache, model, vars, 0, REAL(Rlogmarg)[0]);
  int found, cwhere, fitted;

  /* the iterations: the burnin and the training (models kept, not counted)
     and the MCMC_Iterations, all adaptive; with importance sampling the
     adaptation stops after the training and the MCMC_Iterations are drawn
     independently from the frozen proposal */

  /* how far apart the chains are at the end of their separate burnins: the
     largest and the RMS (over the variables) range between the chains of
     the means of their proposals (amcmc.control$chain.tol) */
  double chain_diff[2] = {NA_REAL, NA_REAL};

  int total = Bt + nMCMC;
  int nadapt = (IS || fixkern) ? Bt : total;  /* the adaptive iterations */
  double reorder_until = reorder * (double) nadapt;
  double lqdiff = 0.0, pigammaold = 0.0, pigammanew = 0.0;
  if (IS) thin = 1;  // every draw of importance sampling is kept
  m = 0;

#define AMC_FLUSH(S_, o, gb, tt)                                              \
  amc_flush(S_, q_C + (size_t) (o) * n * n, q_s + (size_t) (o) * n,          \
            q_g0 + (size_t) (o) * n, q_t0[o], gb, tt,                        \
            center ? q_mu + (size_t) (o) * n : NULL, &q_nb[o], n)
  while (m < total) {
    bool frozen = IS && m >= Bt;

    if (sepburn && n > 0 && m == burn) {
      /* the end of the burnin of several chains: pool their moments into
         the shared proposal.  The counts and sums add; S, the sums of
         squares of each chain about its own mean (the proposal mean with
         center, else the running mean), gets the spread between the
         chains, sum_c t_c (m_c - m)(m_c - m)^T, about the pooled mean m */
      if (batched)
        for (int c = 0; c < K; c++)
          if (!hyb0)
            AMC_FLUSH(ch_SS + (size_t) c * n * n, c, ch_gbar + (size_t) c * n, ch_tmom[c]);
      gbar = gbar_sh; SS = SS_sh; Rf = Rf_sh; sumpi = sumpi_sh; mu0 = mu0_sh;
      ord = ord_sh;
      tmom = 0.0; countpi = 0.0;
      for (int c = 0; c < K; c++) { tmom += ch_tmom[c]; countpi += ch_count[c]; }
      for (i = 0; i < n; i++) {
        gbar[i] = 0.0; sumpi[i] = 0.0; mu0[i] = 0.0;
        for (int c = 0; c < K; c++) {
          gbar[i] += ch_tmom[c] * ch_gbar[c * n + i] / tmom;  /* tmom >= burn > 0 */
          sumpi[i] += ch_sumpi[c * n + i];
          mu0[i] += ch_mu0[c * n + i] / (double) K;
        }
      }
      AMC_MEAN(mu);
      chain_diff[0] = 0.0; chain_diff[1] = 0.0;
      for (i = 0; i < n; i++) {
        double lo = 1.0, hi = 0.0;
        for (int c = 0; c < K; c++) {
          double mc = center ?
            fmin2(fmax2((n_pi * ch_mu0[c * n + i] + ch_sumpi[c * n + i]) /
                        (n_pi + ch_count[c]), kappa), 1.0 - kappa) :
            ch_gbar[c * n + i];
          lo = fmin2(lo, mc); hi = fmax2(hi, mc);
        }
        chain_diff[0] = fmax2(chain_diff[0], hi - lo);
        chain_diff[1] += (hi - lo) * (hi - lo);
      }
      chain_diff[1] = sqrt(chain_diff[1] / (double) n);
      if (!hybrid) {
      memset(SS, 0, (size_t) n * n * sizeof(double));
      for (int c = 0; c < K; c++) {
        const double *Sc = ch_SS + (size_t) c * n * n;
        for (i = 0; i < n * n; i++) SS[i] += Sc[i];
        for (i = 0; i < n; i++) {
          double mc = center ?
            fmin2(fmax2((n_pi * ch_mu0[c * n + i] + ch_sumpi[c * n + i]) /
                        (n_pi + ch_count[c]), kappa), 1.0 - kappa) :
            ch_gbar[c * n + i];
          uw[i] = mc - (center ? mu[i] : gbar[i]);
        }
        for (int jc = 0; jc < n; jc++)
          for (int jr = 0; jr < n; jr++) SS[jc * n + jr] += ch_tmom[c] * uw[jr] * uw[jc];
      }
      if ((double) burn <= reorder_until) {
        amc_order(mu, ord, n, uw);
        amc_hered_order(ord, 0, n, H, hwork);
      } else memcpy(ord, ch_ord, n * sizeof(int));
      amc_refactor(Rf, SS, ord, n, kridge);
      }
      if (batched) {
        memcpy(q_mu + (size_t) K * n, mu, n * sizeof(double));
        q_ver[K]++;
      }
    }

    if (hybrid && m == burn) {
      /* the hybrid: fix the active set, the variables with the largest
         proposal means (at least atol, at most kmax), and put it first in
         the order, the most certain first; the others follow */
      AMC_MEAN(mu);
      if (Abmean != NULL) for (i = 0; i < n; i++) Abmean[vars[i].index] = mu[i];
      kA = amc_select_active(mu, n, kmax, atol, Alist, inA, ord, hidx, htord, hw, htmu);
      amc_hered_order(ord, 0, kA, H, hwork);
      amc_hered_order(ord, kA, n, H, hwork);
      for (int a = 0; a < kA; a++) posA[Alist[a]] = a;
      amc_refactor_A(Rf, SA, kmax, posA, ord, n, kA, kridge);
      memcpy(q_mu + (size_t) K * n, mu, n * sizeof(double));
      q_ver[K]++;
      nbA = 0;
    }

    /* the chain of this iteration */
    int chain = m % K;
    bkernel = (int) chain_kernel[chain];
    if (K > 1) {
      modelold = ch_model + (size_t) chain * p;
      xcur = ch_x + (size_t) chain * nn;
      if (rbcond_all != NULL) rbcond = rbcond_all + (size_t) chain * n;
      pmodel_old = ch_pmodel[chain]; postold = ch_post[chain];
      old_loc = ch_loc[chain]; rbstatus = ch_rb[chain];
      pigammaold = ch_pig[chain]; asi_lz = ch_lz[chain];
    }
    if (sepburn && n > 0 && m < burn) {
      gbar = ch_gbar + chain * n; sumpi = ch_sumpi + chain * n;
      mu0 = ch_mu0 + chain * n; ord = ch_ord + chain * n;
      if (!hyb0) { SS = ch_SS + (size_t) chain * n * n; Rf = ch_Rf + (size_t) chain * n * n; }
      tmom = ch_tmom[chain]; countpi = ch_count[chain];
    }
    ob = (sepburn && m < burn) ? chain : K;
    coupled_it = 0;
    kdep_now = hybrid ? ((m < burn) ? 0 : kA) : n;

    if (frozen && m == Bt) {
      /* freeze the proposal: the conditionals in vars order from k I + S,
         for GetNextModel_AMC() and cond_prob() */
      Cov = (double *) R_alloc(nn * nn, sizeof(double));
      if (batched) AMC_FLUSH(SS, K, gbar, tmom);
      if (n > 0) amc_freeze(Cov, SS, n, kridge);
      AMC_MEAN(marg_probs);
      for (i = 0; i < n; i++) real_model[i] = xcur[i];
      pigammaold = amc_logq_dep(real_model, n, marg_probs, Cov, delta);
      if (defensive > 0.0)
        pigammaold = amc_logq_mix(pigammaold, defdep ?
                                  amc_logq_dep(real_model, n, marg_probs, Cov, ddelta) :
                                  amc_logq_ind(real_model, marg_probs, n), defensive);
      /* log q of the current model, if the first draws are rejected */
      if (old_loc >= 0) REAL(sampleprobs)[old_loc] = pigammaold;
      Pq = (double *) R_alloc(p, sizeof(double));
      memset(Pq, 0, p * sizeof(double));
      if (defdep && defensive > 0.0) {
        Pqdef = (double *) R_alloc(p, sizeof(double));
        memset(Pqdef, 0, p * sizeof(double));
      }
    }

    memcpy(model, modelold, sizeof(int)*p);
    pmodel = n_sure;
    /* a local move after the burnin: 1 add-delete-swap, 2 ASI's proposal,
       3 PARNI's move */
    int lmove = 0;
    if (!frozen && n > 0 && m >= burn && plocalmix > 0.0 && unif_rand() < plocalmix)
      lmove = (lparni && lasi) ? ((unif_rand() < pfrac) ? 3 : 2) :
        (lparni ? 3 : (lasi ? 2 : 1));

    if (frozen) {
      if (defensive > 0.0 && unif_rand() < defensive) {
        /* from the defensive component */
        double lf;
        if (defdep) {
          lf = GetNextModel_AMC(vars, model, n, m, modeldim, Rparents,
                                real_model, marg_probs, Cov, ddelta, Pqdef);
        } else {
          for (i = 0; i < n; i++) {
            real_model[i] = (unif_rand() < marg_probs[i]) ? 1.0 : 0.0;
            model[vars[i].index] = (int) real_model[i];
          }
          lf = amc_logq_ind(real_model, marg_probs, n);
        }
        ndef += 1.0;
        pigammanew = R_FINITE(lf) ?
          amc_logq_mix(amc_logq_dep(real_model, n, marg_probs, Cov, delta), lf, defensive) : lf;
      } else {
        pigammanew = GetNextModel_AMC(vars, model, n, m, modeldim, Rparents,
                                      real_model, marg_probs, Cov, delta, Pq);
        ndep += 1.0;
        if (defensive > 0.0 && R_FINITE(pigammanew))
          pigammanew = amc_logq_mix(pigammanew, defdep ?
                                    amc_logq_dep(real_model, n, marg_probs, Cov, ddelta) :
                                    amc_logq_ind(real_model, marg_probs, n), defensive);
      }
    } else if (n > 0 && ((m < bsw && bkernel == 3) || lmove == 3)) {
      /* PARNI's move (lm_parni.c, without tempering, Hastings balancing):
         a random neighbourhood, each variable with probability
         min(1, odds) to add or min(1, 1 / odds) to delete, visited in a
         random order, each flipped with probability omega g(r) / {omega
         g(r) + 1 - omega}, r the posterior ratio times the odds of the
         estimate; lqdiff is set so that the acceptance probability below
         is PARNI's, prod Z / prod Z~ */
      AMC_MEAN(mu);
      int c0 = (K > 1) ? chain : 0;
      double om = amc_inv_logit_e(ch_lw[c0], parni_e);
      int nk = 0;
      double pscale = 1.0;
      if (R_FINITE(psize)) {
        double es = 0.0;
        for (i = 0; i < n; i++) {
          double pr = fmin2(fmax2(mu[i], parni_kappa), 1.0 - parni_kappa);
          es += 2.0 * fmin2(pr, 1.0 - pr);
        }
        if (es > psize) pscale = psize / es;
      }
      for (i = 0; i < n; i++) {
        double pr = fmin2(fmax2(mu[i], parni_kappa), 1.0 - parni_kappa);
        double eta = (xcur[i] == 1.0) ? fmin2(1.0, (1.0 - pr) / pr) : fmin2(1.0, pr / (1.0 - pr));
        if (unif_rand() < pscale * eta) pkset[nk++] = i;
      }
      for (i = nk - 1; i > 0; i--) {
        int r = (int) (unif_rand() * (i + 1));
        if (r > i) r = i;
        int t = pkset[i]; pkset[i] = pkset[r]; pkset[r] = t;
      }
      memcpy(ptemp, modelold, p * sizeof(int));
      int pt = pmodel_old, JD = 0;
      double lpt = postold, lfwd = 0.0, lrev = 0.0;
      for (int s = 0; s < nk; s++) {
        i = pkset[s];
        int j = vars[i].index, old = ptemp[j];
        double pr = fmin2(fmax2(mu[i], parni_kappa), 1.0 - parni_kappa);
        double lodd = log(pr) - log1p(-pr);
        ptemp[j] = 1 - old;
        pt += old ? -1 : 1;
        double lp2 = amc_logpost_eval(ptemp, pt, p, m, cache, vars, modelprior, noInclusionIs1,
                                      Rparents, XtX, XtY, XtYwork, XtXwork, yty, SSY, pivot,
                                      tol, alpha, INTEGER(method)[0], RSquareFull, nobs);
        double x = (lp2 == R_NegInf) ? R_NegInf : lp2 - lpt + (old ? lodd : -lodd);
        double g = (x == R_NegInf) ? 0.0 : ((x >= 0) ? 1.0 : exp(x));
        double pc = om * g, pk = 1.0 - om, Z = pc + pk, Zrev;
        if (unif_rand() * Z < pc) {
          lpt = lp2;
          ++JD;
          double xr = -x, gr = (xr >= 0) ? 1.0 : exp(xr);
          Zrev = om * gr + pk;
        } else {
          ptemp[j] = old;
          pt += old ? 1 : -1;
          Zrev = Z;
        }
        lfwd += log(Z);
        lrev += log(Zrev);
      }
      memcpy(model, ptemp, p * sizeof(int));
      lqdiff = (JD > 0) ? (lpt - postold) - (lfwd - lrev) : 0.0;
      /* omega: Robbins-Monro to the acceptance rate 0.65 */
      double acc = (JD > 0) ? fmin2(1.0, exp(lfwd - lrev)) : 1.0;
      ch_pit[c0]++;
      ch_lw[c0] = amc_logit_e(om, parni_e) + pow((double) ch_pit[c0], -0.7) * (acc - 0.65);
    } else if (n > 0 && ((m < bsw && bkernel == 1) || lmove == 1)) {
      /* add-delete-swap, as method = "MCMC" (lm_mcmc_grow.c) */
      AMC_MEAN(mu);
      double r = GetNextModelCandidate(pmodel_old, n, n_sure, model, vars, problocal,
                                       varin, varout, Rparents);
      int pm = n_sure;
      for (i = 0; i < n; i++) pm += model[vars[i].index];
      if (!has_heredity(Rparents) && (pm == n_sure || pm == n + n_sure))
        r = 1.0 / (1.0 - problocal);
      lqdiff = -log(r);
    } else if (n > 0 && ((m < bsw && bkernel == 2) || lmove == 2)) {
      /* ASI's proposal: the coupled proposal without dependence */
      AMC_MEAN(mu);
      asi_zeta = asi_a + (1.0 - 2.0 * asi_a) / (1.0 + exp(-asi_lz));
      amc_conditionals(xcur, mu, NULL, ord, n, 0, delta, drel, acur, zw, NULL);
      lqdiff = amc_propose(xcur, yprop, mu, NULL, ord, n, delta, drel, asi_zeta, 0, acur, zw, NULL,
                           NULL);
      for (i = 0; i < n; i++) model[vars[i].index] = (int) yprop[i];
    } else if (n > 0) {
      if (batched) {
        /* the proposal is fixed since the last flush: the conditionals of
           the current model are cached */
        double *mq = q_mu + (size_t) ob * n;
        amc_current_lq(chain, ob, xcur, mq, Rf, ord, n, kdep_now, delta, drel, ch_acur, ch_lq,
                       ch_obj, ch_ver, q_ver, zw, H);
        int indep = (eps >= 1.0) || (eps > 0.0 && unif_rand() < eps);
        lqnew = amc_propose_lq(xcur, yprop, mq, Rf, ord, n, kdep_now, delta, drel, zeta, indep,
                               ch_acur + (size_t) chain * n, zw, bnew, H);
        lqdiff = lqnew - ch_lq[chain];
        coupled_it = 1;
      } else {
        AMC_MEAN(mu);
        amc_conditionals(xcur, mu, Rf, ord, n, n, delta, drel, acur, zw, H);
        int indep = (eps >= 1.0) || (eps > 0.0 && unif_rand() < eps);
        lqdiff = amc_propose(xcur, yprop, mu, Rf, ord, n, delta, drel, zeta, indep, acur, zw, NULL,
                             H);
      }
      for (i = 0; i < n; i++) model[vars[i].index] = (int) yprop[i];
    }

    for (i = 0; i < n; i++) pmodel += model[vars[i].index];
    /* found: stored (cwhere >= 0) or fit but not stored (cwhere < 0) */
    found = model_cache_lookup(cache, model, vars, &logmarg_m, &cwhere);
    newmodel = !(found && cwhere >= 0);
    fitted = 0;

    if (newmodel == 1) {
      logprior_m = amc_logprior(model, pmodel, p, modelprior, noInclusionIs1, Rparents);
      if (logprior_m == R_NegInf || (frozen && !R_FINITE(pigammanew))) {
        MH = 0.0;
      }
      else {
        new_loc = nUnique;
        if (!found) {
          PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
          PROTECT(Rcoef_m = NEW_NUMERIC(pmodel));
          PROTECT(Rse_m = NEW_NUMERIC(pmodel));
          model_m = GetModel_m(Rmodel_m, model, p);
          R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pmodel, p, nobs, m, &mse_m,
                          &rank_m, pivot, tol,
                    alpha, INTEGER(method)[0], RSquareFull, &logmarg_m, &shrinkage_m);
          fitted = 1;
        }
        postnew = logmarg_m + logprior_m;
        /* importance sampling keeps every draw */
        MH = frozen ? 1.0 : exp(postnew - postold - lqdiff);
      }}
    else {
      new_loc = cwhere;
      postnew =  REAL(Rlogmarg)[new_loc] + REAL(priorprobs)[new_loc];
      MH = frozen ? 1.0 : exp(postnew - postold - lqdiff);
    }

    /* every thin-th iteration of each chain after the burnin and training */
    bool counted = (m >= Bt) && ((((m - Bt) / K) % thin) == 0);
    int accepted = unif_rand() < MH;
    if ((asi_burn && m < bsw && bkernel == 2) || lmove == 2) {
      /* ASI's adaptation of zeta: Robbins-Monro to the acceptance rate
         0.25, then at least one expected change (lm_asi.c) */
      asi_lz += 2.0 / pow((double) (m + 1), 0.55) * ((double) accepted - 0.25);
      double z = asi_a + (1.0 - 2.0 * asi_a) / (1.0 + exp(-asi_lz)), expec = 0.0;
      for (i = 0; i < n; i++) {
        double dlt = amc_bound(mu[i], delta, drel);
        double pr = fmin2(fmax2(mu[i], dlt), 1.0 - dlt);
        expec += 2.0 * pr * (1.0 - pr) * z * fmin2(1.0 / pr, 1.0 / (1.0 - pr));
      }
      if (expec < 1.0 && expec > 0.0) asi_lz -= log(expec);
      asi_lz = fmin2(fmax2(asi_lz, -3.0), 3.0);
    }
    if (accepted) {
      if (newmodel == 1) {
        if (m < Bt || counted) {
          if (!fitted) {
            /* from the table: refit for the coefficients etc. */
            PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
            PROTECT(Rcoef_m = NEW_NUMERIC(pmodel));
            PROTECT(Rse_m = NEW_NUMERIC(pmodel));
            model_m = GetModel_m(Rmodel_m, model, p);
            R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pmodel, p, nobs, m,
                            &mse_m, &rank_m, pivot, tol,
                    alpha, INTEGER(method)[0], RSquareFull, &logmarg_m, &shrinkage_m);
            fitted = 1;
          }
          new_loc = nUnique;
          model_cache_store(cache, model, vars, nUnique, logmarg_m);
          INTEGER(modeldim)[nUnique] = pmodel;
          INTEGER(rank)[nUnique] = rank_m;
          INTEGER(Rcounts)[nUnique] = 0;
          SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                      Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,	beta, se, modelspace, mse, R2,nUnique);
          ++nUnique;
        }
        else {
          /* thinned out: stored if the chain is still at it when it is
             counted (below) */
          model_cache_insert(cache, model, vars, logmarg_m);
          if (fitted) UNPROTECT(3);
          new_loc = -1;
        }
      }
      old_loc = new_loc;
      postold = postnew;
      if (frozen) pigammaold = pigammanew;
      pmodel_old = pmodel;
      memcpy(modelold, model, sizeof(int)*p);
      for (i = 0; i < n; i++) xcur[i] = (double) modelold[vars[i].index];
      rbstatus = 0;
      if (batched) {
        if (coupled_it) {
          /* the conditionals of the new state are those of the proposal */
          memcpy(ch_acur + (size_t) chain * n, bnew, n * sizeof(double));
          ch_lq[chain] = lqnew;
        } else {
          ch_ver[chain] = -1;
        }
      }
    } else  {
      if (newmodel == 1 && R_FINITE(logprior_m) && !(frozen && !R_FINITE(pigammanew))) {
        model_cache_insert(cache, model, vars, logmarg_m);
        if (fitted) UNPROTECT(3);
      }
    }

    /* importance sampling: every draw is accepted (MH = 1) unless its prior
       or q is 0, and such a draw counts in T but not for any model (it was
       counted for the model the chain was at) */
    if (counted && !(frozen && !accepted)) {
      if (old_loc < 0) {
        /* the chain is at a model accepted on an iteration that was thinned
           out: store it now, so that its count is not lost */
        PROTECT(Rmodel_m = allocVector(INTSXP, pmodel_old));
        PROTECT(Rcoef_m = NEW_NUMERIC(pmodel_old));
        PROTECT(Rse_m = NEW_NUMERIC(pmodel_old));
        model_m = GetModel_m(Rmodel_m, modelold, p);
        R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY,
                        pmodel_old, p, nobs, m, &mse_m, &rank_m, pivot, tol,
                    alpha, INTEGER(method)[0], RSquareFull, &logmarg_m, &shrinkage_m);
        logprior_m = amc_logprior(modelold, pmodel_old, p, modelprior, noInclusionIs1, Rparents);
        model_cache_store(cache, modelold, vars, nUnique, logmarg_m);
        INTEGER(modeldim)[nUnique] = pmodel_old;
        INTEGER(rank)[nUnique] = rank_m;
        INTEGER(Rcounts)[nUnique] = 0;
        SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                    Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m, beta, se, modelspace, mse, R2, nUnique);
        old_loc = nUnique;
        ++nUnique;
      }
      INTEGER(Rcounts)[old_loc] += 1;
      /* log q of the model counted: the frozen proposal with importance
         sampling (for the estimators that use q); the current proposal
         otherwise */
      if (frozen) {
        REAL(sampleprobs)[old_loc] = pigammaold;
      } else if (n > 0 && batched) {
        REAL(sampleprobs)[old_loc] =
          amc_current_lq(chain, ob, xcur, q_mu + (size_t) ob * n, Rf, ord, n, kdep_now, delta, drel,
                         ch_acur, ch_lq, ch_obj, ch_ver, q_ver, zw, H);
      } else if (n > 0) {
        amc_conditionals(xcur, mu, Rf, ord, n, n, delta, drel, acur, zw, H);
        double lq = 0.0;
        for (int k = 0; k < n; k++) lq += (xcur[ord[k]] == 1.0) ? log(acur[k]) : log1p(-acur[k]);
        REAL(sampleprobs)[old_loc] = lq;
      } else {
        REAL(sampleprobs)[old_loc] = 0.0;
      }
      for (i = 0; i < n; i++) REAL(MCMCprobs)[vars[i].index] += xcur[i];
      nsamples++;
    }

    /* adapt: the moments and the rank-1 update of the factor; at
       t = 2^m >= 16 forget half the weight of the draws so far, reorder
       (in the first part of the run) and refactor */
    if (!frozen && !(fixkern && m >= Bt) && n > 0) {
      /* batched: the first B iterations of each proposal (each chain's in
         the burnin; the shared one) update it at every iteration, as with
         batch = 1, so that its mean moves while the chain starts (with a
         fixed mean, the antithetic proposal from the initial model can be
         the same rejected model over and over); then in batches */
      int it_next = (sepburn && m < burn) ? ch_it[chain] + 1 : m + 1;
      int early = batched && !hybrid && it_next <= B;
      if (hybrid) {
        /* the mean (Welford) for all; after the burnin u on the active set
           to the buffer */
        tmom += 1.0;
        double c = sqrt((tmom - 1.0) / tmom);
        if (m >= burn && kA > 0) {
          double *u = UA + (size_t) nbA * kA;
          for (int a = 0; a < kA; a++) {
            int j = Alist[a];
            u[a] = center ? xcur[j] - q_mu[(size_t) K * n + j] : c * (xcur[j] - gbar[j]);
          }
          nbA++;
        }
        if (m >= burn && aupdate) {
          /* the variances of all the variables, for when they enter A */
          for (i = 0; i < n; i++) {
            double u = center ? xcur[i] - q_mu[(size_t) K * n + i] : c * (xcur[i] - gbar[i]);
            dS[i] += u * u;
          }
        }
        for (i = 0; i < n; i++) gbar[i] += (xcur[i] - gbar[i]) / tmom;
      } else if (batched && !early)
        amc_update_buffered(xcur, &tmom, gbar, q_C + (size_t) ob * n * n,
                            q_s + (size_t) ob * n, q_g0 + (size_t) ob * n, &q_t0[ob],
                            &q_nb[ob], n, q_idx);
      else
        amc_update(xcur, &tmom, gbar, SS, Rf, ord, n, uw, uo, ww,
                   center ? (batched ? q_mu + (size_t) ob * n : mu) : NULL);
      if (rbcond != NULL && m < rb_until && rbstatus == 0)
        rbstatus = asi_conditionals(modelold, pmodel_old, vars, n, p, nobs, XtX, XtY,
                                    yty, SSY, alpha, INTEGER(method)[0], RSquareFull,
                                    modelprior, noInclusionIs1, bernoulli, hyper,
                                    Swork, posS, Awork, bwork, betawork, wwork,
                                    rbcond, rbcache) ? 1 : -1;
      if (rbstatus == 1) heredity_conditionals(modelold, vars, n, Rparents, rbcond);
      for (i = 0; i < n; i++)
        sumpi[i] += (rbcond != NULL && m < rb_until && rbstatus == 1) ? rbcond[i] : xcur[i];
      /* the Rao-Blackwellized PIPs (RB.all): the conditionals of the models
         counted */
      if (RBprobs != NULL && counted)
        for (i = 0; i < n; i++)
          RBprobs[vars[i].index] += (rbstatus == 1) ? rbcond[i] : xcur[i];
      countpi += 1.0;
      /* the schedule of each chain in the burnin, then of all */
      int it = (sepburn && m < burn) ? ++ch_it[chain] : m + 1;
      int pow2 = (it >= 16 && (it & (it - 1)) == 0);
      if (hybrid) {
        if (m < burn) {
          /* independent proposal: its mean moves at every iteration */
          if (pow2 && forget) {
            tmom /= 2.0; countpi /= 2.0;
            for (i = 0; i < n; i++) sumpi[i] /= 2.0;
          }
          AMC_MEAN(q_mu + (size_t) ob * n);
          q_ver[ob]++;
        } else if (pow2 || nbA >= B) {
          /* flush: the sums of squares of the active set, added to S_A */
          if (nbA > 0 && kA > 0) {
            double one = 1.0, zero = 0.0;
            F77_NAME(dsyrk)("U", "N", &kA, &nbA, &one, UA, &kA, &zero, GA, &kA FCONE FCONE);
            for (int b = 0; b < kA; b++)
              for (int a = 0; a <= b; a++) {
                double g = GA[(size_t) b * kA + a];
                SA[(size_t) b * kmax + a] += g;
                if (a != b) SA[(size_t) a * kmax + b] += g;
              }
          }
          nbA = 0;
          if (pow2 && forget) {
            tmom /= 2.0; countpi /= 2.0;
            for (i = 0; i < n; i++) sumpi[i] /= 2.0;
            for (int b = 0; b < kA; b++)
              for (int a = 0; a < kA; a++) SA[(size_t) b * kmax + a] /= 2.0;
            if (aupdate) for (i = 0; i < n; i++) dS[i] /= 2.0;
          }
          if (pow2 && aupdate) {
            /* choose A again; a variable that enters starts with no
               covariance with the others (its variance is kept) */
            AMC_MEAN(mu);
            int kold = kA;
            memcpy(Aold, Alist, kold * sizeof(int));
            memcpy(SAold, SA, (size_t) kmax * kmax * sizeof(double));
            kA = amc_select_active(mu, n, kmax, atol, Alist, inA, ord, hidx, htord, hw, htmu);
            amc_hered_order(ord, 0, kA, H, hwork);
            amc_hered_order(ord, kA, n, H, hwork);
            /* S_A in the new positions: the sums of the pairs that stay,
               the variances (dS) of the variables that enter */
            /* posA: -2 - (old position) for the old members, -1 others */
            for (int a = 0; a < kold; a++) posA[Aold[a]] = -2 - a;
            for (int b = 0; b < kA; b++) {
              int ob2 = posA[Alist[b]];
              for (int a = 0; a < kA; a++) {
                int oa = posA[Alist[a]];
                SA[(size_t) b * kmax + a] = (ob2 <= -2 && oa <= -2) ?
                  SAold[(size_t) (-2 - ob2) * kmax + (-2 - oa)] :
                  ((a == b) ? dS[Alist[a]] : 0.0);
              }
            }
            for (int a = 0; a < kold; a++) posA[Aold[a]] = -1;
            for (int a = 0; a < kA; a++) posA[Alist[a]] = a;
          } else if (pow2 && (double) it <= reorder_until && kA > 1) {
            /* reorder within the active set */
            AMC_MEAN(mu);
            int *tord = (int *) R_alloc(kA, sizeof(int));
            double *tmu = (double *) R_alloc(kA, sizeof(double));
            int *cur = (int *) R_alloc(kA, sizeof(int));
            for (int a = 0; a < kA; a++) { cur[a] = ord[a]; tmu[a] = mu[cur[a]]; }
            amc_order(tmu, tord, kA, uw);
            for (int a = 0; a < kA; a++) ord[a] = cur[tord[a]];
            amc_hered_order(ord, 0, kA, H, hwork);
          }
          amc_refactor_A(Rf, SA, kmax, posA, ord, n, kA, kridge);
          AMC_MEAN(q_mu + (size_t) ob * n);
          q_ver[ob]++;
        }
      } else if (early && !pow2) {
        /* the factor was updated (rank 1); the mean moves */
        AMC_MEAN(q_mu + (size_t) ob * n);
        q_ver[ob]++;
      } else if (batched && (pow2 || q_nb[ob] >= B)) {
        /* flush: S += U U^T, the mean moves, and (below, or now) refactor;
           with batch.growth only every bgrow t iterations, otherwise the
           factor of the last refactor is kept with the new mean */
        AMC_FLUSH(SS, ob, gbar, tmom);
        if (!pow2) {
          if ((double) (it - q_ref[ob]) >= bgrow * (double) it) {
            amc_refactor(Rf, SS, ord, n, kridge);
            q_ref[ob] = it;
          }
          AMC_MEAN(q_mu + (size_t) ob * n);
          q_ver[ob]++;
        }
      }
      if (pow2 && !hybrid) {
        if (forget) {
          tmom /= 2.0;
          for (i = 0; i < n * n; i++) SS[i] /= 2.0;
          countpi /= 2.0;
          for (i = 0; i < n; i++) sumpi[i] /= 2.0;
        }
        if ((double) it <= reorder_until) {
          AMC_MEAN(mu);
          amc_order(mu, ord, n, uw);
          amc_hered_order(ord, 0, n, H, hwork);
        }
        amc_refactor(Rf, SS, ord, n, kridge);
        if (batched) {
          q_ref[ob] = it;
          AMC_MEAN(q_mu + (size_t) ob * n);
          q_ver[ob]++;
        }
      }
    }
    if (sepburn && n > 0 && m < burn) {
      ch_tmom[chain] = tmom; ch_count[chain] = countpi;
    }
    if (K > 1) {
      ch_pmodel[chain] = pmodel_old; ch_post[chain] = postold;
      ch_loc[chain] = old_loc; ch_rb[chain] = rbstatus;
      ch_pig[chain] = pigammaold; ch_lz[chain] = asi_lz;
    }

    if (nUnique >= nModels && m < total + 1){
      // expand nModels and grow result vectors
      nModels = grow_nModels(nModels, expand, nModelsMax, nUnique, total - m - 1);

      modelspace = resizeVector(modelspace, nModels);
      SET_VECTOR_ELT(ANS, 1, modelspace);
      Rlogmarg = resizeVector(Rlogmarg, nModels);
      SET_VECTOR_ELT(ANS, 2, Rlogmarg);
      modelprobs = resizeVector(modelprobs, nModels);
      SET_VECTOR_ELT(ANS, 3, modelprobs);
      priorprobs = 	resizeVector(priorprobs, nModels);
      SET_VECTOR_ELT(ANS, 4, priorprobs);
      sampleprobs = resizeVector(sampleprobs, nModels);
      SET_VECTOR_ELT(ANS, 5, sampleprobs);
      mse = resizeVector(mse, nModels);
      SET_VECTOR_ELT(ANS, 6, mse);
      beta = resizeVector(beta, nModels);
      SET_VECTOR_ELT(ANS, 7, beta);
      se = resizeVector(se, nModels);
      SET_VECTOR_ELT(ANS, 8, se);
      shrinkage = resizeVector(shrinkage, nModels);
      SET_VECTOR_ELT(ANS, 9, shrinkage);
      modeldim = resizeVector(modeldim, nModels);
      SET_VECTOR_ELT(ANS, 10, modeldim);
      R2 = resizeVector(R2, nModels);
      SET_VECTOR_ELT(ANS, 11, R2);
      rank = resizeVector(rank, nModels);
      SET_VECTOR_ELT(ANS, 12, rank);
      Rcounts = resizeVector(Rcounts, nModels);
      SET_VECTOR_ELT(ANS, 13, Rcounts);
    }

    m++;
  }
	// Now wrap up

	// Compute MCMC inclusion probabilities
	for (i = 0; i < n; i++) {
		if (nsamples > 0) REAL(MCMCprobs)[vars[i].index] /= (double) nsamples;
		if (RBprobs != NULL && nsamples > 0) RBprobs[vars[i].index] /= (double) nsamples;
	}
  SET_VECTOR_ELT(ANS, 20, RRBprobs);

	/* sampleprobs holds log q for the models counted after burnin (all of
	   the models drawn with importance sampling); the others were not drawn
	   from the proposal */
	for (i = 0; i < nUnique; i++) {
	  if (INTEGER(Rcounts)[i] == 0) REAL(sampleprobs)[i] = R_NegInf;
	}
	/* keep.first.stage = FALSE: the models visited only in the local MCMC
	   (burnin and training; their counts are 0) are left out of the
	   estimates (probability 0) and dropped in bas.lm(); a model of the
	   local MCMC visited again by AMCMC is kept */
	if (INTEGER(Rdrop)[0]) {
	  for (i = 0; i < nUnique; i++) {
	    if (INTEGER(Rcounts)[i] == 0) REAL(priorprobs)[i] = R_NegInf;
	  }
	}
	// Compute marginal probabilities
	mcurrent = nUnique;
  SEXP Rbma = R_NilValue, RlogC = R_NilValue, Rmissing = R_NilValue,
    RPq = R_NilValue;
  if (IS && (INTEGER(MCMC_Iterations)[0] > 0)) {
    double T = (double) INTEGER(MCMC_Iterations)[0];
    RPq = PROTECT(allocVector(REALSXP, p)); ++nProtected;
    /* the marginals of the proposal: of each dependent component, from the
       conditional probabilities of its draws, or the means of the
       independent one, mixed */
    for (i = 0; i < n; i++) {
      int j = vars[i].index;
      double pdef = !defdep ? marg_probs[i] :
        ((ndef > 0.0) ? Pqdef[j] / ndef : 0.0);
      REAL(RPq)[j] = (1.0 - defensive) * ((ndep > 0.0) ? Pq[j] / ndep : 0.0) +
        defensive * pdef;
    }
    /* the variables not sampled are always in or always out */
    for (i = n; i < p; i++) REAL(RPq)[vars[i].index] = (double) model[vars[i].index];
    RlogC = PROTECT(allocVector(REALSXP, 1)); ++nProtected;
    Rmissing = PROTECT(allocVector(REALSXP, 1)); ++nProtected;
    double *bmaw = NULL;
    if (estimator >= 4) {
      Rbma = PROTECT(allocVector(REALSXP, nUnique)); ++nProtected;
      bmaw = REAL(Rbma);
    }
    compute_FPS_estimates(estimator, modelspace, modeldim, Rlogmarg, priorprobs,
                          REAL(sampleprobs), INTEGER(Rcounts), mcurrent, p, T,
                          REAL(RPq), REAL(modelprobs), bmaw, probs,
                          REAL(RlogC), REAL(Rmissing));
  } else {
    compute_modelprobs(modelprobs, Rlogmarg, priorprobs,mcurrent);
    compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);
  }
  SET_VECTOR_ELT(ANS, 16, Rbma);
  SET_VECTOR_ELT(ANS, 17, RlogC);
  SET_VECTOR_ELT(ANS, 18, Rmissing);
  SET_VECTOR_ELT(ANS, 19, RPq);
	/* returned as probabilities (0 for models not drawn, or q < 1e-308) */
	for (i = 0; i < nUnique; i++) REAL(sampleprobs)[i] = exp(REAL(sampleprobs)[i]);

	INTEGER(NumUnique)[0] = nUnique;
	SET_VECTOR_ELT(ANS, 0, Rprobs);
	
	if (nUnique < nModels) {
	  SET_VECTOR_ELT(ANS, 1, resizeVector(modelspace, nUnique));
	  SET_VECTOR_ELT(ANS, 2, resizeVector(Rlogmarg, nUnique));
	  SET_VECTOR_ELT(ANS, 3, resizeVector(modelprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 4, resizeVector(priorprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 5, resizeVector(sampleprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 6, resizeVector(mse, nUnique));
	  SET_VECTOR_ELT(ANS, 7, resizeVector(beta, nUnique));
	  SET_VECTOR_ELT(ANS, 8, resizeVector(se, nUnique));
	  SET_VECTOR_ELT(ANS, 9, resizeVector(shrinkage, nUnique));
	  SET_VECTOR_ELT(ANS, 10, resizeVector(modeldim, nUnique));
	  SET_VECTOR_ELT(ANS, 11, resizeVector(R2, nUnique));
	  SET_VECTOR_ELT(ANS, 12, resizeVector(rank, nUnique));
	  SET_VECTOR_ELT(ANS, 13, resizeVector(Rcounts, nUnique));
	}	 


	if (hybrid) {
	  SEXP RA = PROTECT(allocVector(INTSXP, kA));
	  for (int a = 0; a < kA; a++) INTEGER(RA)[a] = vars[Alist[a]].index + 1;
	  setAttrib(ANS, install("active"), RA);
	  setAttrib(ANS, install("active.mean"), RAbmean);
	  UNPROTECT(1);
	}
	SEXP Rdiff = PROTECT(allocVector(REALSXP, 2));
	REAL(Rdiff)[0] = chain_diff[0]; REAL(Rdiff)[1] = chain_diff[1];
	setAttrib(ANS, install("chain.diff"), Rdiff);
	UNPROTECT(1);

	PutRNGstate();
    UNPROTECT(nProtected);
	return(ANS);
}

