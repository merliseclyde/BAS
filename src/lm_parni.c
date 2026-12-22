// Copyright (c) 2026 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
// The pointwise adaptive random neighbourhood informed (PARNI) sampler of
// Liang, Livingstone and Griffin (2022, Statistics and Computing 32, 84;
// "Adaptive random neighbourhood informed Markov chain Monte Carlo for
// high-dimensional Bayesian variable selection"), following their R code
// (PARNI.R and update_LA() of github.com/XitongLiang/The-PARNI-scheme, R/,
// without tempering: n_temp = 1, as in their examples) as closely as
// possible, with the priors, marginal likelihoods and storage of models of
// bas.lm().
//
// K chains start, as in ASI, from models drawn with the prior inclusion
// probability h.  In each iteration a chain at gamma draws a neighbourhood
// k, each variable j independently with probability
//   eta_j = A_j = min(1, pi_j / (1 - pi_j))   (gamma_j = 0),
//   eta_j = D_j = min(1, (1 - pi_j) / pi_j)   (gamma_j = 1),
// pi_j the current estimate of the inclusion probability.  The positions of
// k are visited in a random order; at each the variable is flipped, in the
// model as changed so far (gamma~), with probability
//   omega g(r) / {omega g(r) + (1 - omega) g(1)},
//   r = pi(gamma~ with j flipped) / pi(gamma~) x (pi_j / (1 - pi_j))^(2 gamma~_j - 1),
// g the balancing function (Hastings, min(1, r), or Barker, r / (1 + r)).
// The proposal is accepted with probability min(1, prod Z / prod Z~), the
// products of the normalizing constants of these choices on the forward
// path and on its reverse.  An iteration costs one marginal likelihood for
// each position of k (taken from the table of models when there).  With
// force.heredity a model that breaks it has prior probability 0, so that a
// flip to it has probability 0 (g(0) = 0).
//
// Adaptation (as in their code): the estimates pi_j = kappa + (1 - 2 kappa)
// x the average over the burnin iterations of the mean over the chains of
// the Rao-Blackwellized conditional probabilities p(gamma_j = 1 | gamma_{-j},
// Y) of the current models (asi_conditionals(); none at the start, when
// pi_j = h), fixed after the burnin; omega, by Kiefer-Wolfowitz (half of the
// chains, at random each iteration, use logit_e(omega) + c_i, the others
// logit_e(omega) - c_i, and logit_e(omega) moves by a_i times the difference
// of their mean jumping distances / (2 c_i), a_i = i^phi_a, c_i = i^phi_c,
// by at most 0.2 on the scale of omega), or by Robbins-Monro (step
// i^phi_a, to the acceptance rate phi_c), or fixed; omega is adapted
// throughout, as in their code.  logit_e(x) = log(x - e) - log(1 - x - e),
// e = 0.1 / p.  The estimates of the inclusion probabilities are the
// frequencies after the burnin.
//
// Returns the components of asi_lm() with omega in place of zeta, n.evals,
// the number of marginal likelihoods computed, and esjd, the mean after the
// burnin of the acceptance probability times the number of variables
// changed (their ESJD).

#include "bas.h"

/* their logit with epsilon (logit_e.R; the upper clip corrected to
   1 - 2 eps) and its inverse */
static double logit_e(double x, double eps) {
  if (x > 1.0 - 2.0 * eps) x = 1.0 - 2.0 * eps;
  if (x < 2.0 * eps) x = 2.0 * eps;
  return log(x - eps) - log(1.0 - x - eps);
}
static double inv_logit_e(double y, double eps) {
  return eps + (1.0 - 2.0 * eps) / (1.0 + exp(-y));
}

/* the balancing function at exp(x): Hastings min(1, r) or Barker r / (1 + r) */
static inline double balance(double x, int barker) {
  if (x == R_NegInf) return 0.0;
  if (barker) return (x >= 0) ? 1.0 / (1.0 + exp(-x)) : exp(x) / (1.0 + exp(x));
  return (x >= 0) ? 1.0 : exp(x);
}

struct parni_data {
  XtXmat *XtX;
  double *XtY, *XtYwork, *XtXwork, yty, SSY, alpha, RSquareFull, tol;
  int p, nobs, imethod, pivot, noInclusionIs1;
  SEXP modelprior, Rparents;
  struct Var *vars;
  model_cache *cache;
  double nevals;
};

/* the log posterior (log marginal likelihood + log prior) of a model, from
   the table if there, else fitted and added to it; -Inf with prior
   probability 0 (heredity) */
static double parni_logpost(int *model, int pm, struct parni_data *d, int it) {
  double lp = asi_logprior(model, pm, d->p, d->modelprior, d->noInclusionIs1,
                           d->Rparents);
  if (lp == R_NegInf) return R_NegInf;
  double lm, shr, mse;
  int cw, rk;
  if (model_cache_lookup(d->cache, model, d->vars, &lm, &cw)) return lm + lp;
  SEXP Rmodel_m = PROTECT(allocVector(INTSXP, pm));
  SEXP Rcoef_m = PROTECT(NEW_NUMERIC(pm));
  SEXP Rse_m = PROTECT(NEW_NUMERIC(pm));
  int *model_m = GetModel_m(Rmodel_m, model, d->p);
  lm_fit_marginal(Rcoef_m, Rse_m, d->XtY, d->XtX, model_m, d->XtYwork, d->XtXwork,
                  d->yty, d->SSY, pm, d->p, d->nobs, it, &mse, &rk, d->pivot,
                  d->tol, d->alpha, d->imethod, d->RSquareFull, &lm, &shr);
  UNPROTECT(3);
  d->nevals += 1.0;
  model_cache_insert(d->cache, model, d->vars, lm);
  return lm + lp;
}

// [[register]]
SEXP parni_lm(SEXP Y, SEXP X, SEXP Rweights, SEXP Rprobinit, SEXP RnModels,
              SEXP incint, SEXP Ralpha, SEXP method, SEXP modelprior,
              SEXP Rbestmodel, SEXP BURNIN_Iterations, SEXP MCMC_Iterations,
              SEXP Rthin, SEXP Rpivot, SEXP Rtol, SEXP Rexpand, SEXP RnModelsMax,
              SEXP RcacheMB, SEXP Rnchains, SEXP Rkappa, SEXP Romega,
              SEXP RomegaAdapt, SEXP RomegaPar, SEXP Rbarker, SEXP RRB,
              SEXP Rstart, SEXP Rparents)
{
  int nModels = initial_nModels(INTEGER(RnModels)[0]);
  /* one slot per chain and one more: the chains' initial models are stored
     before the loop, and each chain's step stores its new model before the
     check for growing the vectors at the end of the step (with exactly K
     slots the first new model was written past the end) */
  if (nModels < INTEGER(Rnchains)[0] + 1) nModels = INTEGER(Rnchains)[0] + 1;
  int nModelsMax = INTEGER(RnModelsMax)[0];
  double expand = REAL(Rexpand)[0];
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
  memset(REAL(Rlogmarg), 0, nModels * sizeof(double));
  SET_VECTOR_ELT(ANS, 2, Rlogmarg);
  SET_STRING_ELT(ANS_names, 2, mkChar("logmarg"));
  SEXP modelprobs = allocVector(REALSXP, nModels);
  memset(REAL(modelprobs), 0, nModels * sizeof(double));
  SET_VECTOR_ELT(ANS, 3, modelprobs);
  SET_STRING_ELT(ANS_names, 3, mkChar("postprobs"));
  SEXP priorprobs = allocVector(REALSXP, nModels);
  for (int i_ = 0; i_ < nModels; i_++) REAL(priorprobs)[i_] = R_NegInf;
  SET_VECTOR_ELT(ANS, 4, priorprobs);
  SET_STRING_ELT(ANS_names, 4, mkChar("priorprobs"));
  SEXP sampleprobs = allocVector(REALSXP, nModels);
  memset(REAL(sampleprobs), 0, nModels * sizeof(double));
  SET_VECTOR_ELT(ANS, 5, sampleprobs);
  SET_STRING_ELT(ANS_names, 5, mkChar("sampleprobs"));
  SEXP mse = allocVector(REALSXP, nModels);
  memset(REAL(mse), 0, nModels * sizeof(double));
  SET_VECTOR_ELT(ANS, 6, mse);
  SET_STRING_ELT(ANS_names, 6, mkChar("mse"));
  SEXP beta = allocVector(VECSXP, nModels);
  SET_VECTOR_ELT(ANS, 7, beta);
  SET_STRING_ELT(ANS_names, 7, mkChar("mle"));
  SEXP se = allocVector(VECSXP, nModels);
  SET_VECTOR_ELT(ANS, 8, se);
  SET_STRING_ELT(ANS_names, 8, mkChar("mle.se"));
  SEXP shrinkage = allocVector(REALSXP, nModels);
  memset(REAL(shrinkage), 0, nModels * sizeof(double));
  SET_VECTOR_ELT(ANS, 9, shrinkage);
  SET_STRING_ELT(ANS_names, 9, mkChar("shrinkage"));
  SEXP modeldim = allocVector(INTSXP, nModels);
  memset(INTEGER(modeldim), 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 10, modeldim);
  SET_STRING_ELT(ANS_names, 10, mkChar("size"));
  SEXP R2 = allocVector(REALSXP, nModels);
  memset(REAL(R2), 0, nModels * sizeof(double));
  SET_VECTOR_ELT(ANS, 11, R2);
  SET_STRING_ELT(ANS_names, 11, mkChar("R2"));
  SEXP rank = allocVector(INTSXP, nModels);
  memset(INTEGER(rank), 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 12, rank);
  SET_STRING_ELT(ANS_names, 12, mkChar("rank"));
  SEXP Rcounts = allocVector(INTSXP, nModels);
  memset(INTEGER(Rcounts), 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 13, Rcounts);
  SET_STRING_ELT(ANS_names, 13, mkChar("freq"));
  SEXP MCMCprobs = duplicate(Rprobinit);
  memset(REAL(MCMCprobs), 0, LENGTH(MCMCprobs) * sizeof(double));
  SET_VECTOR_ELT(ANS, 14, MCMCprobs);
  SET_STRING_ELT(ANS_names, 14, mkChar("probne0.MCMC"));
  SEXP NumUnique = allocVector(INTSXP, 1);
  SET_VECTOR_ELT(ANS, 15, NumUnique);
  SET_STRING_ELT(ANS_names, 15, mkChar("n.Unique"));
  SEXP RBprobs = duplicate(Rprobinit);
  SET_VECTOR_ELT(ANS, 16, RBprobs);
  SET_STRING_ELT(ANS_names, 16, mkChar("probne0.RB"));
  SEXP Raccept = allocVector(REALSXP, 1);
  SET_VECTOR_ELT(ANS, 17, Raccept);
  SET_STRING_ELT(ANS_names, 17, mkChar("accept"));
  SEXP Romegaout = allocVector(REALSXP, 1);
  SET_VECTOR_ELT(ANS, 18, Romegaout);
  SET_STRING_ELT(ANS_names, 18, mkChar("omega"));
  SEXP Rnevals = allocVector(REALSXP, 1);
  SET_VECTOR_ELT(ANS, 19, Rnevals);
  SET_STRING_ELT(ANS_names, 19, mkChar("n.evals"));
  SEXP Resjd = allocVector(REALSXP, 1);
  SET_VECTOR_ELT(ANS, 20, Resjd);
  SET_STRING_ELT(ANS_names, 20, mkChar("esjd"));
  setAttrib(ANS, R_NamesSymbol, ANS_names);

  SEXP RXwork = PROTECT(duplicate(X)); nProtected++;
  SEXP RYwork = PROTECT(duplicate(Y)); nProtected++;
  struct parni_data d;
  d.pivot = LOGICAL(Rpivot)[0];
  d.tol = REAL(Rtol)[0];
  d.nobs = LENGTH(Y);
  d.p = INTEGER(getAttrib(X, R_DimSymbol))[1];
  d.alpha = REAL(Ralpha)[0];
  d.imethod = INTEGER(method)[0];
  d.modelprior = modelprior;
  d.Rparents = Rparents;
  d.nevals = 0.0;
  int p = d.p, nobs = d.nobs;
  int thin = INTEGER(Rthin)[0];
  int K = INTEGER(Rnchains)[0];
  double kappa = REAL(Rkappa)[0];
  int omega_adapt = INTEGER(RomegaAdapt)[0];   /* 0 fixed, 1 KW, 2 RM */
  double phi_a = REAL(RomegaPar)[0], phi_c = REAL(RomegaPar)[1];
  int barker = INTEGER(Rbarker)[0], doRB = INTEGER(RRB)[0];
  int start_initial = INTEGER(Rstart)[0];
  int i, j, c;

  PrecomputeData(REAL(RXwork), REAL(RYwork), REAL(Rweights), &d.XtXwork, &d.XtYwork,
                 &d.XtX, &d.XtY, &d.yty, &d.SSY, p, nobs, 1);

  struct Var *vars = (struct Var *) R_alloc(p, sizeof(struct Var));
  d.vars = vars;
  double *probs = REAL(Rprobs);
  int n = sortvars(vars, probs, p);
  d.noInclusionIs1 = no_prior_inclusion_is_1(p, probs);
  for (i = n; i < p; i++) REAL(MCMCprobs)[vars[i].index] = probs[vars[i].index];
  for (i = n; i < p; i++) REAL(RBprobs)[vars[i].index] = probs[vars[i].index];
  for (i = 0; i < n; i++) {
    REAL(MCMCprobs)[vars[i].index] = 0.0;
    REAL(RBprobs)[vars[i].index] = 0.0;
  }

  const char *family = CHAR(STRING_ELT(getListElement(modelprior, "family"), 0));
  int bernoulli = (strcmp(family, "Bernoulli") == 0);
  double *hyper = REAL(getListElement(modelprior, "hyper.parameters"));

  SEXP Rse_m = NULL, Rcoef_m = NULL, Rmodel_m = NULL;
  d.RSquareFull = CalculateRSquareFull(d.XtY, d.XtX, d.XtXwork, d.XtYwork, Rcoef_m,
                                       Rse_m, p, nobs, d.yty, d.SSY);
  GetRNGstate();

  int *S = (int *) R_alloc(p, sizeof(int)), *posS = (int *) R_alloc(p, sizeof(int));
  double *Awork = NULL;
  double *bwork = (double *) R_alloc(p, sizeof(double));
  double *betawork = (double *) R_alloc(p, sizeof(double));
  double *wwork = (double *) R_alloc(p, sizeof(double));
  double *condc = (double *) R_alloc((size_t) K * (n + 1), sizeof(double));
  int *cstatus = (int *) R_alloc(K, sizeof(int));
  for (c = 0; c < K; c++) cstatus[c] = 0;

  /* the estimates of the inclusion probabilities: h until the first
     adaptation, as in their code */
  double hbar = asi_prior_inclusion(vars, n, p, modelprior, d.noInclusionIs1, S);
  double *pip = (double *) R_alloc(n + 1, sizeof(double));
  double *sumcond = (double *) R_alloc(n + 1, sizeof(double));
  double *Aprob = (double *) R_alloc(n + 1, sizeof(double));
  double *Dprob = (double *) R_alloc(n + 1, sizeof(double));
  double *lodds = (double *) R_alloc(n + 1, sizeof(double));
  for (i = 0; i < n; i++) { pip[i] = hbar; sumcond[i] = 0.0; }

  /* omega: the centre and the two perturbed values of Kiefer-Wolfowitz */
  double eps = 0.1 / (double) (n > 0 ? n : 1);
  double omega[3], citer = 1.0;
  omega[0] = REAL(Romega)[0];
  int npos = K / 2, nneg = K - npos;
  if (omega_adapt == 1) {
    double lo = logit_e(omega[0], eps);
    omega[0] = inv_logit_e(lo, eps);
    omega[1] = inv_logit_e(lo - citer, eps);
    omega[2] = inv_logit_e(lo + citer, eps);
  } else {
    omega[1] = omega[2] = omega[0];
  }
  int *perm = (int *) R_alloc(K, sizeof(int)), *ispos = (int *) R_alloc(K, sizeof(int));

  int **cmodel = (int **) R_alloc(K, sizeof(int *));
  int *cpm = (int *) R_alloc(K, sizeof(int)), *cloc = (int *) R_alloc(K, sizeof(int));
  double *cpost = (double *) R_alloc(K, sizeof(double));
  int *bestmodel = INTEGER(Rbestmodel);
  int *temp = ivecalloc(p), *kset = ivecalloc(n + 1);
  int nUnique = 0, nsamples = 0, nRB = 0;
  double logmarg_m, shrinkage_m, mse_m, R2_m, logprior_m;
  int rank_m, *model_m;
  d.cache = model_cache_create(n, REAL(RcacheMB)[0]);

  for (c = 0; c < K; c++) {
    cmodel[c] = (int *) R_alloc(p, sizeof(int));
    for (i = n; i < p; i++) cmodel[c][vars[i].index] = (int) vars[i].prob;
    int pm = 0, tries = 0;
    do {
      for (i = 0; i < n; i++) {
        j = vars[i].index;
        cmodel[c][j] = (tries < 100 && !start_initial) ? (unif_rand() < hbar)
                                                        : bestmodel[j];
      }
      pm = heredity_repair(cmodel[c], p, Rparents);
      tries++;
    } while (tries <= 100 &&
             asi_logprior(cmodel[c], pm, p, modelprior, d.noInclusionIs1, Rparents) == R_NegInf);
    cpm[c] = pm;
    int cw, found = model_cache_lookup(d.cache, cmodel[c], vars, &logmarg_m, &cw);
    if (found && cw >= 0) {
      cloc[c] = cw;
      cpost[c] = REAL(Rlogmarg)[cw] + REAL(priorprobs)[cw];
      continue;
    }
    logprior_m = asi_logprior(cmodel[c], pm, p, modelprior, d.noInclusionIs1, Rparents);
    if (logprior_m == R_NegInf) error("initial model has 0 prior probabilty\n");
    PROTECT(Rmodel_m = allocVector(INTSXP, pm));
    PROTECT(Rcoef_m = NEW_NUMERIC(pm));
    PROTECT(Rse_m = NEW_NUMERIC(pm));
    model_m = GetModel_m(Rmodel_m, cmodel[c], p);
    R2_m = lm_fit_marginal(Rcoef_m, Rse_m, d.XtY, d.XtX, model_m, d.XtYwork, d.XtXwork,
                           d.yty, d.SSY, pm, p, nobs, 0, &mse_m, &rank_m, d.pivot, d.tol,
                           d.alpha, d.imethod, d.RSquareFull, &logmarg_m, &shrinkage_m);
    d.nevals += 1.0;
    model_cache_store(d.cache, cmodel[c], vars, nUnique, logmarg_m);
    INTEGER(modeldim)[nUnique] = pm;
    INTEGER(rank)[nUnique] = rank_m;
    SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage,
                priorprobs, Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m, beta, se,
                modelspace, mse, R2, nUnique);
    cloc[c] = nUnique;
    cpost[c] = logmarg_m + logprior_m;
    ++nUnique;
  }

  int Bc = (INTEGER(BURNIN_Iterations)[0] + K - 1) / K;
  int Mc = (INTEGER(MCMC_Iterations)[0] + K - 1) / K;
  int total = Bc + Mc;
  double totalaccept = 0.0, totalchange = 0.0, esjd = 0.0, nesjd = 0.0;

  for (int it = 1; it <= total; it++) {
    /* the neighbourhood probabilities and log odds of the estimates */
    for (i = 0; i < n; i++) {
      double pr = pip[i];
      Aprob[i] = fmin2(1.0, pr / (1.0 - pr));
      Dprob[i] = fmin2(1.0, (1.0 - pr) / pr);
      lodds[i] = log(pr) - log1p(-pr);
    }
    /* Kiefer-Wolfowitz: half of the chains, at random, use omega + c */
    if (omega_adapt == 1) {
      for (c = 0; c < K; c++) { perm[c] = c; ispos[c] = 0; }
      for (c = 0; c < npos; c++) {
        int r = c + (int) (unif_rand() * (K - c));
        if (r >= K) r = K - 1;
        int t = perm[c]; perm[c] = perm[r]; perm[r] = t;
        ispos[perm[c]] = 1;
      }
    }
    double esjd_pos = 0.0, esjd_neg = 0.0, accsum = 0.0;

    for (c = 0; c < K; c++) {
      double om = (omega_adapt == 1) ? (ispos[c] ? omega[2] : omega[1]) : omega[0];
      /* the neighbourhood, in a random order */
      int nk = 0;
      for (i = 0; i < n; i++) {
        double eta = cmodel[c][vars[i].index] ? Dprob[i] : Aprob[i];
        if (unif_rand() < eta) kset[nk++] = i;
      }
      for (i = nk - 1; i > 0; i--) {
        int r = (int) (unif_rand() * (i + 1));
        if (r > i) r = i;
        int t = kset[i]; kset[i] = kset[r]; kset[r] = t;
      }
      double accept = 1.0;
      int JD = 0;
      if (nk > 0) {
        memcpy(temp, cmodel[c], p * sizeof(int));
        int pt = cpm[c];
        double lpt = cpost[c], lfwd = 0.0, lrev = 0.0, keepw = balance(0.0, barker);
        for (int s = 0; s < nk; s++) {
          i = kset[s];
          j = vars[i].index;
          int old = temp[j];
          temp[j] = 1 - old;
          pt += old ? -1 : 1;
          double lp2 = parni_logpost(temp, pt, &d, it);
          /* log of r: the posterior ratio times (pi/(1-pi))^(2 gamma_j - 1) */
          double x = (lp2 == R_NegInf) ? R_NegInf
            : lp2 - lpt + (old ? lodds[i] : -lodds[i]);
          double pc = om * balance(x, barker), pk = (1.0 - om) * keepw;
          double Z = pc + pk, Zrev;
          if (unif_rand() * Z < pc) {
            lpt = lp2;
            ++JD;
            Zrev = om * balance(-x, barker) + pk;
          } else {
            temp[j] = old;
            pt += old ? 1 : -1;
            Zrev = Z;
          }
          lfwd += log(Z);
          lrev += log(Zrev);
        }
        if (JD > 0) {
          accept = fmin2(1.0, exp(lfwd - lrev));
          totalchange += 1.0;
          totalaccept += accept;
          if (unif_rand() < accept) {
            int cw;
            int found = model_cache_lookup(d.cache, temp, vars, &logmarg_m, &cw);
            if (!(found && cw >= 0)) {
              logprior_m = asi_logprior(temp, pt, p, modelprior, d.noInclusionIs1,
                                        Rparents);
              PROTECT(Rmodel_m = allocVector(INTSXP, pt));
              PROTECT(Rcoef_m = NEW_NUMERIC(pt));
              PROTECT(Rse_m = NEW_NUMERIC(pt));
              model_m = GetModel_m(Rmodel_m, temp, p);
              R2_m = lm_fit_marginal(Rcoef_m, Rse_m, d.XtY, d.XtX, model_m, d.XtYwork,
                                     d.XtXwork, d.yty, d.SSY, pt, p, nobs, it, &mse_m,
                                     &rank_m, d.pivot, d.tol, d.alpha, d.imethod,
                                     d.RSquareFull, &logmarg_m, &shrinkage_m);
              model_cache_store(d.cache, temp, vars, nUnique, logmarg_m);
              INTEGER(modeldim)[nUnique] = pt;
              INTEGER(rank)[nUnique] = rank_m;
              INTEGER(Rcounts)[nUnique] = 0;
              SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg,
                          shrinkage, priorprobs, Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,
                          beta, se, modelspace, mse, R2, nUnique);
              cw = nUnique;
              ++nUnique;
            }
            memcpy(cmodel[c], temp, p * sizeof(int));
            cstatus[c] = 0;
            cpm[c] = pt;
            cloc[c] = cw;
            cpost[c] = lpt;
          }
        }
      }
      if (omega_adapt == 1) {
        if (ispos[c]) esjd_pos += accept * JD; else esjd_neg += accept * JD;
      }
      accsum += accept;
      if (it > Bc) { esjd += accept * JD; nesjd += 1.0; }

      /* the Rao-Blackwellized conditionals of the current model: in the
         burnin for the adaptation, and after it for probne0.RB */
      int counted = (it > Bc) && ((it - Bc) % thin == 0);
      double *cond = condc + (size_t) c * (n + 1);
      if ((it <= Bc || (doRB && counted)) && cstatus[c] == 0) {
        cstatus[c] = asi_conditionals(cmodel[c], cpm[c], vars, n, p, nobs, d.XtX,
                                      d.XtY, d.yty, d.SSY, d.alpha, d.imethod,
                                      d.RSquareFull, modelprior, d.noInclusionIs1,
                                      bernoulli, hyper, S, posS, Awork, bwork,
                                      betawork, wwork, cond, NULL) ? 1 : -1;
        if (cstatus[c] == 1) heredity_conditionals(cmodel[c], vars, n, Rparents, cond);
      }
      if (it <= Bc) {
        for (i = 0; i < n; i++)
          sumcond[i] += ((cstatus[c] == 1) ? cond[i]
                         : (double) cmodel[c][vars[i].index]) / (double) K;
      }
      if (doRB && counted) {
        for (i = 0; i < n; i++)
          REAL(RBprobs)[vars[i].index] += (cstatus[c] == 1) ? cond[i]
            : (double) cmodel[c][vars[i].index];
        ++nRB;
      }
      if (counted) {
        INTEGER(Rcounts)[cloc[c]] += 1;
        for (i = 0; i < n; i++)
          REAL(MCMCprobs)[vars[i].index] += (double) cmodel[c][vars[i].index];
        nsamples++;
      }

      if (nUnique >= nModels) {
        nModels = grow_nModels(nModels, expand, nModelsMax, nUnique,
                               (total - it + 1) * K);
        modelspace = resizeVector(modelspace, nModels); SET_VECTOR_ELT(ANS, 1, modelspace);
        Rlogmarg = resizeVector(Rlogmarg, nModels); SET_VECTOR_ELT(ANS, 2, Rlogmarg);
        modelprobs = resizeVector(modelprobs, nModels); SET_VECTOR_ELT(ANS, 3, modelprobs);
        priorprobs = resizeVector(priorprobs, nModels); SET_VECTOR_ELT(ANS, 4, priorprobs);
        sampleprobs = resizeVector(sampleprobs, nModels); SET_VECTOR_ELT(ANS, 5, sampleprobs);
        mse = resizeVector(mse, nModels); SET_VECTOR_ELT(ANS, 6, mse);
        beta = resizeVector(beta, nModels); SET_VECTOR_ELT(ANS, 7, beta);
        se = resizeVector(se, nModels); SET_VECTOR_ELT(ANS, 8, se);
        shrinkage = resizeVector(shrinkage, nModels); SET_VECTOR_ELT(ANS, 9, shrinkage);
        modeldim = resizeVector(modeldim, nModels); SET_VECTOR_ELT(ANS, 10, modeldim);
        R2 = resizeVector(R2, nModels); SET_VECTOR_ELT(ANS, 11, R2);
        rank = resizeVector(rank, nModels); SET_VECTOR_ELT(ANS, 12, rank);
        Rcounts = resizeVector(Rcounts, nModels); SET_VECTOR_ELT(ANS, 13, Rcounts);
      }
    }

    /* the estimates of the inclusion probabilities, in the burnin */
    if (it <= Bc) {
      for (i = 0; i < n; i++)
        pip[i] = kappa + (1.0 - 2.0 * kappa) * sumcond[i] / (double) it;
    }
    /* omega */
    if (omega_adapt == 1 && npos > 0 && nneg > 0) {
      double ai = pow((double) it, phi_a), ci = pow((double) it, phi_c);
      double pre = logit_e(omega[0], eps) +
        ai * (esjd_pos / npos - esjd_neg / nneg) / (2.0 * ci);
      ci = pow((double) (it + 1), phi_c);
      double cur = inv_logit_e(pre, eps), maxinc = 0.2;
      if (cur - omega[0] > maxinc) pre = logit_e(omega[0] + maxinc, eps);
      else if (omega[0] - cur > maxinc) pre = logit_e(omega[0] - maxinc, eps);
      omega[0] = inv_logit_e(pre, eps);
      omega[1] = inv_logit_e(pre - ci, eps);
      omega[2] = inv_logit_e(pre + ci, eps);
    } else if (omega_adapt == 2) {
      double ai = pow((double) it, phi_a);
      omega[0] = inv_logit_e(logit_e(omega[0], eps) + ai * (accsum / K - phi_c), eps);
      omega[1] = omega[2] = omega[0];
    }
  }

  for (i = 0; i < n; i++) {
    if (nsamples > 0) REAL(MCMCprobs)[vars[i].index] /= (double) nsamples;
    if (nRB > 0) REAL(RBprobs)[vars[i].index] /= (double) nRB;
  }
  if (!doRB) SET_VECTOR_ELT(ANS, 16, R_NilValue);
  compute_modelprobs(modelprobs, Rlogmarg, priorprobs, nUnique);
  compute_margprobs(modelspace, modeldim, modelprobs, probs, nUnique, p);
  INTEGER(NumUnique)[0] = nUnique;
  REAL(Raccept)[0] = (totalchange > 0) ? totalaccept / totalchange : NA_REAL;
  REAL(Romegaout)[0] = omega[0];
  REAL(Rnevals)[0] = d.nevals;
  REAL(Resjd)[0] = (nesjd > 0) ? esjd / nesjd : NA_REAL;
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
  PutRNGstate();
  UNPROTECT(nProtected);
  return ANS;
}
