// Copyright (c) 2026 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
// The Adaptively Scaled Individual adaptation (ASI) sampler of Griffin,
// Latuszynski and Steel (2021, Biometrika 108, 53-69; "In search of lost
// mixing time: adaptive Markov chain Monte Carlo schemes for Bayesian
// variable selection with very large p"), following their Matlab code
// (ASI_sampler.m, Version 3.0, without tempering or the update of g) as
// closely as possible, with the priors, marginal likelihoods and storage of
// models of bas.lm().
//
// K chains (numbofreps) start from models drawn with the prior inclusion
// probability w.  Each proposes, independently for each variable j, to add
// it (if excluded) with probability A_j or to drop it (if included) with
// probability D_j, where
//   A_j = zeta pi_j min(1/pi_j, 1/(1 - pi_j)),
//   D_j = zeta (1 - pi_j) min(1/pi_j, 1/(1 - pi_j)),
// pi_j = 0.0001 + 0.9998 x (the current estimate of the inclusion
// probability).  The chains share the estimates and zeta, which is adapted by
// Robbins-Monro (step 2 / it^0.55) to the target acceptance rate tau.  In the
// burnin the estimates are the averages of the Rao-Blackwellized conditional
// probabilities p(gamma_j = 1 | gamma_{-j}, Y) of the current models
// (computed for all j with rank-one updates of the inverse of X_g'X_g), and
// after it of the indicators.  With adapt = 1 (adap_type = 1 of their code,
// as in their examples) the adaptation continues after the burnin; with 0 it
// stops at the end of the burnin.  The estimates of the inclusion
// probabilities are the frequencies after the burnin.
//
// Returns the components of mcmc_grow() with, in addition, the acceptance
// rate and final zeta and, with RB = 1 (an extension, not in their code),
// probne0.RB: the averages after the burnin of the conditional probabilities.

#include "bas.h"



/* the logistic function, without overflow */
static inline double inv_logit(double x) {
  return (x >= 0) ? 1.0 / (1.0 + exp(-x)) : exp(x) / (1.0 + exp(x));
}

/* the conditional probabilities p(gamma_j = 1 | gamma_{-j}, Y) of the
   sampled variables (vars[0], ..., vars[n-1]), from the model, with RSS of
   the models with variable j added or dropped from rank-one updates of
   A^{-1}, A = X_g'X_g.  Returns 0 (and leaves cond) if A is not positive
   definite.  Also used by AMCMC (lm_amcmc_growable.c) in its burnin, with
   cache, the hash table of the log marginal likelihoods of the models
   visited, from which the marginal likelihoods of the model and its
   neighbours are taken when there and to which those computed are added
   (ASI passes NULL).  asi_conditionals_lo() also returns, if lodds is
   not NULL, the log odds log p(gamma_j = 1 | .) - log p(gamma_j = 0 | .)
   (+-Inf when one of the two models has prior probability 0), which TGS
   needs where cond rounds to 0 or 1. */
int asi_conditionals(int *model, int pm, struct Var *vars, int n,
                            int p, int nobs, XtXmat *XtX, double *XtY,
                            double yty, double SSY, double alpha, int method,
                            double RSquareFull, SEXP modelprior,
                            int noInclusionIs1, int bernoulli, double *hyper,
                            int *S, int *posS, double *A, double *b,
                            double *beta, double *w, double *cond,
                            model_cache *cache)
{
  return asi_conditionals_lo(model, pm, vars, n, p, nobs, XtX, XtY, yty, SSY, alpha,
                             method, RSquareFull, modelprior, noInclusionIs1, bernoulli,
                             hyper, S, posS, A, b, beta, w, cond, NULL, cache);
}

int asi_conditionals_lo(int *model, int pm, struct Var *vars, int n,
                        int p, int nobs, XtXmat *XtX, double *XtY,
                        double yty, double SSY, double alpha, int method,
                        double RSquareFull, SEXP modelprior,
                        int noInclusionIs1, int bernoulli, double *hyper,
                        int *S, int *posS, double *A, double *b,
                        double *beta, double *w, double *cond, double *lodds,
                        model_cache *cache)
{
  int k = 0, i, j, l, info = 0, inc = 1;
  double one = 1.0, zero = 0.0;
  for (j = 0; j < p; j++) {
    posS[j] = -1;
    if (model[j] == 1) { posS[j] = k; S[k++] = j; }
  }
  /* lazy X'X: the columns of the model's variables (x_S'x_j for every j) */
  if (XtX->dense == NULL) for (i = 0; i < k; i++) xtx_column(XtX, S[i]);
  /* A: k x k, from X'X's workspace (the argument is not used) */
  A = xtx_work(XtX, (size_t) (k > 0 ? k : 1) * (k > 0 ? k : 1), 1);
  /* the ridge priors: A = X_g'X_g + I/g on the columns other than the
     intercept (column 0), with the log determinant updated with the RSS.
     With a prior on g (half-Cauchy, hyper-g) the conditionals use g at its
     posterior mode for the model (a plug-in: these conditionals only train
     the proposal of the burnin of AMCMC; bas.lm() refuses them as estimates
     of the inclusion probabilities), and the table of marginal likelihoods
     is not used, as they depend on that g. */
  int ridge = IS_RIDGE(method);
  double g = alpha, lam = 0.0, nw = xtx_el(XtX, 0, 0);
  if (ridge && method != RIDGE_FIXED) {
    int q = 0, qn = k - (posS[0] >= 0);
    for (i = 0; i < k; i++) {
      if (S[i] == 0) continue;
      b[q] = XtY[S[i]];
      int ql = 0;
      for (l = 0; l < k; l++) {
        if (S[l] == 0) continue;
        A[ql * qn + q] = xtx_el(XtX, S[i], S[l]);
        ql++;
      }
      q++;
    }
    g = ridge_hc_gmode(A, b, q, nobs, SSY, method, alpha);
    cache = NULL;
  }
  if (ridge) lam = 1.0 / g;
  for (i = 0; i < k; i++) {
    b[i] = XtY[S[i]];
    for (l = 0; l < k; l++) A[l * k + i] = xtx_el(XtX, S[i], S[l]);
    if (ridge && S[i] != 0) A[i * k + i] += lam;
  }
  F77_NAME(dpotrf)("U", &k, A, &k, &info FCONE);
  if (info != 0) return 0;
  /* the log determinant of the centred A (the intercept's block is nw) */
  double logdet = 0.0;
  if (ridge) {
    for (i = 0; i < k; i++) logdet += 2.0 * log(A[i * k + i]);
    if (posS[0] >= 0) logdet -= log(nw);
  }
  F77_NAME(dpotri)("U", &k, A, &k, &info FCONE);
  if (info != 0) return 0;
  for (i = 0; i < k; i++)            /* symmetrize the inverse */
    for (l = 0; l < i; l++) A[l * k + i] = A[i * k + l];
  F77_NAME(dgemv)("N", &k, &k, &one, A, &k, b, &inc, &zero, beta, &inc FCONE);
  double RSS = yty, lm0, lmj, shr, R2;
  for (i = 0; i < k; i++) RSS -= b[i] * beta[i];
  int q0 = k - (posS[0] >= 0);
  R2 = (k <= 1) ? 0.0 : 1.0 - RSS / SSY;
  if (R2 < 0.0) R2 = 0.0;
  int cw;
  if (!model_cache_lookup(cache, model, vars, &lm0, &cw)) {
    if (ridge) lm0 = ridge_logBF_fixed(q0, logdet, RSS, nobs, g, SSY);
    else gexpectations(p, k, nobs, R2, alpha, method, RSquareFull, SSY, &lm0, &shr);
  }
  double lp0 = compute_prior_probs(model, pm, p, modelprior, noInclusionIs1);
  double lp_plus = 0.0, lp_minus = 0.0;
  if (!bernoulli) {
    lp_plus = compute_prior_probs(model, pm + 1, p, modelprior, noInclusionIs1);
    lp_minus = compute_prior_probs(model, pm - 1, p, modelprior, noInclusionIs1);
  }
  model_cache_set_base(cache, model, vars);
  for (i = 0; i < n; i++) {
    j = vars[i].index;
    double diff, lpj;
    /* the neighbour with variable j flipped, from the table if there */
    int cached = model_cache_lookup_flip(cache, i, &lmj, &cw);
    if (model[j] == 1) {
      /* dropped: RSS + beta_j^2 / (A^{-1})_jj, and |A| / d with
         d = 1 / (A^{-1})_jj */
      int pos = posS[j];
      if (!cached) {
        double RSSm = RSS + beta[pos] * beta[pos] / A[pos * k + pos];
        if (ridge) {
          lmj = ridge_logBF_fixed(q0 - 1, logdet + log(A[pos * k + pos]), RSSm,
                                  nobs, g, SSY);
        } else {
          R2 = (k - 1 <= 1) ? 0.0 : 1.0 - RSSm / SSY;
          if (R2 < 0.0) R2 = 0.0;
          gexpectations(p, k - 1, nobs, R2, alpha, method, RSquareFull, SSY, &lmj, &shr);
        }
      }
      lpj = bernoulli ? lp0 - log(hyper[j]) + log1p(-hyper[j]) : lp_minus;
      diff = (lm0 + lp0) - (lmj + lpj);
    } else {
      /* added: d = x_j'x_j (+ 1/g) - u'A^{-1}u, e = x_j'y - u'beta,
         RSS - e^2/d, and |A| d */
      if (!cached) {
        double d = xtx_el(XtX, j, j) + lam, e = XtY[j];
        for (l = 0; l < k; l++) {
          w[l] = xtx_el(XtX, S[l], j);
          e -= w[l] * beta[l];
        }
        for (l = 0; l < k; l++) {
          double Aw = 0.0;
          for (int m = 0; m < k; m++) Aw += A[m * k + l] * w[m];
          d -= w[l] * Aw;
        }
        if (ridge) {
          lmj = ridge_logBF_fixed(q0 + 1, logdet + log(d), RSS - e * e / d,
                                  nobs, g, SSY);
        } else {
          int rankj = k + 1;
          double RSSp = RSS;
          if (d > 1e-10 * xtx_el(XtX, j, j)) RSSp = RSS - e * e / d;
          else rankj = k;      /* collinear with the model: the fit is unchanged */
          R2 = 1.0 - RSSp / SSY;
          if (R2 < 0.0) R2 = 0.0;
          gexpectations(p, rankj, nobs, R2, alpha, method, RSquareFull, SSY, &lmj, &shr);
        }
      }
      lpj = bernoulli ? lp0 + log(hyper[j]) - log1p(-hyper[j]) : lp_plus;
      diff = (lmj + lpj) - (lm0 + lp0);
    }
    if (!cached) model_cache_insert_flip(cache, i, lmj);
    cond[i] = R_FINITE(diff) ? inv_logit(diff) : ((diff > 0) ? 1.0 : 0.0);
    if (lodds != NULL) lodds[i] = diff;
  }
  return 1;
}

/* the log prior, -Inf for a model that breaks heredity (force.heredity:
   ASI's and PARNI's proposals of such models are rejected) */
double asi_logprior(int *model, int pm, int p, SEXP modelprior,
                           int noInclusionIs1, SEXP Rparents) {
  if (!heredity_ok(model, Rparents)) return R_NegInf;
  return compute_prior_probs(model, pm, p, modelprior, noInclusionIs1);
}

/* the mean prior probability of inclusion of the sampled variables, from
   which the chains of ASI and PARNI draw their initial models (S: work
   space of length p) */
double asi_prior_inclusion(struct Var *vars, int n, int p, SEXP modelprior,
                           int noInclusionIs1, int *S)
{
  const char *family = CHAR(STRING_ELT(getListElement(modelprior, "family"), 0));
  int bernoulli = (strcmp(family, "Bernoulli") == 0), i;
  double *hyper = REAL(getListElement(modelprior, "hyper.parameters"));
  double wstar = 0.5;
  if (bernoulli) {
    wstar = 0.0;
    for (i = 0; i < n; i++) wstar += hyper[vars[i].index];
    wstar = (n > 0) ? wstar / n : 0.5;
  } else if (strcmp(family, "Beta-Binomial") == 0) {
    wstar = hyper[0] / (hyper[0] + hyper[1]);
  } else if (strncmp(family, "Trunc-", 6) == 0 && n > 0) {
    /* the truncated priors: the mean model size under the prior, with
       P(size k) proportional to choose(n, k) exp(log prior(k)) (0.5 would
       start the chains with half the variables: with p in the thousands,
       models too large to fit) */
    double *lw = (double *) R_alloc(n + 1, sizeof(double)), mx = R_NegInf;
    for (int k = 0; k <= n; k++) {
      lw[k] = lchoose((double) n, (double) k) +
        compute_prior_probs(S, k + (p - n), p, modelprior, noInclusionIs1);
      if (lw[k] > mx) mx = lw[k];
    }
    double sw = 0.0, sk = 0.0;
    for (int k = 0; k <= n && R_FINITE(mx); k++) {
      double w = exp(lw[k] - mx);
      sw += w; sk += k * w;
    }
    if (sw > 0.0 && R_FINITE(sk)) wstar = fmin2(fmax2(sk / sw / n, 1.0 / n), 0.5);
  }
  return wstar;
}

// [[register]]
SEXP asi_lm(SEXP Y, SEXP X, SEXP Rweights, SEXP Rprobinit, SEXP RnModels,
            SEXP incint, SEXP Ralpha, SEXP method, SEXP modelprior,
            SEXP Rbestmodel, SEXP BURNIN_Iterations, SEXP MCMC_Iterations,
            SEXP Rthin, SEXP Rpivot, SEXP Rtol, SEXP Rexpand, SEXP RnModelsMax,
            SEXP RcacheMB, SEXP Rnchains, SEXP Rtau, SEXP Rnu, SEXP Radapt,
            SEXP RRB, SEXP Rstart, SEXP Rparents)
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

  SEXP ANS = PROTECT(allocVector(VECSXP, 19)); ++nProtected;
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 19)); ++nProtected;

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
  SEXP Rzeta = allocVector(REALSXP, 1);
  SET_VECTOR_ELT(ANS, 18, Rzeta);
  SET_STRING_ELT(ANS_names, 18, mkChar("zeta"));
  setAttrib(ANS, R_NamesSymbol, ANS_names);

  SEXP RXwork = PROTECT(duplicate(X)); nProtected++;
  SEXP RYwork = PROTECT(duplicate(Y)); nProtected++;
  int pivot = LOGICAL(Rpivot)[0];
  double tol = REAL(Rtol)[0];
  int nobs = LENGTH(Y);
  int p = INTEGER(getAttrib(X, R_DimSymbol))[1];
  double alpha = REAL(Ralpha)[0];
  int thin = INTEGER(Rthin)[0];
  int K = INTEGER(Rnchains)[0];
  double tau = REAL(Rtau)[0], nu = REAL(Rnu)[0];
  /* adapt: 1 throughout (adap_type = 1 of Griffin et al.), 0 in the burnin
     only (adap_type = 0); RB: also average the conditionals after the burnin
     (probne0.RB; not in Griffin et al.) */
  int adapt_always = INTEGER(Radapt)[0], doRB = INTEGER(RRB)[0];
  /* start: 0 the chains start from models drawn with the prior inclusion
     probability (as in ASI_sampler.m), 1 all at the initial model */
  int start_initial = INTEGER(Rstart)[0];
  int imethod = INTEGER(method)[0];
  int i, j, c;

  XtXmat *XtX;
  double *XtXwork, *XtYwork, *XtY, yty = 0.0, SSY;
  PrecomputeData(REAL(RXwork), REAL(RYwork), REAL(Rweights), &XtXwork, &XtYwork,
                 &XtX, &XtY, &yty, &SSY, p, nobs, 1);

  struct Var *vars = (struct Var *) R_alloc(p, sizeof(struct Var));
  double *probs = REAL(Rprobs);
  int n = sortvars(vars, probs, p);
  int noInclusionIs1 = no_prior_inclusion_is_1(p, probs);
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
  double RSquareFull = CalculateRSquareFull(XtY, XtX, XtXwork, XtYwork, Rcoef_m,
                                            Rse_m, p, nobs, yty, SSY);
  GetRNGstate();

  /* work space for the conditionals */
  int *S = (int *) R_alloc(p, sizeof(int)), *posS = (int *) R_alloc(p, sizeof(int));
  double *Awork = NULL;  /* asi_conditionals() uses X'X's workspace */
  double *bwork = (double *) R_alloc(p, sizeof(double));
  double *betawork = (double *) R_alloc(p, sizeof(double));
  double *wwork = (double *) R_alloc(p, sizeof(double));
  /* the conditionals of each chain's current model, which are reused while
     the chain stays there (status: 1 computed, -1 X_g'X_g singular, 0 to
     compute) */
  double *condc = (double *) R_alloc((size_t) K * (n + 1), sizeof(double));
  int *cstatus = (int *) R_alloc(K, sizeof(int));
  for (c = 0; c < K; c++) cstatus[c] = 0;

  /* shared adaptation, as in ASI_sampler.m: the running sums of the
     estimated PIPs (none at the start, so that the first iteration makes no
     proposal) and logit zeta, starting from nu / (w p) with w the prior
     probability of inclusion */
  double *sumpi = (double *) R_alloc(n + 1, sizeof(double));
  double countpi = 0.0;
  for (i = 0; i < n; i++) sumpi[i] = 0.0;
  double wstar = asi_prior_inclusion(vars, n, p, modelprior, noInclusionIs1, S);
  double loga = 0.1 / (double) (n > 0 ? n : 1), logb = 1.0 - loga;
  double zetahat = nu / (wstar * (double) (n > 0 ? n : 1));
  if (zetahat > 1.0) zetahat = 0.1;
  if (zetahat <= loga) zetahat = 2.0 * loga;
  /* inside (a, 1 - a), where its logit is finite (zetahat = 1, e.g. with a
     prior mean size of nu, gave an infinite logit and a chain that did not
     move) */
  if (zetahat >= logb) zetahat = 1.0 - 2.0 * loga;
  double logitzeta = log(zetahat - loga) - log(logb - zetahat);
  double *Aprob = (double *) R_alloc(n + 1, sizeof(double));
  double *Dprob = (double *) R_alloc(n + 1, sizeof(double));

  /* the chains: models, their log posteriors and where they are stored */
  int **cmodel = (int **) R_alloc(K, sizeof(int *));
  int *cpm = (int *) R_alloc(K, sizeof(int)), *cloc = (int *) R_alloc(K, sizeof(int));
  double *cpost = (double *) R_alloc(K, sizeof(double));
  int *bestmodel = INTEGER(Rbestmodel);
  int *newmodel = ivecalloc(p);
  int nUnique = 0, nsamples = 0, nRB = 0;
  double logmarg_m, shrinkage_m, mse_m, R2_m, logprior_m;
  int rank_m, *model_m;
  model_cache *cache = model_cache_create(n, REAL(RcacheMB)[0]);

  for (c = 0; c < K; c++) {
    cmodel[c] = (int *) R_alloc(p, sizeof(int));
    for (i = n; i < p; i++) cmodel[c][vars[i].index] = (int) vars[i].prob;
    /* a model from the prior inclusion probability w (redrawn if it has
       prior probability 0, eventually the initial model) */
    int pm = 0, tries = 0;
    do {
      for (i = 0; i < n; i++) {
        j = vars[i].index;
        cmodel[c][j] = (tries < 100 && !start_initial) ? (unif_rand() < wstar)
                                                        : bestmodel[j];
      }
      /* with heredity, the largest submodel of the draw that satisfies it */
      pm = heredity_repair(cmodel[c], p, Rparents);
      tries++;
    } while (tries <= 100 &&
             asi_logprior(cmodel[c], pm, p, modelprior, noInclusionIs1, Rparents) == R_NegInf);
    cpm[c] = pm;
    int cw, found = model_cache_lookup(cache, cmodel[c], vars, &logmarg_m, &cw);
    if (found && cw >= 0) {
      cloc[c] = cw;
      cpost[c] = REAL(Rlogmarg)[cw] + REAL(priorprobs)[cw];
      continue;
    }
    logprior_m = asi_logprior(cmodel[c], pm, p, modelprior, noInclusionIs1, Rparents);
    if (logprior_m == R_NegInf) error("initial model has 0 prior probabilty\n");
    PROTECT(Rmodel_m = allocVector(INTSXP, pm));
    PROTECT(Rcoef_m = NEW_NUMERIC(pm));
    PROTECT(Rse_m = NEW_NUMERIC(pm));
    model_m = GetModel_m(Rmodel_m, cmodel[c], p);
    R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY,
                    pm, p, nobs, 0, &mse_m, &rank_m, pivot, tol,
                    alpha, imethod, RSquareFull, &logmarg_m, &shrinkage_m);
    model_cache_store(cache, cmodel[c], vars, nUnique, logmarg_m);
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
  double totalaccept = 0.0, totalchange = 0.0;

  for (int it = 1; it <= total; it++) {
    for (c = 0; c < K; c++) {
      /* the proposal probabilities */
      double zeta = inv_logit(logitzeta) * (logb - loga) + loga;
      for (i = 0; i < n; i++) {
        double pr = 0.0001 + 0.9998 * sumpi[i] / countpi;
        double sc = zeta * fmin(1.0 / pr, 1.0 / (1.0 - pr));
        Aprob[i] = pr * sc;
        Dprob[i] = (1.0 - pr) * sc;
      }
      memcpy(newmodel, cmodel[c], p * sizeof(int));
      int change = 0, pm = cpm[c];
      double logprob = 0.0;
      int adapting = adapt_always || (it < Bc);
      for (i = 0; i < n && countpi > 0.0; i++) {
        j = vars[i].index;
        if (cmodel[c][j] == 0) {
          if (unif_rand() < Aprob[i]) {
            newmodel[j] = 1; ++pm; ++change;
            logprob += log(Dprob[i]) - log(Aprob[i]);
          }
        } else {
          if (unif_rand() < Dprob[i]) {
            newmodel[j] = 0; --pm; ++change;
            logprob += log(Aprob[i]) - log(Dprob[i]);
          }
        }
      }
      double accept = 0.0;
      if (change > 0) {
        int cw, found = model_cache_lookup(cache, newmodel, vars, &logmarg_m, &cw);
        int fitted = 0, stored = (found && cw >= 0);
        double postnew;
        if (stored) {
          postnew = REAL(Rlogmarg)[cw] + REAL(priorprobs)[cw];
        } else {
          logprior_m = asi_logprior(newmodel, pm, p, modelprior, noInclusionIs1, Rparents);
          if (logprior_m == R_NegInf) {
            postnew = R_NegInf;
          } else {
            if (!found) {
              PROTECT(Rmodel_m = allocVector(INTSXP, pm));
              PROTECT(Rcoef_m = NEW_NUMERIC(pm));
              PROTECT(Rse_m = NEW_NUMERIC(pm));
              model_m = GetModel_m(Rmodel_m, newmodel, p);
              R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork,
                              yty, SSY, pm, p, nobs, it, &mse_m, &rank_m, pivot, tol,
                    alpha, imethod, RSquareFull, &logmarg_m, &shrinkage_m);
              fitted = 1;
            }
            postnew = logmarg_m + logprior_m;
          }
        }
        double logaccept = postnew - cpost[c] + logprob;
        accept = (!R_FINITE(logaccept)) ? ((logaccept > 0) ? 1.0 : 0.0)
                                        : fmin(1.0, exp(logaccept));
        if (unif_rand() < accept) {
          if (!stored) {
            if (!fitted) {
              PROTECT(Rmodel_m = allocVector(INTSXP, pm));
              PROTECT(Rcoef_m = NEW_NUMERIC(pm));
              PROTECT(Rse_m = NEW_NUMERIC(pm));
              model_m = GetModel_m(Rmodel_m, newmodel, p);
              R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork,
                              yty, SSY, pm, p, nobs, it, &mse_m, &rank_m, pivot, tol,
                    alpha, imethod, RSquareFull, &logmarg_m, &shrinkage_m);
            }
            model_cache_store(cache, newmodel, vars, nUnique, logmarg_m);
            INTEGER(modeldim)[nUnique] = pm;
            INTEGER(rank)[nUnique] = rank_m;
            INTEGER(Rcounts)[nUnique] = 0;
            SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg,
                        shrinkage, priorprobs, Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,
                        beta, se, modelspace, mse, R2, nUnique);
            cw = nUnique;
            ++nUnique;
          }
          memcpy(cmodel[c], newmodel, p * sizeof(int));
          cstatus[c] = 0;
          cpm[c] = pm;
          cloc[c] = cw;
          cpost[c] = postnew;
        } else if (fitted) {
          /* rejected, but remember its marginal likelihood */
          model_cache_insert(cache, newmodel, vars, logmarg_m);
          UNPROTECT(3);
        }
        totalaccept += accept;
        totalchange += 1.0;
        /* Robbins-Monro for zeta: acceptance rate tau */
        if (adapting) logitzeta += 2.0 / pow((double) it, 0.55) * (accept - tau);
      }

      /* the adaptation of ASI_sampler.m: in the burnin the estimates of the
         PIPs average the Rao-Blackwellized conditionals of the current
         model, after it the indicators; at least one expected change, and
         logit zeta in [-3, 3] */
      int counted = (it > Bc) && ((it - Bc) % thin == 0);
      double *cond = condc + (size_t) c * (n + 1);
      int needRB = (adapting && it <= Bc) || (doRB && counted);
      if (needRB && cstatus[c] == 0) {
        cstatus[c] = asi_conditionals(cmodel[c], cpm[c], vars, n, p, nobs, XtX,
                                      XtY, yty, SSY, alpha, imethod, RSquareFull,
                                      modelprior, noInclusionIs1, bernoulli, hyper,
                                      S, posS, Awork, bwork, betawork, wwork,
                                      cond, NULL) ? 1 : -1;
        /* with heredity, a flip that breaks it has probability 0 */
        if (cstatus[c] == 1) heredity_conditionals(cmodel[c], vars, n, Rparents, cond);
      }
      if (doRB && counted) {
        for (i = 0; i < n; i++)
          REAL(RBprobs)[vars[i].index] += (cstatus[c] == 1) ? cond[i]
            : (double) cmodel[c][vars[i].index];
        ++nRB;
      }
      if (adapting) {
        for (i = 0; i < n; i++)
          sumpi[i] += (it <= Bc && cstatus[c] == 1) ? cond[i]
            : (double) cmodel[c][vars[i].index];
        countpi += 1.0;
        zeta = inv_logit(logitzeta) * (logb - loga) + loga;
        double expec = 0.0;
        for (i = 0; i < n; i++) {
          double pr = sumpi[i] / countpi;
          double sc = zeta * fmin(1.0 / pr, 1.0 / (1.0 - pr));
          expec += pr * sc * (1.0 - pr) + (1.0 - pr) * sc * pr;
        }
        if (expec < 1.0 && expec > 0.0) logitzeta -= log(expec);
        if (logitzeta < -3.0) logitzeta = -3.0;
        if (logitzeta > 3.0) logitzeta = 3.0;
      }

      if (counted) {
        INTEGER(Rcounts)[cloc[c]] += 1;
        for (i = 0; i < n; i++)
          REAL(MCMCprobs)[vars[i].index] += (double) cmodel[c][vars[i].index];
        nsamples++;
      }

      /* each step stores at most one model */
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
  REAL(Rzeta)[0] = inv_logit(logitzeta) * (logb - loga) + loga;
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
