// Copyright (c) 2026 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
// Weighted tempered Gibbs sampling (wTGS) for bas.lm, method = "TGS":
// Zanella and Roberts (2019, JRSSB 81, 489-517), Section 4.3, "Algorithm wTGS
// for BVS".  At each iteration, at the current model gamma, with
// c_j = p(gamma_j = 1 | gamma_{-j}, Y) for every sampled variable j (the
// conditionals of ASI's Rao-Blackwellization, asi_conditionals_lo()):
//   (a) choose j with probability proportional to
//       p_j(gamma) = eta_j / p(gamma_j | gamma_{-j}, Y),
//       eta_j = c_j + k / n  (n sampled variables; k = 5 in their paper),
//       where p(gamma_j | .) is the conditional probability of the current
//       value (the 1/2 of their p_j cancels);
//   (b) flip gamma_j (always: the Metropolised version of their uniform
//       tempered conditional);
//   (c) give gamma the weight 1 / Z(gamma), Z = sum_j p_j(gamma).
// The chain is reversible with respect to pi(gamma) Z(gamma) (detailed
// balance: pi(gamma) p_j(gamma) = pi(gamma_{-j}) eta_j does not depend on
// gamma_j), so the weighted averages estimate expectations under pi.  The
// estimates: probne0.RB = sum_t w_t c_j(gamma_t) / sum_t w_t (the
// Rao-Blackwellized PIPs of their Section 4.4), probne0.MCMC = sum_t w_t
// gamma_tj / sum_t w_t, and freq, the sum of the weights of each model,
// scaled to sum to the number of iterations counted.
//
// Truncated model priors: when one of the two values of gamma_j gives a
// model of prior probability 0 (log odds +-Inf), eta_j = 0, so variable j is
// not flipped there (a function of gamma_{-j}, so the chain stays reversible
// and never enters a model of probability 0; in their paper all models have
// positive probability).  Heredity is not implemented.
//
// Several chains (nchains) are run in turn, one iteration each; burnin and
// MCMC.iterations are totals over the chains, and every chain's draws after
// its burnin are pooled.  keep: 0 stores only the chains' initial models
// (the long runs of a reference need only the PIPs), 1 every model visited.

#include "bas.h"

/* log(1 / (1 + exp(-x))), without overflow */
static inline double log_inv_logit(double x) {
  return (x >= 0) ? -log1p(exp(-x)) : x - log1p(exp(x));
}

// [[register]]
SEXP tgs_lm(SEXP Y, SEXP X, SEXP Rweights, SEXP Rprobinit, SEXP RnModels,
            SEXP incint, SEXP Ralpha, SEXP method, SEXP modelprior,
            SEXP Rbestmodel, SEXP BURNIN_Iterations, SEXP MCMC_Iterations,
            SEXP Rthin, SEXP Rpivot, SEXP Rtol, SEXP Rexpand, SEXP RnModelsMax,
            SEXP RcacheMB, SEXP Rnchains, SEXP Rk, SEXP Rkeep, SEXP Rstart,
            SEXP Rparents)
{
  int K = INTEGER(Rnchains)[0];
  int nModels = initial_nModels(INTEGER(RnModels)[0]);
  /* the K initial models are stored before the loop, and each step stores
     at most one model before the check for growing the vectors */
  if (nModels < K + 1) nModels = K + 1;
  int nModelsMax = INTEGER(RnModelsMax)[0];
  double expand = REAL(Rexpand)[0];
  int keep = INTEGER(Rkeep)[0];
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
  /* the sums of the weights of each model (a double, unlike the counts of
     the other samplers) */
  SEXP Rfreq = allocVector(REALSXP, nModels);
  memset(REAL(Rfreq), 0, nModels * sizeof(double));
  SET_VECTOR_ELT(ANS, 13, Rfreq);
  SET_STRING_ELT(ANS_names, 13, mkChar("freq"));
  SEXP MCMCprobs = duplicate(Rprobinit);
  SET_VECTOR_ELT(ANS, 14, MCMCprobs);
  SET_STRING_ELT(ANS_names, 14, mkChar("probne0.MCMC"));
  SEXP NumUnique = allocVector(INTSXP, 1);
  SET_VECTOR_ELT(ANS, 15, NumUnique);
  SET_STRING_ELT(ANS_names, 15, mkChar("n.Unique"));
  SEXP RBprobs = duplicate(Rprobinit);
  SET_VECTOR_ELT(ANS, 16, RBprobs);
  SET_STRING_ELT(ANS_names, 16, mkChar("probne0.RB"));
  /* Kish's effective sample size of the weights, (sum w)^2 / sum w^2 */
  SEXP Ress = allocVector(REALSXP, 1);
  SET_VECTOR_ELT(ANS, 17, Ress);
  SET_STRING_ELT(ANS_names, 17, mkChar("ess"));
  /* the number of iterations at which X_g'X_g was singular (the chain
     stayed where it was) */
  SEXP Rsing = allocVector(INTSXP, 1);
  SET_VECTOR_ELT(ANS, 18, Rsing);
  SET_STRING_ELT(ANS_names, 18, mkChar("n.singular"));
  setAttrib(ANS, R_NamesSymbol, ANS_names);

  SEXP RXwork = PROTECT(duplicate(X)); nProtected++;
  SEXP RYwork = PROTECT(duplicate(Y)); nProtected++;
  int pivot = LOGICAL(Rpivot)[0];
  double tol = REAL(Rtol)[0];
  int nobs = LENGTH(Y);
  int p = INTEGER(getAttrib(X, R_DimSymbol))[1];
  double alpha = REAL(Ralpha)[0];
  int thin = INTEGER(Rthin)[0];
  double kw = REAL(Rk)[0];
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
  if (n < 1) error("method = \"TGS\" needs at least one variable to sample");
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
  double *bwork = (double *) R_alloc(p, sizeof(double));
  double *betawork = (double *) R_alloc(p, sizeof(double));
  double *wwork = (double *) R_alloc(p, sizeof(double));
  double *cond = (double *) R_alloc(n, sizeof(double));
  double *lodds = (double *) R_alloc(n, sizeof(double));
  double *logpj = (double *) R_alloc(n, sizeof(double));
  double *cum = (double *) R_alloc(n, sizeof(double));
  double keta = kw / (double) n;

  /* the chains: models, sizes and where they are stored (-1: not stored) */
  int **cmodel = (int **) R_alloc(K, sizeof(int *));
  int *cpm = (int *) R_alloc(K, sizeof(int)), *cloc = (int *) R_alloc(K, sizeof(int));
  int *bestmodel = INTEGER(Rbestmodel);
  int nUnique = 0, nsing = 0;
  double logmarg_m, shrinkage_m, mse_m, R2_m, logprior_m;
  int rank_m, *model_m;
  model_cache *cache = model_cache_create(n, REAL(RcacheMB)[0]);
  double wstar = asi_prior_inclusion(vars, n, p, modelprior, noInclusionIs1, S);

  for (c = 0; c < K; c++) {
    cmodel[c] = (int *) R_alloc(p, sizeof(int));
    for (i = n; i < p; i++) cmodel[c][vars[i].index] = (int) vars[i].prob;
    /* as ASI: a model from the prior inclusion probability (redrawn if it
       has prior probability 0, eventually the initial model) */
    int pm = 0, tries = 0;
    do {
      for (i = 0; i < n; i++) {
        j = vars[i].index;
        cmodel[c][j] = (tries < 100 && !start_initial) ? (unif_rand() < wstar)
                                                        : bestmodel[j];
      }
      pm = 0;
      for (j = 0; j < p; j++) pm += cmodel[c][j];
      tries++;
      /* with heredity, the largest submodel of the draw that satisfies it */
      pm = heredity_repair(cmodel[c], p, Rparents);
    } while (tries <= 100 &&
             compute_prior_probs(cmodel[c], pm, p, modelprior, noInclusionIs1) == R_NegInf);
    if (!heredity_ok(cmodel[c], Rparents))
      error("TGS: the initial model does not satisfy heredity");
    cpm[c] = pm;
    int cw, found = model_cache_lookup(cache, cmodel[c], vars, &logmarg_m, &cw);
    if (found && cw >= 0) { cloc[c] = cw; continue; }
    logprior_m = compute_prior_probs(cmodel[c], pm, p, modelprior, noInclusionIs1);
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
    ++nUnique;
  }

  int Bc = (INTEGER(BURNIN_Iterations)[0] + K - 1) / K;
  int Mc = (INTEGER(MCMC_Iterations)[0] + K - 1) / K;
  int total = Bc + Mc;
  double sumw = 0.0, sumw2 = 0.0;
  int nsamples = 0;

  for (int it = 1; it <= total; it++) {
    for (c = 0; c < K; c++) {
      int *model = cmodel[c];
      int ok = asi_conditionals_lo(model, cpm[c], vars, n, p, nobs, XtX, XtY, yty, SSY,
                                   alpha, imethod, RSquareFull, modelprior,
                                   noInclusionIs1, bernoulli, hyper, S, posS, NULL,
                                   bwork, betawork, wwork, cond, lodds, cache);
      /* with heredity, a flip that breaks it has probability 0 (eta_j = 0)
         and its conditional is 0 or 1 */
      if (ok) heredity_conditionals_lo(model, vars, n, Rparents, cond, lodds);
      int counted = (it > Bc) && ((it - Bc) % thin == 0);
      if (!ok) {
        /* X_g'X_g singular (the chain reached a model whose columns are
           collinear, possible when p >= n): its conditionals are not
           defined */
        nsing++;
        error("TGS: X'X of the current model (size %d) is singular: collinear "
              "columns, or p >= n (use a model prior truncated below the rank "
              "of X)", cpm[c]);
      }
      /* log p_j = log(c_j + k/n) - log p(gamma_j = current | .), eta_j = 0
         when a value of gamma_j has prior probability 0 */
      double mx = R_NegInf;
      for (i = 0; i < n; i++) {
        j = vars[i].index;
        double lo = lodds[i];
        if (!R_FINITE(lo)) { logpj[i] = R_NegInf; continue; }
        double lcur = model[j] ? log_inv_logit(lo) : log_inv_logit(-lo);
        logpj[i] = log(cond[i] + keta) - lcur;
        if (logpj[i] > mx) mx = logpj[i];
      }
      if (mx == R_NegInf) error("TGS: no variable can be flipped");
      double s = 0.0;
      for (i = 0; i < n; i++) {
        s += (logpj[i] == R_NegInf) ? 0.0 : exp(logpj[i] - mx);
        cum[i] = s;
      }
      double logZ = mx + log(s);
      if (counted) {
        double wt = exp(-logZ);   /* Z >= k, so wt <= 1/k */
        sumw += wt; sumw2 += wt * wt;
        for (i = 0; i < n; i++) {
          j = vars[i].index;
          REAL(RBprobs)[j] += wt * cond[i];
          REAL(MCMCprobs)[j] += wt * (double) model[j];
        }
        if (cloc[c] >= 0) REAL(Rfreq)[cloc[c]] += wt;
        nsamples++;
      }
      /* (a) choose the variable, (b) flip it */
      double u = unif_rand() * s;
      int pick = 0;
      while (pick < n - 1 && cum[pick] <= u) pick++;
      /* rounding: never a variable with p_j = 0 */
      while (pick > 0 && logpj[pick] == R_NegInf) pick--;
      while (pick < n - 1 && logpj[pick] == R_NegInf) pick++;
      j = vars[pick].index;
      model[j] = 1 - model[j];
      cpm[c] += model[j] ? 1 : -1;
      int pm = cpm[c];
      int cw, found = model_cache_lookup(cache, model, vars, &logmarg_m, &cw);
      if (found && cw >= 0) {
        cloc[c] = cw;
      } else if (keep) {
        logprior_m = compute_prior_probs(model, pm, p, modelprior, noInclusionIs1);
        PROTECT(Rmodel_m = allocVector(INTSXP, pm));
        PROTECT(Rcoef_m = NEW_NUMERIC(pm));
        PROTECT(Rse_m = NEW_NUMERIC(pm));
        model_m = GetModel_m(Rmodel_m, model, p);
        R2_m = lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork,
                               yty, SSY, pm, p, nobs, it, &mse_m, &rank_m, pivot, tol,
                               alpha, imethod, RSquareFull, &logmarg_m, &shrinkage_m);
        model_cache_store(cache, model, vars, nUnique, logmarg_m);
        REAL(Rfreq)[nUnique] = 0.0;   /* the slots added by growing are not zeroed */
        INTEGER(modeldim)[nUnique] = pm;
        INTEGER(rank)[nUnique] = rank_m;
        SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg,
                    shrinkage, priorprobs, Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,
                    beta, se, modelspace, mse, R2, nUnique);
        cloc[c] = nUnique;
        ++nUnique;
      } else {
        cloc[c] = -1;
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
        Rfreq = resizeVector(Rfreq, nModels); SET_VECTOR_ELT(ANS, 13, Rfreq);
      }
    }
  }

  for (i = 0; i < n; i++) {
    j = vars[i].index;
    if (sumw > 0.0) {
      REAL(MCMCprobs)[j] /= sumw;
      REAL(RBprobs)[j] /= sumw;
    } else {
      REAL(MCMCprobs)[j] = NA_REAL;
      REAL(RBprobs)[j] = NA_REAL;
    }
  }
  /* the weights of the models, scaled to sum to the number of draws */
  for (i = 0; i < nUnique && sumw > 0.0; i++)
    REAL(Rfreq)[i] *= (double) nsamples / sumw;
  compute_modelprobs(modelprobs, Rlogmarg, priorprobs, nUnique);
  compute_margprobs(modelspace, modeldim, modelprobs, probs, nUnique, p);
  INTEGER(NumUnique)[0] = nUnique;
  REAL(Ress)[0] = (sumw2 > 0.0) ? sumw * sumw / sumw2 : NA_REAL;
  INTEGER(Rsing)[0] = nsing;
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
    SET_VECTOR_ELT(ANS, 13, resizeVector(Rfreq, nUnique));
  }
  PutRNGstate();
  UNPROTECT(nProtected);
  return ANS;
}
