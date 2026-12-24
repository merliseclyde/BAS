// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

/* posterior probabilities of models 0, ..., k - 1 from their log marginal
   likelihoods and log prior probabilities (-Inf for prior probability 0) */
void compute_modelprobs(SEXP Rmodelprobs,  SEXP Rlogmarg, SEXP Rlogprior, int k)
{
	int m;
	double nc = 0.0, best = R_NegInf, *modelprobs, *logmarg, *logprior;

	logmarg = REAL(Rlogmarg);
	modelprobs = REAL(Rmodelprobs);
	logprior = REAL(Rlogprior);

	for (m = 0; m < k; m++) {
		modelprobs[m] = logmarg[m] + logprior[m];
		if (modelprobs[m] > best) best = modelprobs[m];
	}
	for (m = 0; m < k; m++) {
		if (R_FINITE(modelprobs[m])) nc += exp(modelprobs[m] - best);
	}
	for (m = 0; m < k; m++) {
		modelprobs[m] = R_FINITE(modelprobs[m]) ? exp(modelprobs[m] - best) / nc : 0.0;
	}
}

/* log of the probability that a model with sampling probability q = exp(logq)
   is in a sample of T draws with replacement, log(1 - (1 - q)^T), without
   the cancellation in 1 - (1 - q)^T when q is small, or the underflow of q
   for large p */
static double log_incl_prob_swr(double logq, double T)
{
  double logTq = logq + log(T);
  if (!R_FINITE(logq)) return R_NegInf;
  /* 1 - (1 - q)^T = Tq (1 - (T - 1) q / 2 + ...); relative error < 1e-14 */
  if (logTq < -32.0) return logTq;
  return log(-expm1(T * log1p(-exp(logq))));
}



void compute_margprobs(SEXP modelspace, SEXP modeldim, SEXP Rmodelprobs, double *margprobs, 
                       int k, int p) {
	int m, j, *model;
	double *modelprobs;
	modelprobs = REAL(Rmodelprobs);
	for (j=0; j< p; j++)  margprobs[j] = 0.0;
	for(m=0; m< k; m++) {
		model = INTEGER(VECTOR_ELT(modelspace,m));
		for (j = 0; j < INTEGER(modeldim)[m]; j ++) {
			margprobs[model[j]] += modelprobs[m];
		}
	}
}






void compute_margprobs_old(Bit **models, SEXP Rmodelprobs, double *margprobs, int k, int p)
{
  int m, j;
  double *modelprobs;
  modelprobs = REAL(Rmodelprobs);

  for (j=0; j< p; j++) {
    margprobs[j] = 0.0;
   for(m=0; m< k; m++) {
     if (models[m][j])
        margprobs[j] += modelprobs[m];
      }
    }
}

int no_prior_inclusion_is_1(int p, double *probs) {

  int noInclusionIs1 = 0;
  // loop starts from 1 since the intercept is corrected for in the model prior functions
  for (int i = 1; i < p; i++) { 
  	if (probs[i] > (1.0 - DBL_EPSILON)) {
  		noInclusionIs1++;
  	}
  }
  return noInclusionIs1;
}

void model_to_vec(int *model, int p, SEXP Rmodel) {
  int j;
  memset(model, 0, p * sizeof(int));
  
  for (j = 0; j < LENGTH(Rmodel); j++) {
   model[INTEGER(Rmodel)[j]] = 1;
  }
}


/* log prior probability of a model (-Inf for probability 0), on the log
   scale as the probability underflows for large p (2^-p for the uniform
   prior is 0 in double precision for p > 1074) */
double compute_prior_probs(int *model, int modeldim, int p, SEXP modelprior, int noInclusionIs1) {
  const char *family;
  double *hyper_parameters, priorprob = 0.0;


  family = CHAR(STRING_ELT(getListElement(modelprior, "family"),0));
  hyper_parameters = REAL(getListElement(modelprior,"hyper.parameters"));

  // do not reduce p by the number of predictors that are always included
  // Gitub issue # 87
  if (strcmp(family, "Bernoulli") == 0)
    priorprob = Bernoulli(model, p, hyper_parameters);
  
  // reduce the model space by the number of predictors that are always included 
  p -= noInclusionIs1;
  modeldim -= noInclusionIs1;

  if  (strcmp(family, "Beta-Binomial") == 0)
    priorprob = beta_binomial(modeldim, p, hyper_parameters);
  if  (strcmp(family, "Trunc-Beta-Binomial") == 0)
    priorprob = trunc_beta_binomial(modeldim, p, hyper_parameters);
  if  (strcmp(family, "Trunc-Poisson") == 0)
    priorprob = trunc_poisson(modeldim, p, hyper_parameters);
  if  (strcmp(family, "Trunc-Power-Prior") == 0)
    priorprob = trunc_power_prior(modeldim, p, hyper_parameters);
// Need to add
//  if (strcmp(family, "Hereditary") == 0)
//    priorprob = Hereditary(model, p, hyper_parameters);
  return(priorprob);
}

double Bernoulli(int *model, int p, double *hyper) {
  double prior;
  int j;

  for (j=1, prior=0.; j < p; j++) {
    switch(model[j]) {
    case 0:
      prior += log1p(-hyper[j]);
      break;
    case 1:
      prior += log(hyper[j]);
      break;
/*  Can't ever get here
    default:
      prior *= 1.;
      break; 
 */
      }
  }
  return(prior);
}


double beta_binomial(int modeldim, int p, double *hyper) {
  /* modeldim and p include the intercept so subtact 1 from each */
  return(lbeta((double) modeldim - 1.0 + hyper[0], (double) (p - modeldim) + hyper[1]) -
	     lbeta(hyper[0], hyper[1]));
}

double trunc_beta_binomial(int modeldim, int p, double *hyper) {
  /* modeldim and p include the intercept so subtact 1 from each */

  double prior;
  if ((double) (modeldim -1) <= hyper[2]) {
      prior = lbeta((double) modeldim - 1.0 + hyper[0], (double) (p - modeldim) + hyper[1]) -
		  lbeta(hyper[0], hyper[1]);
      //      Rprintf("pass \n");

    }
  else {prior = R_NegInf;}

  /*  Rprintf("prior %lf pmodel= %d s0 = %lf\n", prior, modeldim,
      hyper[2]); */
  return(prior);
}

double trunc_poisson(int modeldim, int p, double *hyper) {
  /* modeldim and p include the intercept so subtract 1 from each */

  double prior = 0.0;
  if ((double) (modeldim -1) <= hyper[1]) {
      prior = dpois(modeldim - 1, hyper[0], 1) - ppois(hyper[1], hyper[0], 1, 1) - lchoose((double) p-1, (double) modeldim - 1); 
    }
  else {prior = R_NegInf;}

  return(prior);
}

/* the truncated power prior of Yang, Wainwright and Jordan (2016) on the
   models: P(gamma) proportional to q^(-kappa |gamma|) for |gamma| <= trunc,
   0 above, with q the number of variables not always included and |gamma|
   the number of them in the model (modeldim and p count the intercept and
   the variables always included, which are subtracted by the caller except
   for the intercept: so q = p - 1, |gamma| = modeldim - 1).  A prior on the
   models, not on the model size: the size has probability proportional to
   choose(q, k) q^(-kappa k).  The normalizing constant, a sum over the
   sizes 0 to min(trunc, q), is kept for the last (q, kappa, trunc). */
double trunc_power_prior(int modeldim, int p, double *hyper) {
  static int last_q = -1;
  static double last_kappa = 0.0, last_trunc = 0.0, logZ = 0.0;
  int q = p - 1, k = modeldim - 1;
  double kappa = hyper[0], trunc = hyper[1];

  if ((double) k > trunc || k > q) return R_NegInf;
  if (q <= 1) {
    /* one free variable (or none): q^(-kappa k) = 1, so uniform */
    double kmax = fmin2(trunc, (double) q);
    return -log(kmax + 1.0);
  }
  double logq = log((double) q);
  if (last_q < 0 || q != last_q || kappa != last_kappa || trunc != last_trunc) {
    int kmax = (int) fmin2(trunc, (double) q);
    double mx = R_NegInf, sum = 0.0, *lw = (double *) R_alloc(kmax + 1, sizeof(double));
    for (int j = 0; j <= kmax; j++) {
      lw[j] = lchoose((double) q, (double) j) - kappa * j * logq;
      if (lw[j] > mx) mx = lw[j];
    }
    for (int j = 0; j <= kmax; j++) sum += exp(lw[j] - mx);
    logZ = mx + log(sum);
    last_q = q; last_kappa = kappa; last_trunc = trunc;
  }
  return -kappa * k * logq - logZ;
}



/* log(exp(a) + exp(b)), with -Inf for a sum of zeros */
static double log_add(double a, double b)
{
  if (a == R_NegInf) return b;
  if (b == R_NegInf) return a;
  return (a > b) ? a + log1p(exp(b - a)) : b + log1p(exp(a - b));
}

/* Estimators of the posterior distribution over models from a sample of
   models drawn from a proposal q (Clyde, "Estimating posterior model
   probabilities via Bayesian model based sampling").  With
   m_i = p(Y | M_i) p(M_i) and S the n distinct models drawn (those with
   finite logq), the normalizing constant C = sum_Gamma m_i is estimated by

     1 HT    Horvitz-Thompson for T draws with replacement (AMCMC),
             C = sum_S m_i / pi_i, pi_i = 1 - (1 - q_i)^T; the model
             probabilities and PIPs are the ratio estimators
             (m_i / pi_i) / C
     2 HH    Hansen-Hurwitz (self-normalized importance sampling),
             C = (1/T) sum_S n_i m_i / q_i, with weights n_i m_i / q_i
     4 - 7   BFPS, the super-population ratio model
               m_i = x_i beta + x_i e_i,  e_i ~ N(0, sigma^2 / v_i),
             flat prior on beta, for every model in Gamma, with code
             4 + variance + 2 * size:
               size 0 ("q"):  x_i = q_i, whose total over the models not
                              sampled is X = R = 1 - sum_S q
               size 1 ("pi"): x_i = 1 - exp(-tau q_i), the approximation of
                              Rosen (1997) to the inclusion probabilities of
                              successive sampling, with tau such that the
                              total of x over Gamma, sum_S x + tau R (x is
                              about tau q for the models not sampled), is n;
                              X = tau R
               variance 0 ("Basu"): v_i = 1 (Basu, 1971)
               variance 1 ("GS"):   v_i = 1 - x_i (Ghosh and Sinha, 1990)
             beta = sum_S v_i (m_i / x_i) / sum_S v_i, C = sum_S m_i + X beta;
             model probabilities m_i / C; BMA weights
             (m_i + X (v_i / sum_S v) m_i / x_i) / C; and PIPs from the model
             stratified by gamma_j, with the unsampled q with gamma_j = 1,
             R1 = Pq[j] - sum_{S, gamma_j = 1} q in [0, R] (Pq[j] =
             P_q(gamma_j = 1)), and X_g = R_g or tau R_g.  With "GS" and "pi",
             C = sum_S m_i / x_i, the HT form with x for pi, and the BMA
             weights are proportional to m_i / x_i.

   Everything is on the log scale (m_i and q_i underflow for large p).
   lw = logmarg + logprior; models with logq = -Inf or lw = -Inf are not
   in S and get probability 0.  bmaw may be NULL (estimators 1 and 2).
   missing is 1 - sum_S m_i / C, the estimated posterior probability of the
   models not sampled. */

/* log(1 - exp(x)) for x < 0 */
static double log1mexp_fps(double x)
{
  return (x > -M_LN2) ? log(-expm1(x)) : log1p(-exp(x));
}

/* log of x = 1 - exp(-tau q) */
static double log_size_pi(double logtau, double logq)
{
  double lt = logtau + logq;
  if (lt < -32.0) return lt;           /* tau q (1 - tau q / 2 + ...) */
  return log1mexp_fps(-exp(lt));
}

/* log tau with sum_S (1 - exp(-tau q_i)) + tau R = n (R > 0): the left side
   increases in tau and is at most tau (sum_S q + R = 1), so the root is in
   [n, n / R]; bisection on log tau */
static double solve_log_tau(double *logq, double *lw, int k, int n, double R)
{
  double lo = log((double) n), hi = log((double) n) - log(R), mid = lo;
  for (int it = 0; it < 200 && hi - lo > 1e-13; it++) {
    mid = 0.5 * (lo + hi);
    double f = exp(mid) * R;
    for (int i = 0; i < k; i++) {
      if (!R_FINITE(logq[i]) || !R_FINITE(lw[i])) continue;
      f += exp(log_size_pi(mid, logq[i]));
    }
    if (f < (double) n) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

void compute_FPS_estimates(int estimator, SEXP modelspace, SEXP modeldim,
                           SEXP Rlogmarg, SEXP Rlogprior, double *logq,
                           int *counts, int k, int p, double T, double *Pq,
                           double *modelprobs, double *bmaw, double *probne0,
                           double *logC, double *missing)
{
  /* S, the models drawn from q (the models of the first stage of AMCMC
     and MCMC+BAS, which were not drawn from q, are given logq = -Inf or
     log prior -Inf by the samplers, so that they are not in S) */
  int i, j, n = 0, *model;
  double *logmarg = REAL(Rlogmarg), *logprior = REAL(Rlogprior);
  double logW = R_NegInf, logSm = R_NegInf, Sq = 0.0, R;
  double *lw = (double *) R_alloc(k, sizeof(double));
  double *wt = (double *) R_alloc(k, sizeof(double));

  for (i = 0; i < k; i++) {
    lw[i] = logmarg[i] + logprior[i];
    wt[i] = R_NegInf;
    if (!R_FINITE(logq[i]) || !R_FINITE(lw[i])) continue;
    n++;
    logSm = log_add(logSm, lw[i]);
    Sq += exp(logq[i]);
    if (estimator == 1) wt[i] = lw[i] - log_incl_prob_swr(logq[i], T);
    if (estimator == 2) wt[i] = log((double) counts[i]) + lw[i] - logq[i];
    logW = log_add(logW, wt[i]);
  }
  for (j = 0; j < p; j++) probne0[j] = 0.0;
  if (n == 0) {
    for (i = 0; i < k; i++) {
      modelprobs[i] = 0.0;
      if (bmaw != NULL) bmaw[i] = 0.0;
    }
    *logC = R_NegInf;
    *missing = 1.0;
    return;
  }
  R = 1.0 - Sq;
  if (R < 0.0) R = 0.0;

  if (estimator == 1 || estimator == 2) {
    /* HT and HH: the ratio estimators */
    *logC = (estimator == 2) ? logW - log(T) : logW;
    *missing = -expm1(logSm - *logC);
    for (i = 0; i < k; i++) {
      modelprobs[i] = R_FINITE(wt[i]) ? exp(wt[i] - logW) : 0.0;
      if (modelprobs[i] == 0.0) continue;
      model = INTEGER(VECTOR_ELT(modelspace, i));
      for (j = 0; j < INTEGER(modeldim)[i]; j++) probne0[model[j]] += modelprobs[i];
    }
    for (j = 0; j < p; j++) if (probne0[j] > 1.0) probne0[j] = 1.0;
    return;
  }

  /* BFPS: the size x (log lx), the weights v (log lv) and the scale s of
     the unsampled total of x, X = s R */
  int gs = (estimator - 4) % 2, pi = (estimator - 4) / 2;
  double logs = 0.0;
  double *lx = (double *) R_alloc(k, sizeof(double));
  double *lv = (double *) R_alloc(k, sizeof(double));
  if (pi && R > 0.0) logs = solve_log_tau(logq, lw, k, n, R);
  for (i = 0; i < k; i++) {
    lx[i] = lv[i] = R_NegInf;
    if (!R_FINITE(logq[i]) || !R_FINITE(lw[i])) continue;
    if (!pi) {
      lx[i] = logq[i];
      lv[i] = gs ? log1mexp_fps(logq[i]) : 0.0;
    } else if (R > 0.0) {
      lx[i] = log_size_pi(logs, logq[i]);
      lv[i] = gs ? -exp(logs + logq[i]) : 0.0;     /* 1 - x = exp(-tau q) */
    } else {
      /* every model of the support is sampled: x = 1 (tau infinite) */
      lx[i] = 0.0;
      lv[i] = gs ? R_NegInf : 0.0;
    }
  }
  /* the weighted mean of the ratios m / x over S (log) */
  double logVsum = R_NegInf, logAsum = R_NegInf, logB;
  for (i = 0; i < k; i++) {
    if (!R_FINITE(lx[i])) continue;
    logVsum = log_add(logVsum, lv[i]);
    logAsum = log_add(logAsum, lv[i] + lw[i] - lx[i]);
  }
  logB = logAsum - logVsum;
  double logX = (R > 0.0) ? logs + log(R) : R_NegInf;
  int extra = (R > 0.0) && R_FINITE(logVsum);
  *logC = extra ? log_add(logSm, logX + logB) : logSm;
  *missing = -expm1(logSm - *logC);
  for (i = 0; i < k; i++) {
    if (!R_FINITE(lx[i])) {
      modelprobs[i] = 0.0;
      bmaw[i] = 0.0;
      continue;
    }
    modelprobs[i] = exp(lw[i] - *logC);
    bmaw[i] = modelprobs[i] +
      (extra ? exp(logX + lv[i] - logVsum + lw[i] - lx[i] - *logC) : 0.0);
  }

  /* PIPs: the ratio model stratified by gamma_j, so that m / x may differ
     between the models with and without variable j:
     PIP_j = (S1 + B1 X1) / (S1 + S0 + B1 X1 + B0 X0), with S_g the sum of
     m over the sampled models with gamma_j = g, B_g their weighted mean of
     m / x (the pooled mean if there are none) and X_g = s R_g the
     unsampled total of x with gamma_j = g, R1 = Pq[j] -
     sum_{S, gamma_j = 1} q, in [0, R], and R0 = R - R1 */
  double *lS1 = (double *) R_alloc(p, sizeof(double)),
    *lA1 = (double *) R_alloc(p, sizeof(double)),
    *lV1 = (double *) R_alloc(p, sizeof(double)),
    *Q1 = (double *) R_alloc(p, sizeof(double));
  int *n1 = (int *) R_alloc(p, sizeof(int));
  for (j = 0; j < p; j++) {
    lS1[j] = lA1[j] = lV1[j] = R_NegInf; Q1[j] = 0.0; n1[j] = 0;
  }
  for (i = 0; i < k; i++) {
    if (!R_FINITE(lx[i])) continue;
    model = INTEGER(VECTOR_ELT(modelspace, i));
    for (j = 0; j < INTEGER(modeldim)[i]; j++) {
      int jj = model[j];
      lS1[jj] = log_add(lS1[jj], lw[i]);
      lA1[jj] = log_add(lA1[jj], lv[i] + lw[i] - lx[i]);
      lV1[jj] = log_add(lV1[jj], lv[i]);
      Q1[jj] += exp(logq[i]);
      n1[jj]++;
    }
  }
  for (j = 0; j < p; j++) {
    /* the models without variable j, from a second pass (subtracting on
       the log scale would cancel) */
    double lS0 = R_NegInf, lA0 = R_NegInf, lV0 = R_NegInf, R1, R0, lnum, lden;
    if (n1[j] < n) {
      for (i = 0; i < k; i++) {
        if (!R_FINITE(lx[i])) continue;
        model = INTEGER(VECTOR_ELT(modelspace, i));
        int has = 0;
        for (int l = 0; l < INTEGER(modeldim)[i]; l++) if (model[l] == j) { has = 1; break; }
        if (has) continue;
        lS0 = log_add(lS0, lw[i]);
        lA0 = log_add(lA0, lv[i] + lw[i] - lx[i]);
        lV0 = log_add(lV0, lv[i]);
      }
    }
    double b1 = R_FINITE(lV1[j]) ? lA1[j] - lV1[j] : logB;
    double b0 = R_FINITE(lV0) ? lA0 - lV0 : logB;
    R1 = Pq[j] - Q1[j];
    if (R1 < 0.0) R1 = 0.0;
    if (R1 > R) R1 = R;
    R0 = R - R1;
    lnum = lS1[j];
    if (R1 > 0.0 && R_FINITE(b1)) lnum = log_add(lnum, logs + log(R1) + b1);
    lden = log_add(lnum, lS0);
    if (R0 > 0.0 && R_FINITE(b0)) lden = log_add(lden, logs + log(R0) + b0);
    probne0[j] = (lnum == R_NegInf) ? 0.0 : exp(lnum - lden);
  }
}
