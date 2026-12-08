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




void compute_sampleprobs_modelspace_Bernoulli(SEXP modelspace, SEXP modeldim, SEXP Rsampleprobs, SEXP Rprobs, 
                       int nModels, int p)
{
  int m, j, *model; 
  int *modelVec;
  modelVec = ivecalloc(p);
  memset(modelVec, 0, p * sizeof(int));
  
    for(m=0; m < nModels; m++) {
    memset(modelVec, 0, p * sizeof(int));
    model = INTEGER(VECTOR_ELT(modelspace,m));
    for (j = 0; j < INTEGER(modeldim)[m]; j ++) {
      modelVec[model[j]] = 1.0;
    }
    REAL(Rsampleprobs)[m] = compute_sample_probs_bernoulli(Rprobs, modelVec, p);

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

/* log of the probability of a model under independent Bernoulli(probs)
   sampling (on the log scale, as the product underflows for large p) */
double compute_sample_probs_bernoulli(SEXP Rprobs, int *model, int p) {
  int j;
  double logq = 0.0;
  for (j = 0; j < p; j++) {
    logq += (model[j] == 1) ? log(REAL(Rprobs)[j]) : log1p(-REAL(Rprobs)[j]);
  }
  return(logq);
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

double trunc_power_prior(int modeldim, int p, double *hyper) {
  /* modeldim and p include the intercept so subtract 1 from each */

  double prior = 0.0;
  if ((double) (modeldim -1) <= hyper[1]) {
    prior = -((double) modeldim - 1.0)*((double) hyper[0])*log((double) hyper[1]+1) -
                  (log1mexp((double)(hyper[1]+1)*(double) hyper[0]*log((double) (hyper[1]+1))) - log1mexp((double) hyper[0]*log( (double) (hyper[1]+1)))) -
                  lchoose((double) p-1, (double) modeldim - 1);
    }
  else {prior = R_NegInf;}

  return(prior);
}



/* log(exp(a) + exp(b)), with -Inf for a sum of zeros */
static double log_add(double a, double b)
{
  if (a == R_NegInf) return b;
  if (b == R_NegInf) return a;
  return (a > b) ? a + log1p(exp(b - a)) : b + log1p(exp(a - b));
}

/* Estimators of the posterior distribution over models from a sample of
   models drawn from a proposal q (GitHub issue #20 follow-up; Clyde,
   "Estimating posterior model probabilities via Bayesian model based
   sampling").  With m_i = p(Y | M_i) p(M_i) and S the distinct models
   drawn (those with finite logq), the normalizing constant
   C = sum_Gamma m_i is estimated by

     1 HT          Horvitz-Thompson for T draws with replacement,
                   C = sum_S m_i / pi_i, pi_i = 1 - (1 - q_i)^T; the model
                   probabilities and PIPs are the ratio estimators
                   (m_i / pi_i) / C
     2 HH          Hansen-Hurwitz (self-normalized importance sampling),
                   C = (1/T) sum_S n_i m_i / q_i, with weights n_i m_i / q_i
     3 Bayes_HT    the super-population model with mean pi_i beta and
                   variance pi_i^2 / (1 - pi_i) (Ghosh and Sinha, 1990),
                   whose posterior mean of C is HT: model probabilities
                   m_i / C, and the HT weights for BMA (postprobs.bma, PIPs)
     4 Bayes_Basu  Basu (1971): mean q_i beta and variance q_i^2 sigma^2,
                   beta = mean_S(m_i / q_i), C = sum_S m_i + beta (1 - sum_S q_i);
                   model probabilities m_i / C; BMA weights
                   (m_i + (1 - sum_S q) m_i / (n q_i)) / C; and PIPs from the
                   model stratified by gamma_j, with the unsampled mass of
                   q with gamma_j = 1 from Pq[j] = P_q(gamma_j = 1)

   Everything is on the log scale (m_i and q_i underflow for large p).
   lw = logmarg + logprior; models with logq = -Inf or lw = -Inf are not
   in S and get probability 0.  bmaw may be NULL (estimators 1 and 2).
   missing is 1 - sum_S m_i / C, the estimated posterior probability of the
   models not sampled. */
void compute_FPS_estimates(int estimator, SEXP modelspace, SEXP modeldim,
                           SEXP Rlogmarg, SEXP Rlogprior, double *logq,
                           int *counts, int k, int p, double T, double *Pq,
                           double *modelprobs, double *bmaw, double *probne0,
                           double *logC, double *missing, int kfixed)
{
  /* the first kfixed models are a certainty stratum (the models visited by
     the MCMC stage of MCMC+BAS), which were not drawn from q: their m enter
     the sums over the sample, but not the means of m / q of Bayes_Basu, as
     MCMC selects them for large m (informative selection), which would
     inflate the estimate of the unsampled mass */
  int i, j, n = 0, nb = 0, *model;
  double *logmarg = REAL(Rlogmarg), *logprior = REAL(Rlogprior);
  double lw, lwt, logW = R_NegInf, logSm = R_NegInf, Sq = 0.0,
    logBsum = R_NegInf, logB, rem;
  double *wt = (double *) R_alloc(k, sizeof(double));

  for (i = 0; i < k; i++) {
    lw = logmarg[i] + logprior[i];
    wt[i] = R_NegInf;
    if (!R_FINITE(logq[i]) || !R_FINITE(lw)) continue;
    n++;
    logSm = log_add(logSm, lw);
    Sq += exp(logq[i]);
    if (i >= kfixed) {
      logBsum = log_add(logBsum, lw - logq[i]);
      nb++;
    }
    switch (estimator) {
    case 2:   /* HH */
      lwt = log((double) counts[i]) + lw - logq[i];
      break;
    case 4:   /* Bayes_Basu: BMA weight, up to 1/C */
      lwt = R_NegInf;
      break;
    default:  /* HT and Bayes_HT */
      lwt = lw - log_incl_prob_swr(logq[i], T);
    }
    wt[i] = lwt;
    logW = log_add(logW, lwt);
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
  if (nb == 0) {
    /* no models drawn from q: the mean of m / q of all of them */
    kfixed = 0;
    for (i = 0; i < k; i++) {
      lw = logmarg[i] + logprior[i];
      if (!R_FINITE(logq[i]) || !R_FINITE(lw)) continue;
      logBsum = log_add(logBsum, lw - logq[i]);
      nb++;
    }
  }
  logB = logBsum - log((double) nb);
  rem = 1.0 - Sq;
  if (rem < 0.0) rem = 0.0;

  switch (estimator) {
  case 2:  *logC = logW - log(T); break;
  case 4:  *logC = (rem > 0.0) ? log_add(logSm, logB + log(rem)) : logSm; break;
  default: *logC = logW;
  }
  *missing = -expm1(logSm - *logC);

  for (i = 0; i < k; i++) {
    lw = logmarg[i] + logprior[i];
    int in_S = R_FINITE(logq[i]) && R_FINITE(lw);
    switch (estimator) {
    case 1:
    case 2:
      modelprobs[i] = in_S ? exp(wt[i] - logW) : 0.0;
      break;
    case 3:
      modelprobs[i] = in_S ? exp(lw - *logC) : 0.0;
      bmaw[i] = in_S ? exp(wt[i] - logW) : 0.0;
      break;
    default:
      modelprobs[i] = in_S ? exp(lw - *logC) : 0.0;
      bmaw[i] = in_S ? modelprobs[i] +
        ((rem > 0.0 && i >= kfixed) ?
         exp(lw - logq[i] - log((double) nb) + log(rem) - *logC) : 0.0)
        : 0.0;
    }
  }

  if (estimator != 4) {
    /* PIPs from the weights (HT, HH; Bayes_HT uses the HT weights) */
    double *w = (estimator == 3) ? bmaw : modelprobs;
    for (i = 0; i < k; i++) {
      if (w[i] == 0.0) continue;
      model = INTEGER(VECTOR_ELT(modelspace, i));
      for (j = 0; j < INTEGER(modeldim)[i]; j++) probne0[model[j]] += w[i];
    }
    for (j = 0; j < p; j++) if (probne0[j] > 1.0) probne0[j] = 1.0;
    return;
  }

  /* Bayes_Basu PIPs: the ratio model stratified by gamma_j, so that
     m / q may differ between the models with and without variable j:
     PIP_j = (S1 + B1 R1) / (S1 + S0 + B1 R1 + B0 R0), with S_g the sum of
     m over the sampled models with gamma_j = g, B_g their mean of m / q
     (the pooled mean if there are none) and R_g the unsampled mass of q
     with gamma_j = g, R1 = Pq[j] - sum_{S, gamma_j = 1} q, in [0, rem],
     and R0 = rem - R1 */
  double *lS1 = (double *) R_alloc(p, sizeof(double)),
    *lB1 = (double *) R_alloc(p, sizeof(double)),
    *Q1 = (double *) R_alloc(p, sizeof(double));
  int *n1 = (int *) R_alloc(p, sizeof(int)), *nb1 = (int *) R_alloc(p, sizeof(int));
  double lS0, lB0, Q0, R1, R0, lnum, lden;
  int n0, nb0;
  for (j = 0; j < p; j++) {
    lS1[j] = R_NegInf; lB1[j] = R_NegInf; Q1[j] = 0.0; n1[j] = 0; nb1[j] = 0;
  }
  for (i = 0; i < k; i++) {
    lw = logmarg[i] + logprior[i];
    if (!R_FINITE(logq[i]) || !R_FINITE(lw)) continue;
    model = INTEGER(VECTOR_ELT(modelspace, i));
    for (j = 0; j < INTEGER(modeldim)[i]; j++) {
      int jj = model[j];
      lS1[jj] = log_add(lS1[jj], lw);
      if (i >= kfixed) {
        lB1[jj] = log_add(lB1[jj], lw - logq[i]);
        nb1[jj]++;
      }
      Q1[jj] += exp(logq[i]);
      n1[jj]++;
    }
  }
  for (j = 0; j < p; j++) {
    /* the models without variable j: totals minus those with it, from a
       second pass to avoid cancellation on the log scale */
    lS0 = R_NegInf; lB0 = R_NegInf; Q0 = 0.0; n0 = 0; nb0 = 0;
    if (n1[j] < n) {
      for (i = 0; i < k; i++) {
        lw = logmarg[i] + logprior[i];
        if (!R_FINITE(logq[i]) || !R_FINITE(lw)) continue;
        model = INTEGER(VECTOR_ELT(modelspace, i));
        int has = 0;
        for (int l = 0; l < INTEGER(modeldim)[i]; l++) if (model[l] == j) { has = 1; break; }
        if (has) continue;
        lS0 = log_add(lS0, lw);
        if (i >= kfixed) {
          lB0 = log_add(lB0, lw - logq[i]);
          nb0++;
        }
        Q0 += exp(logq[i]);
        n0++;
      }
    }
    double b1 = (nb1[j] > 0) ? lB1[j] - log((double) nb1[j]) : logB;
    double b0 = (nb0 > 0) ? lB0 - log((double) nb0) : logB;
    /* the unsampled mass of q, rem = 1 - sum_S q, split by gamma_j; with
       Pq estimated, R1 is kept in [0, rem] so that R1 + R0 = rem (and both
       are 0 when every model is sampled) */
    R1 = Pq[j] - Q1[j];
    if (R1 < 0.0) R1 = 0.0;
    if (R1 > rem) R1 = rem;
    R0 = rem - R1;
    (void) Q0;
    lnum = lS1[j];
    if (R1 > 0.0) lnum = log_add(lnum, b1 + log(R1));
    lden = log_add(lnum, lS0);
    if (R0 > 0.0) lden = log_add(lden, b0 + log(R0));
    probne0[j] = (lnum == R_NegInf) ? 0.0 : exp(lnum - lden);
  }
}
