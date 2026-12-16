// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
// AMC Helper functions

#include "bas.h"

/* the posterior mean under an inverse-Wishart prior of the covariance of
   the indicators, from SSgam (sums of gamma gamma^T over m draws) and their
   means marg_probs, left in Cov as the inverse of its upper Cholesky factor
   (for cond_prob()) */
void  update_Cov(double *Cov, double *priorCov, double *SSgam, double *marg_probs, 
                 double lambda, int n, int m) {
  double alpha, one=1.0;
  int matsize=n*n, inc=1, info=1;
  
  memcpy(Cov, SSgam, sizeof(double)*matsize);
  alpha  = -(double) m;
  // Compute SSgam - m prob prob^T  = SS_n
  F77_NAME(dsyr)("U", &n,  &alpha, &marg_probs[0], &inc,  &Cov[0], &n FCONE);
  // Add priorSS to observed SS = SS_0 + SS_n
  F77_NAME(daxpy)(&matsize, &one, &priorCov[0], &inc, &Cov[0], &inc);
  
  alpha = 1.0/((double) m + lambda - (double) n - 1.0);
  // divide SS_0 + SS by (m + lambda - n - 1) to get posterior expectation of Sigma
  F77_NAME(dscal)(&matsize,  &alpha,  &Cov[0], &inc);
  
  // compute the cholesky of Cov = U^T U
  F77_NAME(dpotrf)("U", &n,  &Cov[0], &n, &info FCONE);
  if (info != 0)
    error("the estimated covariance of the variable indicators is not "
          "positive definite (LAPACK dpotrf info = %d); try a larger lambda", info);
  // compute the inverse of Cholesky factor U.inv (its diagonal is positive,
  // so dtrtri does not fail)
  F77_NAME(dtrtri)("U","N", &n, &Cov[0], &n, &info FCONE FCONE);
}

double cond_prob(double *model, int j, int n, double *mean, double *u_inv , double delta) {
  double  prob;
  int i;
  
  // betas =  I - diag(U^{-1}) U^-T  
  // Note that elements of u_inv is U^{-T} due to FORTRAN column order
  // E[Y] = betas (Ybar)
  // E[Y_j | Y_<j ]   =  Ybar_j + betas(Y<j - Ybar<j)
  prob = mean[j]; 
  for (i = 0; i < j; i++) {
    prob += - u_inv[j*n + i]*(model[i] - mean[i])/u_inv[j*n+j];
  }
  /* bounded away from 0 and 1 (delta < prob < 1 - delta), so that the
     proposal does not degenerate and its importance weights stay bounded;
     only values <= 0 or >= 1 were truncated before */
  if (prob < delta) prob = delta;
  if (prob > 1.0 - delta) prob = 1.0 -  delta;
  return(prob);
}

/* ------------------------------------------------------------------------
   The coupled adaptive dependent-Bernoulli proposal of AMCMC (Algorithm 2
   of the AMCMC paper, tools/papers/amcmc).  The n uncertain variables are
   indexed in the order of vars (the tree); the proposal factorizes in the
   order ord (ord[k] is the index of the k-th variable).  A = k I + S, S
   the centred sums of squares of the states so far (in vars order), has
   the upper Cholesky factor R (R^T R = A[ord, ord], column-major), so that
   the conditional inclusion probability of the k-th variable given those
   before it is mu + the fitted value of the ridge regression of the
   indicator on those before it, found by forward substitution with R:
     m_k = sum_{i<k} R[i, k] z_i,   z_i = (x_i - mu_i - m_i) / R[i, i],
   bounded to [delta, 1 - delta].
   ------------------------------------------------------------------------ */

/* conditionals of the state x (vars order) in the order ord: pr[k].  Only
   the first kdep variables of the order depend on those before them (the
   hybrid proposal: the active set first); from kdep on the conditionals are
   the means (kdep = n: all) */
void amc_conditionals(const double *x, const double *mu, const double *R, const int *ord,
                      int n, int kdep, double delta, double *pr, double *z) {
  for (int k = 0; k < n; k++) {
    int j = ord[k];
    double m = 0.0;
    if (k < kdep) for (int i = 0; i < k; i++) m += R[k*n + i] * z[i];
    double pk = mu[j] + m;
    if (pk < delta) pk = delta;
    if (pk > 1.0 - delta) pk = 1.0 - delta;
    pr[k] = pk;
    if (k < kdep) z[k] = (x[j] - mu[j] - m) / R[k*n + k];
  }
}

/* draw y from the coupled kernel K_q^{J_zeta}(x, .) (the line segment
   between the comonotone and antithetic couplings of the conditionals at x
   and at y), or from q itself (indep = 1); a holds the conditionals of x
   (amc_conditionals()).  Returns log q(y) - log q(x), the log of the ratio
   of the proposal in the acceptance probability min(1, w(y)/w(x)),
   w = pi/q, of every coupled proposal.  If bout is not NULL it gets the
   conditionals of y (in the order ord), those amc_conditionals() would give
   for y with the same proposal. */
double amc_propose(const double *x, double *y, const double *mu, const double *R,
                   const int *ord, int n, double delta, double zeta, int indep,
                   const double *a, double *z, double *bout) {
  /* R = NULL: no dependence (ASI's proposal), O(n) */
  double lq = 0.0;
  for (int k = 0; k < n; k++) {
    int j = ord[k];
    double m = 0.0;
    if (R != NULL) for (int i = 0; i < k; i++) m += R[k*n + i] * z[i];
    double b = mu[j] + m;
    if (b < delta) b = delta;
    if (b > 1.0 - delta) b = 1.0 - delta;
    double ak = a[k];
    if (bout != NULL) bout[k] = b;
    if (indep) {
      y[j] = (unif_rand() < b) ? 1.0 : 0.0;
    } else {
      /* P(x = 1, y = 0) and P(x = 0, y = 1) under J_zeta(a, b) */
      double j10 = (1.0 - zeta) * fmax2(0.0, ak - b) + zeta * fmin2(ak, 1.0 - b);
      double j01 = (1.0 - zeta) * fmax2(0.0, b - ak) + zeta * fmin2(1.0 - ak, b);
      if (x[j] == 1.0) y[j] = (unif_rand() < j10 / ak) ? 0.0 : 1.0;
      else y[j] = (unif_rand() < j01 / (1.0 - ak)) ? 1.0 : 0.0;
    }
    if (R != NULL) z[k] = (y[j] - mu[j] - m) / R[k*n + k];
    lq += (y[j] == 1.0) ? log(b) : log1p(-b);
    lq -= (x[j] == 1.0) ? log(ak) : log1p(-ak);
  }
  return lq;
}

/* R = chol(k I + S[ord, ord]) (upper; S full, vars order); k > 0 and S
   is positive semidefinite, so the factorization does not fail */
void amc_refactor(double *R, const double *S, const int *ord, int n, double k) {
  int info = 0;
  for (int c = 0; c < n; c++) {
    for (int r = 0; r < n; r++) {
      R[c*n + r] = (r <= c) ? S[ord[c]*n + ord[r]] : 0.0;
    }
    R[c*n + c] += k;
  }
  F77_NAME(dpotrf)("U", &n, R, &n, &info FCONE);
}

/* the order of the proposal: the most certain variables (largest
   |logit mu|) first */
void amc_order(const double *mu, int *ord, int n, double *work) {
  for (int j = 0; j < n; j++) {
    work[j] = fabs(log(mu[j]) - log1p(-mu[j]));
    ord[j] = j;
  }
  revsort(work, ord, n);
}

/* add the state x to the moments: the mean gbar and the centred sums of
   squares S (Welford), and the rank-1 update R^T R + u u^T of the Cholesky
   factor, u = sqrt((t-1)/t) (x - gbar_{t-1}) in the order ord (dch1up from
   qrupdate, Givens rotations, O(n^2)) */
void amc_update(const double *x, double *t, double *gbar, double *S, double *R,
                const int *ord, int n, double *u, double *uo, double *w,
                const double *center) {
  *t += 1.0;
  double c = sqrt((*t - 1.0) / *t);
  for (int j = 0; j < n; j++) {
    double d = x[j] - gbar[j];
    gbar[j] += d / *t;
    u[j] = (center == NULL) ? c * d : x[j] - center[j];
  }
  for (int jc = 0; jc < n; jc++)
    for (int jr = 0; jr < n; jr++) S[jc*n + jr] += u[jr] * u[jc];
  for (int k = 0; k < n; k++) uo[k] = u[ord[k]];
  F77_NAME(dch1up)(&n, R, &n, uo, w);
}

/* the batched form of amc_update(): the state x is added to the mean gbar
   (Welford) and its vector u to the buffer U (n x B, column nb), and the
   sums of squares S and the factor are updated only when the buffer is
   flushed (amc_flush()) */
void amc_update_buffered(const double *x, double *t, double *gbar, double *U, int *nb,
                         int n, const double *center) {
  *t += 1.0;
  double c = sqrt((*t - 1.0) / *t);
  double *u = U + (size_t) (*nb) * n;
  for (int j = 0; j < n; j++) {
    double d = x[j] - gbar[j];
    gbar[j] += d / *t;
    u[j] = (center == NULL) ? c * d : x[j] - center[j];
  }
  *nb += 1;
}

/* S += U U^T for the nb vectors in the buffer (one BLAS-3 call on the
   upper triangle, then copied to the lower, as S is kept full), and empty
   it; the factor is refactored by the caller */
void amc_flush(double *S, double *U, int *nb, int n) {
  if (*nb <= 0) return;
  double one = 1.0;
  F77_NAME(dsyrk)("U", "N", &n, nb, &one, U, &n, &one, S, &n FCONE FCONE);
  for (int c = 0; c < n; c++)
    for (int r = c + 1; r < n; r++) S[c*n + r] = S[r*n + c];
  *nb = 0;
}

/* amc_propose() for the batched adaptation, where log q(x) is known (the
   proposal is fixed between flushes): returns log q(y), from products of
   the probabilities of blocks of 16 variables (one log per block; each
   probability is at least delta > 0, and the product of 16 at least
   delta^16, so no underflow for delta > 1e-19), with the dot products of
   the forward substitution in four partial sums.  The conditionals of y go
   to bout. */
double amc_propose_lq(const double *x, double *y, const double *mu, const double *R,
                      const int *ord, int n, int kdep, double delta, double zeta, int indep,
                      const double *a, double *z, double *bout) {
  double lq = 0.0, prod = 1.0;
  for (int k = 0; k < n; k++) {
    int j = ord[k];
    const double *Rk = (k < kdep) ? R + (size_t) k * n : NULL;
    double m = 0.0;
    if (k < kdep) {
      double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
      int i = 0;
      for (; i + 3 < k; i += 4) {
        s0 += Rk[i] * z[i]; s1 += Rk[i + 1] * z[i + 1];
        s2 += Rk[i + 2] * z[i + 2]; s3 += Rk[i + 3] * z[i + 3];
      }
      for (; i < k; i++) s0 += Rk[i] * z[i];
      m = (s0 + s1) + (s2 + s3);
    }
    double b = mu[j] + m;
    if (b < delta) b = delta;
    if (b > 1.0 - delta) b = 1.0 - delta;
    bout[k] = b;
    double ak = a[k];
    if (indep) {
      y[j] = (unif_rand() < b) ? 1.0 : 0.0;
    } else {
      double j10 = (1.0 - zeta) * fmax2(0.0, ak - b) + zeta * fmin2(ak, 1.0 - b);
      double j01 = (1.0 - zeta) * fmax2(0.0, b - ak) + zeta * fmin2(1.0 - ak, b);
      if (x[j] == 1.0) y[j] = (unif_rand() < j10 / ak) ? 0.0 : 1.0;
      else y[j] = (unif_rand() < j01 / (1.0 - ak)) ? 1.0 : 0.0;
    }
    if (k < kdep) z[k] = (y[j] - mu[j] - m) / Rk[k];
    prod *= (y[j] == 1.0) ? b : 1.0 - b;
    if ((k & 15) == 15) { lq += log(prod); prod = 1.0; }
  }
  return lq + log(prod);
}

/* the frozen proposal for importance sampling, in vars order for
   GetNextModel_AMC() / cond_prob(): Cov is the inverse of the upper Cholesky
   factor of k I + S (cond_prob() is invariant to its scale); k I + S is
   positive definite, so neither LAPACK call fails */
void amc_freeze(double *Cov, const double *S, int n, double k) {
  int info = 0;
  for (int c = 0; c < n; c++) {
    for (int r = 0; r < n; r++) Cov[c*n + r] = (r <= c) ? S[c*n + r] : 0.0;
    Cov[c*n + c] += k;
  }
  F77_NAME(dpotrf)("U", &n, Cov, &n, &info FCONE);
  F77_NAME(dtrtri)("U", "N", &n, Cov, &n, &info FCONE FCONE);
}
