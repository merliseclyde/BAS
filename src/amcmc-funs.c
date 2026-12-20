// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
// AMC Helper functions

#include "bas.h"

/* sum_i a[i] b[i] for the regressions of the proposal (a column of the
   Cholesky factor and the standardized residuals z): 8 partial sums in four
   2-wide vectors (GCC and Clang vector extensions; SSE2 or NEON), added in
   a fixed order, so that the n^2/2 multiply-adds of a proposal are not
   bound by the latency of one chain of additions.  Without the extensions,
   four scalar partial sums. */
static inline double amc_dot(const double *a, const double *b, int k) {
  int i = 0;
  double r;
#if defined(__GNUC__) || defined(__clang__)
  typedef double v2d __attribute__((vector_size(16)));
  v2d s0 = {0.0, 0.0}, s1 = {0.0, 0.0}, s2 = {0.0, 0.0}, s3 = {0.0, 0.0};
  for (; i + 7 < k; i += 8) {
    v2d a0, a1, a2, a3, b0, b1, b2, b3;
    memcpy(&a0, a + i, sizeof(v2d)); memcpy(&b0, b + i, sizeof(v2d));
    memcpy(&a1, a + i + 2, sizeof(v2d)); memcpy(&b1, b + i + 2, sizeof(v2d));
    memcpy(&a2, a + i + 4, sizeof(v2d)); memcpy(&b2, b + i + 4, sizeof(v2d));
    memcpy(&a3, a + i + 6, sizeof(v2d)); memcpy(&b3, b + i + 6, sizeof(v2d));
    s0 += a0 * b0; s1 += a1 * b1; s2 += a2 * b2; s3 += a3 * b3;
  }
  v2d sv = (s0 + s1) + (s2 + s3);
  r = sv[0] + sv[1];
#else
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  for (; i + 3 < k; i += 4) {
    s0 += a[i] * b[i]; s1 += a[i + 1] * b[i + 1];
    s2 += a[i + 2] * b[i + 2]; s3 += a[i + 3] * b[i + 3];
  }
  r = (s0 + s1) + (s2 + s3);
#endif
  for (; i < k; i++) r += a[i] * b[i];
  return r;
}

/* the dot products over the first k0 elements of the columns c0, ..., c1 - 1
   of R (leading dimension n) with z: out[c - c0] = sum_{i < k0} R[i, c]
   z[i].  Four columns at a time, so that each element of z loaded serves
   four of them (the dot products of a proposal are bound by the loads);
   the other columns by amc_dot().  The proposal is computed in blocks of
   AMC_BS variables: the part of the regression of each variable on those
   of the earlier blocks, whose z are known, by this, and the part within
   its block sequentially. */
#define AMC_BS 32
static void amc_dot_cols(const double *R, int n, int k0, int c0, int c1,
                         const double *z, double *out) {
  int c = c0;
#if defined(__GNUC__) || defined(__clang__)
  typedef double v2d __attribute__((vector_size(16)));
  for (; c + 3 < c1; c += 4) {
    const double *r0 = R + (size_t) c * n, *r1 = r0 + n, *r2 = r1 + n, *r3 = r2 + n;
    v2d s0 = {0.0, 0.0}, s1 = {0.0, 0.0}, s2 = {0.0, 0.0}, s3 = {0.0, 0.0};
    v2d t0 = {0.0, 0.0}, t1 = {0.0, 0.0}, t2 = {0.0, 0.0}, t3 = {0.0, 0.0};
    int i = 0;
    for (; i + 3 < k0; i += 4) {
      v2d za, zb, x;
      memcpy(&za, z + i, sizeof(v2d)); memcpy(&zb, z + i + 2, sizeof(v2d));
      memcpy(&x, r0 + i, sizeof(v2d)); s0 += x * za;
      memcpy(&x, r0 + i + 2, sizeof(v2d)); t0 += x * zb;
      memcpy(&x, r1 + i, sizeof(v2d)); s1 += x * za;
      memcpy(&x, r1 + i + 2, sizeof(v2d)); t1 += x * zb;
      memcpy(&x, r2 + i, sizeof(v2d)); s2 += x * za;
      memcpy(&x, r2 + i + 2, sizeof(v2d)); t2 += x * zb;
      memcpy(&x, r3 + i, sizeof(v2d)); s3 += x * za;
      memcpy(&x, r3 + i + 2, sizeof(v2d)); t3 += x * zb;
    }
    s0 += t0; s1 += t1; s2 += t2; s3 += t3;
    double o0 = s0[0] + s0[1], o1 = s1[0] + s1[1], o2 = s2[0] + s2[1], o3 = s3[0] + s3[1];
    for (; i < k0; i++) {
      o0 += r0[i] * z[i]; o1 += r1[i] * z[i]; o2 += r2[i] * z[i]; o3 += r3[i] * z[i];
    }
    out[c - c0] = o0; out[c + 1 - c0] = o1; out[c + 2 - c0] = o2; out[c + 3 - c0] = o3;
  }
#endif
  for (; c < c1; c++) out[c - c0] = amc_dot(R + (size_t) c * n, z, k0);
}

/* the clamp of a conditional probability to [delta, 1 - delta], and the
   probabilities of a flip under the coupling J_zeta(a, b) of the
   conditionals a (at x) and b (at y): P(x = 1, y = 0) and P(x = 0, y = 1),
   inline (they are evaluated for every variable of every proposal) */
static inline double amc_clamp(double b, double delta) {
  return (b < delta) ? delta : ((b > 1.0 - delta) ? 1.0 - delta : b);
}
/* the bound of the conditional of a variable with mean mu: delta, or with
   rel > 0 (delta.relative) min(delta, rel min(mu, 1 - mu)), so that a
   variable almost always in (or out of) the model is not flipped with
   probability delta in every proposal; mu >= kappa > 0 keeps it positive */
static inline double amc_bound(double mu, double delta, double rel) {
  if (rel <= 0.0) return delta;
  double d = rel * ((mu < 1.0 - mu) ? mu : 1.0 - mu);
  return (d < delta) ? d : delta;
}
static inline double amc_pos(double v) { return (v > 0.0) ? v : 0.0; }
static inline double amc_min(double u, double v) { return (u < v) ? u : v; }
static inline double amc_j10(double a, double b, double zeta) {
  return (1.0 - zeta) * amc_pos(a - b) + zeta * amc_min(a, 1.0 - b);
}
static inline double amc_j01(double a, double b, double zeta) {
  return (1.0 - zeta) * amc_pos(b - a) + zeta * amc_min(1.0 - a, b);
}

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

/* ------------------------------------------------------------------------
   Heredity in the proposal (force.heredity).  With the variables a term
   requires earlier in the order, the conditional of the term is 0 when one
   of them is out, and 1 when a column of the same factor is in, so that the
   proposal draws only models that satisfy heredity and q is 0 exactly where
   the posterior is.  A requirement that comes later in the order is not
   used (the models that break it are rejected, prior 0).  NULL: no
   heredity.
   ------------------------------------------------------------------------ */
amc_hered *amc_hered_build(const struct Var *vars, int n, int p, const int *model,
                           SEXP Rparents) {
  if (!has_heredity(Rparents) || n == 0) return NULL;
  int pp = INTEGER(getAttrib(Rparents, R_DimSymbol))[0];
  const double *P = REAL(Rparents);
  amc_hered *H = (amc_hered *) R_alloc(1, sizeof(amc_hered));
  int *pos = (int *) R_alloc(p, sizeof(int));
  for (int c = 0; c < p; c++) pos[c] = -1;
  for (int i = 0; i < n; i++) pos[vars[i].index] = i;
  H->n = n;
  H->start = (int *) R_alloc(n + 1, sizeof(int));
  H->fix = (int *) R_alloc(n, sizeof(int));
  H->stamp = (unsigned int *) R_alloc(n, sizeof(unsigned int));
  int cnt = 0;
  for (int i = 0; i < n; i++) {
    int a = vars[i].index;
    for (int b = 0; b < pp; b++) if (b != a && pos[b] >= 0 && P[a + (size_t) pp * b] == 1.0) cnt++;
  }
  H->req = (int *) R_alloc(cnt > 0 ? cnt : 1, sizeof(int));
  H->mutual = (int *) R_alloc(cnt > 0 ? cnt : 1, sizeof(int));
  cnt = 0;
  for (int i = 0; i < n; i++) {
    int a = vars[i].index;
    H->start[i] = cnt;
    H->fix[i] = 0;
    H->stamp[i] = 0;
    for (int b = 0; b < pp; b++) {
      if (b == a || P[a + (size_t) pp * b] != 1.0) continue;
      int mut = (P[b + (size_t) pp * a] == 1.0);
      if (pos[b] >= 0) {
        H->req[cnt] = pos[b];
        H->mutual[cnt++] = mut;
      } else if (model[b] != 1) {
        H->fix[i] = -1;
      } else if (mut && H->fix[i] == 0) {
        H->fix[i] = 1;
      }
    }
  }
  H->start[n] = cnt;
  H->pass = 0;
  return H;
}

/* a new pass over the order */
static inline void amc_hered_pass(amc_hered *H) {
  if (H == NULL) return;
  if (++H->pass == 0) {
    memset(H->stamp, 0, H->n * sizeof(unsigned int));
    H->pass = 1;
  }
}

/* the conditional pr of variable j given the variables visited earlier in
   the pass, with state s (vars order); marks j visited */
static inline double amc_hered_adj(amc_hered *H, int j, double pr, const double *s) {
  if (H == NULL) return pr;
  double out = pr;
  if (H->fix[j] < 0) {
    out = 0.0;
  } else {
    int one = (H->fix[j] > 0), zero = 0;
    for (int r = H->start[j]; r < H->start[j + 1]; r++) {
      int b = H->req[r];
      if (H->stamp[b] != H->pass) continue;
      if (s[b] != 1.0) { zero = 1; break; }
      if (H->mutual[r]) one = 1;
    }
    if (zero) out = 0.0; else if (one) out = 1.0;
  }
  H->stamp[j] = H->pass;
  return out;
}

/* reorder ord[lo .. hi) so that a variable comes after the variables of
   the segment it requires (not those of its own factor), keeping the order
   otherwise (stable).  work: n ints */
void amc_hered_order(int *ord, int lo, int hi, const amc_hered *H, int *work) {
  if (H == NULL || hi - lo < 2) return;
  int *state = work;   /* 0 not in the segment, 1 in it and not placed, 2 placed */
  for (int i = 0; i < H->n; i++) state[i] = 0;
  for (int k = lo; k < hi; k++) state[ord[k]] = 1;
  for (int k = lo; k < hi; k++) {
    int pick = -1;
    for (int t = k; t < hi && pick < 0; t++) {
      int j = ord[t], ready = 1;
      for (int r = H->start[j]; r < H->start[j + 1] && ready; r++)
        if (!H->mutual[r] && state[H->req[r]] == 1) ready = 0;
      if (ready) pick = t;
    }
    if (pick < 0) return;   /* a cycle: leave the rest */
    int j = ord[pick];
    for (int t = pick; t > k; t--) ord[t] = ord[t - 1];
    ord[k] = j;
    state[j] = 2;
  }
}

/* conditionals of the state x (vars order) in the order ord: pr[k].  Only
   the first kdep variables of the order depend on those before them (the
   hybrid proposal: the active set first); from kdep on the conditionals are
   the means (kdep = n: all) */
void amc_conditionals(const double *x, const double *mu, const double *R, const int *ord,
                      int n, int kdep, double delta, double rel, double *pr, double *z,
                      amc_hered *H) {
  /* in blocks, with the same sums as amc_propose_lq() */
  double pre[AMC_BS];
  amc_hered_pass(H);
  for (int k0 = 0; k0 < n; k0 += AMC_BS) {
    int k1 = (k0 + AMC_BS < n) ? k0 + AMC_BS : n;
    int kd1 = (k1 < kdep) ? k1 : kdep;
    if (k0 < kd1) amc_dot_cols(R, n, k0, k0, kd1, z, pre);
    for (int k = k0; k < k1; k++) {
      int j = ord[k];
      double m = (k < kdep) ?
        pre[k - k0] + amc_dot(R + (size_t) k * n + k0, z + k0, k - k0) : 0.0;
      pr[k] = amc_hered_adj(H, j, amc_clamp(mu[j] + m, amc_bound(mu[j], delta, rel)), x);
      if (k < kdep) z[k] = (x[j] - mu[j] - m) / R[(size_t) k * n + k];
    }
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
                   const int *ord, int n, double delta, double rel, double zeta, int indep,
                   const double *a, double *z, double *bout, amc_hered *H) {
  /* R = NULL: no dependence (ASI's proposal), O(n) */
  double lq = 0.0;
  amc_hered_pass(H);
  for (int k = 0; k < n; k++) {
    int j = ord[k];
    double m = (R != NULL) ? amc_dot(R + (size_t) k * n, z, k) : 0.0;
    double b = amc_hered_adj(H, j, amc_clamp(mu[j] + m, amc_bound(mu[j], delta, rel)), y);
    double ak = a[k];
    if (bout != NULL) bout[k] = b;
    if (indep) {
      y[j] = (unif_rand() < b) ? 1.0 : 0.0;
    } else {
      if (x[j] == 1.0) y[j] = (unif_rand() < amc_j10(ak, b, zeta) / ak) ? 0.0 : 1.0;
      else y[j] = (unif_rand() < amc_j01(ak, b, zeta) / (1.0 - ak)) ? 1.0 : 0.0;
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

/* the batched form of amc_update(): the state x (0/1) is added to the mean
   gbar (Welford), and to the raw moments of the buffer, the counts C = sum
   x x^T (upper triangle, n x n) and s = sum x: O(k^2) for a model of k
   variables, where adding the centred vector u u^T would be O(n^2).  The
   sums of squares S and the factor are updated only when the buffer is
   flushed (amc_flush()).  At the first state of a buffer its mean and count
   are kept in g0 and t0.  idx: workspace of n ints */
void amc_update_buffered(const double *x, double *t, double *gbar, double *C, double *s,
                         double *g0, double *t0, int *nb, int n, int *idx) {
  if (*nb == 0) {
    memcpy(g0, gbar, n * sizeof(double));
    *t0 = *t;
  }
  *t += 1.0;
  int k = 0;
  for (int j = 0; j < n; j++) {
    gbar[j] += (x[j] - gbar[j]) / *t;
    if (x[j] == 1.0) idx[k++] = j;
  }
  for (int b = 0; b < k; b++) {
    int jb = idx[b];
    double *Cb = C + (size_t) jb * n;
    s[jb] += 1.0;
    for (int a = 0; a <= b; a++) Cb[idx[a]] += 1.0;
  }
  *nb += 1;
}

/* S += the sum of the nb vectors u u^T of the buffer, from its raw moments,
   and empty it.  Without a center, u = c_t (x_t - gbar_{t-1}) (Welford),
   and sum u u^T = C + t0 g0 g0^T - t gbar gbar^T, with (t0, g0) the count
   and mean at the start of the buffer and (t, gbar) now (S + t gbar
   gbar^T grows by x x^T at each step, also with the counts halved by
   forget).  With a center c (fixed while the buffer fills), u = x - c and
   sum u u^T = C - c s^T - s c^T + nb c c^T.  S is kept full; the factor
   is refactored by the caller */
void amc_flush(double *S, double *C, double *s, const double *g0, double t0,
               const double *gbar, double t, const double *center, int *nb, int n) {
  if (*nb <= 0) return;
  double nbd = (double) *nb;
  for (int b = 0; b < n; b++) {
    double *Cb = C + (size_t) b * n;
    for (int a = 0; a <= b; a++) {
      double d = (center == NULL) ?
        Cb[a] + t0 * g0[a] * g0[b] - t * gbar[a] * gbar[b] :
        Cb[a] - center[a] * s[b] - s[a] * center[b] + nbd * center[a] * center[b];
      S[(size_t) b * n + a] += d;
      if (a < b) S[(size_t) a * n + b] += d;
      Cb[a] = 0.0;
    }
  }
  memset(s, 0, n * sizeof(double));
  *nb = 0;
}

/* log q(x) from its conditionals pr (in the order ord), as
   amc_propose_lq() computes log q(y): products over blocks of 16 variables,
   one log for each */
double amc_logq_blocks(const double *x, const int *ord, const double *pr, int n) {
  double lq = 0.0, prod = 1.0;
  for (int k = 0; k < n; k++) {
    prod *= (x[ord[k]] == 1.0) ? pr[k] : 1.0 - pr[k];
    if ((k & 15) == 15) { lq += log(prod); prod = 1.0; }
  }
  return lq + log(prod);
}

/* amc_propose() for the batched adaptation, where log q(x) is known (the
   proposal is fixed between flushes): returns log q(y), from products of
   the probabilities of blocks of 16 variables (one log per block; each
   probability is at least delta > 0, and the product of 16 at least
   delta^16, so no underflow for delta > 1e-19), with the dot products of
   the forward substitution by amc_dot().  The conditionals of y go to
   bout. */
double amc_propose_lq(const double *x, double *y, const double *mu, const double *R,
                      const int *ord, int n, int kdep, double delta, double rel,
                      double zeta, int indep, const double *a, double *z, double *bout,
                      amc_hered *H) {
  double lq = 0.0, prod = 1.0, pre[AMC_BS];
  amc_hered_pass(H);
  for (int k = 0; k < n; k++) {
    int j = ord[k], k0 = k - k % AMC_BS;
    if (k == k0 && k0 < kdep) {
      /* a new block: the regressions on the earlier blocks */
      int k1 = (k0 + AMC_BS < n) ? k0 + AMC_BS : n;
      amc_dot_cols(R, n, k0, k0, (k1 < kdep) ? k1 : kdep, z, pre);
    }
    const double *Rk = (k < kdep) ? R + (size_t) k * n : NULL;
    double m = (k < kdep) ? pre[k - k0] + amc_dot(Rk + k0, z + k0, k - k0) : 0.0;
    double b = amc_hered_adj(H, j, amc_clamp(mu[j] + m, amc_bound(mu[j], delta, rel)), y);
    bout[k] = b;
    double ak = a[k];
    if (indep) {
      y[j] = (unif_rand() < b) ? 1.0 : 0.0;
    } else {
      if (x[j] == 1.0) y[j] = (unif_rand() < amc_j10(ak, b, zeta) / ak) ? 0.0 : 1.0;
      else y[j] = (unif_rand() < amc_j01(ak, b, zeta) / (1.0 - ak)) ? 1.0 : 0.0;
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
