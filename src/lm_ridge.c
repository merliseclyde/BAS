// Copyright (c) 2026 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include <R.h>
#include <math.h>
#include <Rmath.h>
#include <R_ext/Lapack.h>
#include <R_ext/BLAS.h>
#include "bas.h"

/* Ridge (independent normal) priors on the coefficients of a linear model:
   with X centred (bas.lm() centres it, and scales it with scaled.X = TRUE),
   a flat prior on the intercept and p(sigma^2) proportional to 1/sigma^2,

     beta_gamma | sigma^2, g ~ N(0, sigma^2 g I_q),

   where q is the number of coefficients other than the intercept.  With
   A = X_gamma'X_gamma (centred), b = X_gamma'y and SSY the centred sum of
   squares of y, the Bayes factor of the model against the null model is

     log BF(g) = -(q/2) log g - (1/2) log |A + I/g|
                 - ((n - 1)/2) log(S(g) / SSY),
     S(g) = SSY - b'(A + I/g)^{-1} b,

   (the |A + I/g|^(-1/2) factor is the |X'X + V^{-1}|^(-1/2) of data
   augmentation by the rows V^(-1/2) with responses 0).

   RIDGE_FIXED (prior code 10) uses a fixed g = alpha: a Cholesky factor of
   A + I/g.  RIDGE_HALF_CAUCHY (11) puts a half-Cauchy prior with scale
   alpha on g, p(g) = 2 / (pi alpha (1 + (g/alpha)^2)), and integrates over
   u = log(g) numerically: with the eigendecomposition A = U diag(d) U' and
   z = U'b, log |A + I/g| = sum_k log(d_k + 1/g) and S(g) = SSY - sum_k
   z_k^2 / (d_k + 1/g), so each point of the integral costs O(q).
   RIDGE_HYPER_G (12) puts the hyper-g prior with parameter alpha = a > 2
   on g, p(g) = ((a - 2)/2) (1 + g)^(-a/2) (g/(1 + g) ~ Beta(1, a/2 - 1);
   a = 4 is the prior on g in the Matlab code of Griffin et al.), with the
   same integral.  With X'X = n I (scaled, orthogonal predictors) the ridge
   prior with g is the g-prior with n g, and RIDGE_HYPER_G is "hyper-g-n".

   The coefficients returned are posterior means (the shrinkage is 1): for
   a fixed g, (A + I/g)^{-1} b; with a prior on g,
   U E[diag(1/(d_k + 1/g)) | y] z.  The standard errors are the scales of
   t distributions with n - 1 degrees of freedom, as for the g-priors
   (coef.bas() takes the posterior variance as scale^2 (n - 1)/(n - 3)): for
   a fixed g, sqrt(diag((A + I/g)^{-1}) S/(n - 1)), the scale of the
   marginal posterior, which is t; with a prior on g, that of the t with the
   variance of the mixture over g (E[sigma^2 | g, y] = S(g)/(n - 3)).  The
   variance of a coefficient along a
   direction in the null space of A (p > n, or collinear predictors) is
   that of the prior, sigma^2 g, and is infinite when E[g | y] is: the
   integrand behaves like g^(1 - r/2 - tau) for large g, with r the rank of
   A and p(g) of order g^(-tau) (tau = 2 for the half-Cauchy prior, a/2
   for hyper-g), so when r/2 + tau <= 2. */

/* element (a, b) of XtX, of which only the upper triangle is filled */
static inline double xtx_sym(const double *XtX, int p, int a, int b) {
  return (a <= b) ? XtX[(size_t) b * p + a] : XtX[(size_t) a * p + b];
}

/* the log Bayes factor (against the null model) of a ridge prior with g
   fixed, from the log determinant of A + I/g and the residual sum of
   squares S */
double ridge_logBF_fixed(int q, double logdet, double S, int nobs, double g,
                         double SSY) {
  if (q == 0) return 0.0;
  if (!(S > 0.0) || !(SSY > 0.0)) return NA_REAL;
  return -0.5 * q * log(g) - 0.5 * logdet -
    0.5 * (double) (nobs - 1) * log(S / SSY);
}

/* the half-Cauchy integrand in u = log(g), including the log prior and the
   Jacobian g, at the eigenvalues d and z = U'b.  S(g) is computed as
   RSS0 + sum_k z_k^2 t / (d_k (d_k + t)), t = 1/g, with RSS0 the residual
   sum of squares of least squares, rather than as SSY - sum_k z_k^2 /
   (d_k + t), which cancels to rounding error, and can be negative, for
   large g in a model that fits the data exactly (p >= n - 1).  Eigenvalues
   at the level of rounding error are set to 0, and their z_k (0 in exact
   arithmetic, as b is in the column space of A) also. */
typedef struct ridge_hc {
  int q, nobs, method, rank;
  double scale, SSY, rss0;
  double *d, *z;
} ridge_hc;

static void ridge_hc_init(ridge_hc *h, int q, int nobs, int method, double scale,
                          double SSY, double *d, double *z) {
  double dmax = 0.0, rss0 = SSY;
  for (int k = 0; k < q; k++) if (d[k] > dmax) dmax = d[k];
  double tol = dmax * q * DBL_EPSILON;
  int rank = 0;
  for (int k = 0; k < q; k++) {
    if (d[k] <= tol) { d[k] = 0.0; z[k] = 0.0; }
    else { rss0 -= z[k] * z[k] / d[k]; rank++; }
  }
  h->q = q; h->nobs = nobs; h->method = method; h->rank = rank;
  h->scale = scale; h->SSY = SSY;
  h->rss0 = (rss0 > 0.0) ? rss0 : 0.0;
  h->d = d; h->z = z;
}

static double ridge_hc_logf(double u, const ridge_hc *h, double *S) {
  double t = exp(-u), ld = 0.0, s = h->rss0;
  for (int k = 0; k < h->q; k++) {
    double dk = h->d[k] + t;
    ld += log(dk);
    if (h->d[k] > 0.0) s += h->z[k] * h->z[k] * t / (h->d[k] * dk);
  }
  if (!(s > 0.0)) s = DBL_MIN * h->SSY;   /* # nocov: an exact fit and t = 0 */
  if (S != NULL) *S = s;
  double lprior;
  if (h->method == RIDGE_HYPER_G) {
    /* log of ((a - 2)/2) (1 + g)^(-a/2); log(1 + g) without overflow */
    double l1g = (u > 0.0) ? u + log1p(exp(-u)) : log1p(exp(u));
    lprior = log((h->scale - 2.0) / 2.0) - 0.5 * h->scale * l1g;
  } else {
    /* log of the half-Cauchy density 2 / (pi a (1 + (g/a)^2)) */
    double r = exp(u) / h->scale;
    lprior = log(2.0 / (M_PI * h->scale)) -
      ((r > 1.0) ? 2.0 * log(r) + log1p(1.0 / (r * r)) : log1p(r * r));
  }
  return -0.5 * h->q * u - 0.5 * ld - 0.5 * (double) (h->nobs - 1) * log(s / h->SSY) +
    lprior + u;
}

/* the mode of ridge_hc_logf: a grid over u in [-40, 40], then golden
   section search around the best point of the grid */
static double ridge_hc_mode(const ridge_hc *h, double *fmax) {
  double best = 0.0, fb = R_NegInf;
  for (double u = -40.0; u <= 40.0; u += 1.0) {
    double f = ridge_hc_logf(u, h, NULL);
    if (f > fb) { fb = f; best = u; }
  }
  double a = best - 1.0, b = best + 1.0, gr = (sqrt(5.0) - 1.0) / 2.0;
  double c = b - gr * (b - a), e = a + gr * (b - a);
  double fc = ridge_hc_logf(c, h, NULL), fe = ridge_hc_logf(e, h, NULL);
  for (int it = 0; it < 100 && b - a > 1e-8; it++) {
    if (fc > fe) { b = e; e = c; fe = fc; c = b - gr * (b - a); fc = ridge_hc_logf(c, h, NULL); }
    else { a = c; c = e; fc = fe; e = a + gr * (b - a); fe = ridge_hc_logf(e, h, NULL); }
  }
  double u = 0.5 * (a + b), f = ridge_hc_logf(u, h, NULL);
  if (fb > f) { u = best; f = fb; }
  *fmax = f;
  return u;
}

/* the nodes of the trapezoid rule over u for the half-Cauchy integral: a
   step of a quarter of the posterior standard deviation of u at the mode
   (from the curvature; at most 0.5), out to where the integrand has fallen
   by exp(-40).  The trapezoid rule converges geometrically for smooth
   integrands that decay at both ends.  Returns the number of nodes, their
   locations in u and the log integrand; *h is the step. */
#define RIDGE_MAXNODES 4001
static int ridge_hc_nodes(const ridge_hc *hc, double *u, double *lf, double *step,
                          double *lfmax) {
  double fmax, umode = ridge_hc_mode(hc, &fmax);
  double del = 1e-3;
  double c2 = (ridge_hc_logf(umode + del, hc, NULL) - 2.0 * fmax +
               ridge_hc_logf(umode - del, hc, NULL)) / (del * del);
  double sd = (c2 < 0.0) ? 1.0 / sqrt(-c2) : 1.0;
  double h = fmin2(sd / 4.0, 0.5);
  int half = (RIDGE_MAXNODES - 1) / 2, nl = 0;
  /* to the left and right of the mode */
  double left[(RIDGE_MAXNODES - 1) / 2], fleft[(RIDGE_MAXNODES - 1) / 2];
  for (int i = 1; i <= half; i++) {
    double f = ridge_hc_logf(umode - i * h, hc, NULL);
    left[nl] = umode - i * h; fleft[nl++] = f;
    if (f < fmax - 40.0) break;
  }
  int n = 0;
  for (int i = nl - 1; i >= 0; i--) { u[n] = left[i]; lf[n++] = fleft[i]; }
  u[n] = umode; lf[n++] = fmax;
  for (int i = 1; i <= half; i++) {
    double f = ridge_hc_logf(umode + i * h, hc, NULL);
    u[n] = umode + i * h; lf[n++] = f;
    if (f < fmax - 40.0) break;
  }
  *step = h;
  *lfmax = fmax;
  return n;
}

/* the fit of model_m (pmodel columns, of which the one with index 0 is the
   intercept) under a ridge prior: coefficients (posterior means) and their
   posterior standard deviations in Rcoef_m and Rse_m, in the order of
   model_m; returns R2 = 1 - E[S]/SSY, and sets the log Bayes factor, the
   MSE E[S]/(n - 1) and the rank (pmodel: the prior makes every model
   estimable).  XtYwork and XtXwork (p and p^2) are workspace.
   With Xnew (nnew x p, the columns of X centred and scaled as X; NULL for
   none), fit2 is set to the squared scales of the t distributions (n - 1
   df) of the mean at each row of Xnew, ybar + x'beta: for a fixed g,
   S/(n - 1) (1/sum(w) + x'(A + I/g)^{-1}x); with a prior on g, the scale
   of the t with the variance of the mixture over g,
   E[S]/(n - 3)/sum(w) + sum_k (x'U)_k^2 E[S w_k]/(n - 3) + Var(x'v).
   With moments = 0 (the samplers with coefficients = FALSE) only the log
   marginal likelihood, R2 and the MSE are computed: the coefficients and
   standard errors are left at 0, which saves the O(q^2) work at each node
   of the quadrature (and the inverse for a fixed g). */
static double ridge_fit(double *coef, double *se, const double *XtY, const double *XtX,
                        const int *model_m, double *XtYwork, double *XtXwork,
                        double SSY, int pmodel, int p, int nobs, double *pmse_m,
                        int *rank_m, double alpha, int method, double *logmarg,
                        const double *Xnew, int nnew, double *fit2, int moments) {
  int q = 0, info = 0, inc = 1, ipos = -1;
  int *col = (int *) R_alloc(pmodel, sizeof(int));
  for (int j = 0; j < pmodel; j++) {
    if (model_m[j] == 0) ipos = j;
    else col[q++] = j;
  }
  double nw = xtx_sym(XtX, p, 0, 0), ybar = XtY[0] / nw;
  double *A = XtXwork, *b = XtYwork;
  for (int i = 0; i < q; i++) {
    b[i] = XtY[model_m[col[i]]];
    for (int l = 0; l < q; l++)
      A[(size_t) l * q + i] = xtx_sym(XtX, p, model_m[col[i]], model_m[col[l]]);
  }
  *rank_m = pmodel;
  double df = (double) (nobs - 1), S = SSY;
  for (int j = 0; j < pmodel; j++) { coef[j] = 0.0; se[j] = 0.0; }

  if (q == 0) {
    *logmarg = 0.0;
    for (int r = 0; r < nnew; r++) fit2[r] = S / df / nw;
  } else if (method == RIDGE_FIXED) {
    double g = alpha;
    for (int i = 0; i < q; i++) A[(size_t) i * q + i] += 1.0 / g;
    F77_NAME(dpotrf)("U", &q, A, &q, &info FCONE);
    if (info != 0) { *logmarg = NA_REAL; *pmse_m = NA_REAL; return NA_REAL; } // # nocov
    double logdet = 0.0;
    for (int i = 0; i < q; i++) logdet += 2.0 * log(A[(size_t) i * q + i]);
    double *beta = (double *) R_alloc(q, sizeof(double));
    memcpy(beta, b, q * sizeof(double));
    F77_NAME(dpotrs)("U", &q, &inc, A, &q, beta, &q, &info FCONE);
    S = SSY - F77_NAME(ddot)(&q, beta, &inc, b, &inc);
    if (!(S > 0.0)) S = DBL_MIN * SSY;
    *logmarg = ridge_logBF_fixed(q, logdet, S, nobs, g, SSY);
    if (!moments && nnew == 0) {
      *pmse_m = S / df;
      return 1.0 - S / SSY;
    }
    F77_NAME(dpotri)("U", &q, A, &q, &info FCONE);
    for (int i = 0; i < q; i++) {
      coef[col[i]] = beta[i];
      se[col[i]] = sqrt(A[(size_t) i * q + i] * S / df);
    }
    for (int r = 0; r < nnew; r++) {
      double quad = 0.0;
      for (int i = 0; i < q; i++) {
        double xi = Xnew[(size_t) model_m[col[i]] * nnew + r];
        for (int l = 0; l < q; l++) {
          double Ail = (i <= l) ? A[(size_t) l * q + i] : A[(size_t) i * q + l];
          quad += xi * Ail * Xnew[(size_t) model_m[col[l]] * nnew + r];
        }
      }
      fit2[r] = S / df * (1.0 / nw + quad);
    }
  } else {
    /* a prior on g: A = U diag(d) U' (dsyev overwrites A with U), z = U'b */
    double *d = (double *) R_alloc(q, sizeof(double)), wq;
    int lwork = -1;
    F77_NAME(dsyev)("V", "U", &q, A, &q, d, &wq, &lwork, &info FCONE FCONE);
    lwork = (int) wq;
    double *work = (double *) R_alloc(lwork, sizeof(double));
    F77_NAME(dsyev)("V", "U", &q, A, &q, d, work, &lwork, &info FCONE FCONE);
    if (info != 0) { *logmarg = NA_REAL; *pmse_m = NA_REAL; return NA_REAL; } // # nocov
    double *z = (double *) R_alloc(q, sizeof(double)), one = 1.0, zero = 0.0;
    F77_NAME(dgemv)("T", &q, &q, &one, A, &q, b, &inc, &zero, z, &inc FCONE);
    ridge_hc hc;
    ridge_hc_init(&hc, q, nobs, method, alpha, SSY, d, z);
    double *u = (double *) R_alloc(RIDGE_MAXNODES, sizeof(double));
    double *lf = (double *) R_alloc(RIDGE_MAXNODES, sizeof(double));
    double h, lfmax;
    int nn = ridge_hc_nodes(&hc, u, lf, &h, &lfmax);
    /* the integral, and the posterior expectations over g */
    double tot = 0.0, ES = 0.0;
    double *Ew = (double *) R_alloc(q, sizeof(double));      /* E[w_k] */
    double *ESw = (double *) R_alloc(q, sizeof(double));     /* E[S w_k] */
    double *Ev = (double *) R_alloc(q, sizeof(double));      /* E[v_j] */
    double *Ev2 = (double *) R_alloc(q, sizeof(double));     /* E[v_j^2] */
    double *wz = (double *) R_alloc(q, sizeof(double)), *v = (double *) R_alloc(q, sizeof(double));
    memset(Ew, 0, q * sizeof(double)); memset(ESw, 0, q * sizeof(double));
    memset(Ev, 0, q * sizeof(double)); memset(Ev2, 0, q * sizeof(double));
    /* for the rows of Xnew: T = Xnew U (nnew x q), and E[x'v], E[(x'v)^2] */
    double *T = NULL, *Ea = NULL, *Ea2 = NULL;
    if (nnew > 0) {
      T = (double *) R_alloc((size_t) nnew * q, sizeof(double));
      Ea = (double *) R_alloc(nnew, sizeof(double));
      Ea2 = (double *) R_alloc(nnew, sizeof(double));
      for (int r = 0; r < nnew; r++) {
        Ea[r] = 0.0; Ea2[r] = 0.0;
        for (int k = 0; k < q; k++) {
          double t = 0.0;
          for (int i = 0; i < q; i++)
            t += Xnew[(size_t) model_m[col[i]] * nnew + r] * A[(size_t) k * q + i];
          T[(size_t) k * nnew + r] = t;
        }
      }
    }
    for (int i = 0; i < nn; i++) {
      double wi = exp(lf[i] - lfmax);
      if (wi < 1e-16) continue;
      double Si, t = exp(-u[i]);
      ridge_hc_logf(u[i], &hc, &Si);
      tot += wi;
      ES += wi * Si;
      if (!moments && nnew == 0) continue;
      for (int k = 0; k < q; k++) {
        double wk = 1.0 / (d[k] + t);
        Ew[k] += wi * wk;
        ESw[k] += wi * Si * wk;
        wz[k] = wk * z[k];
      }
      /* v = U (w o z), the posterior mean of beta given g */
      F77_NAME(dgemv)("N", &q, &q, &one, A, &q, wz, &inc, &zero, v, &inc FCONE);
      for (int j = 0; j < q; j++) { Ev[j] += wi * v[j]; Ev2[j] += wi * v[j] * v[j]; }
      for (int r = 0; r < nnew; r++) {
        double a = 0.0;
        for (int k = 0; k < q; k++) a += T[(size_t) k * nnew + r] * wz[k];
        Ea[r] += wi * a;
        Ea2[r] += wi * a * a;
      }
    }
    *logmarg = lfmax + log(h * tot);
    S = ES / tot;
    if (!moments && nnew == 0) {
      *pmse_m = S / df;
      return 1.0 - S / SSY;
    }
    /* E[g | y] infinite: the prior variance along the null space of A */
    double tau = (method == RIDGE_HYPER_G) ? 0.5 * alpha : 2.0;
    if (hc.rank < q && 0.5 * hc.rank + tau <= 2.0)
      for (int k = 0; k < q; k++) if (d[k] == 0.0) ESw[k] = R_PosInf;
    double df3 = (double) (nobs - 3);
    for (int j = 0; j < q; j++) {
      double m1 = Ev[j] / tot, var = Ev2[j] / tot - m1 * m1;
      double es = 0.0;
      for (int k = 0; k < q; k++) {
        double Ujk = A[(size_t) k * q + j];
        if (Ujk != 0.0) es += Ujk * Ujk * ESw[k] / tot;
      }
      var += (df3 > 0.0) ? es / df3 : NA_REAL;
      var *= df3 / df;   /* the scale^2 of the t with this variance */
      coef[col[j]] = m1;
      se[col[j]] = (var > 0.0) ? sqrt(var) : ((ISNAN(var)) ? NA_REAL : 0.0);
    }
    for (int r = 0; r < nnew; r++) {
      double m1 = Ea[r] / tot, var = Ea2[r] / tot - m1 * m1, es = S / nw;
      if (var < 0.0) var = 0.0;   /* rounding */
      for (int k = 0; k < q; k++) {
        double t = T[(size_t) k * nnew + r];
        if (t != 0.0) es += t * t * ESw[k] / tot;
      }
      fit2[r] = (df3 > 0.0) ? (var + es / df3) * df3 / df : NA_REAL;
    }
  }
  if (ipos >= 0) {
    coef[ipos] = ybar;
    se[ipos] = sqrt(S / df / nw);
  }
  *pmse_m = S / df;
  return 1.0 - S / SSY;
}

/* the fit of a model and its log marginal likelihood (Bayes factor against
   the null model) under the prior 'method' (the codes of bas.lm()): the
   mixtures of g-priors from FitModel() (pivoted Cholesky, MLEs) and
   gexpectations(), the ridge priors from ridge_fit() (posterior means).
   Returns R2. */
double lm_fit_marginal(SEXP Rcoef_m, SEXP Rse_m, double *XtY, double *XtX, int *model_m,
                       double *XtYwork, double *XtXwork, double yty, double SSY,
                       int pmodel, int p, int nobs, int m, double *pmse_m, int *rank_m,
                       int pivot, double tol, double alpha, int method,
                       double RSquareFull, double *logmarg, double *shrinkage) {
  if (IS_RIDGE(method)) {
    const void *vmax = vmaxget();
    double R2 = ridge_fit(REAL(Rcoef_m), REAL(Rse_m), XtY, XtX, model_m, XtYwork,
                          XtXwork, SSY, pmodel, p, nobs, pmse_m, rank_m, alpha,
                          method, logmarg, NULL, 0, NULL, bas_store_coef());
    vmaxset(vmax);
    *shrinkage = 1.0;
    return R2;
  }
  double R2 = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY,
                       pmodel, p, nobs, m, pmse_m, rank_m, pivot, tol);
  gexpectations(p, *rank_m, nobs, R2, alpha, method, RSquareFull, SSY, logmarg, shrinkage);
  return R2;
}

/* the mode of g (on the scale of g) under the ridge prior 'method' on g for
   the model whose centred A (q x q, overwritten) and b are given: the
   plug-in value of g for the conditionals of the Rao-Blackwellized burnin of
   AMCMC */
double ridge_hc_gmode(double *A, const double *b, int q, int nobs, double SSY,
                      int method, double scale) {
  if (q == 0) return scale;
  const void *vmax = vmaxget();
  int info = 0, lwork = -1, inc = 1;
  double wq, one = 1.0, zero = 0.0;
  double *d = (double *) R_alloc(q, sizeof(double));
  F77_NAME(dsyev)("V", "U", &q, A, &q, d, &wq, &lwork, &info FCONE FCONE);
  lwork = (int) wq;
  double *work = (double *) R_alloc(lwork, sizeof(double));
  F77_NAME(dsyev)("V", "U", &q, A, &q, d, work, &lwork, &info FCONE FCONE);
  double *z = (double *) R_alloc(q, sizeof(double));
  F77_NAME(dgemv)("T", &q, &q, &one, A, &q, b, &inc, &zero, z, &inc FCONE);
  ridge_hc hc;
  ridge_hc_init(&hc, q, nobs, method, scale, SSY, d, z);
  double fmax, u = ridge_hc_mode(&hc, &fmax);
  vmaxset(vmax);
  return (info == 0) ? exp(u) : scale;
}

/* .Call entry for tests: the log Bayes factor, coefficients and standard
   errors of one model (0-based column indices, including 0 for the
   intercept) under a ridge prior, from the centred (and scaled) X */
// [[register]]
SEXP lm_ridge_fit(SEXP Y, SEXP X, SEXP Rweights, SEXP Rmodel, SEXP Ralpha, SEXP Rmethod) {
  SEXP RXwork = PROTECT(duplicate(X)), RYwork = PROTECT(duplicate(Y));
  int nobs = LENGTH(Y), p = INTEGER(getAttrib(X, R_DimSymbol))[1];
  int pmodel = LENGTH(Rmodel), rank_m;
  double *XtX, *XtY, *XtXwork, *XtYwork, yty = 0.0, SSY = 0.0, mse_m, logmarg;
  PrecomputeData(REAL(RXwork), REAL(RYwork), REAL(Rweights), &XtXwork, &XtYwork,
                 &XtX, &XtY, &yty, &SSY, p, nobs);
  SEXP coef = PROTECT(allocVector(REALSXP, pmodel));
  SEXP se = PROTECT(allocVector(REALSXP, pmodel));
  double R2 = ridge_fit(REAL(coef), REAL(se), XtY, XtX, INTEGER(Rmodel), XtYwork,
                        XtXwork, SSY, pmodel, p, nobs, &mse_m, &rank_m,
                        REAL(Ralpha)[0], INTEGER(Rmethod)[0], &logmarg, NULL, 0,
                        NULL, 1);
  SEXP ans = PROTECT(allocVector(VECSXP, 5));
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_VECTOR_ELT(ans, 0, ScalarReal(logmarg)); SET_STRING_ELT(nms, 0, mkChar("logmarg"));
  SET_VECTOR_ELT(ans, 1, coef); SET_STRING_ELT(nms, 1, mkChar("coefficients"));
  SET_VECTOR_ELT(ans, 2, se); SET_STRING_ELT(nms, 2, mkChar("se"));
  SET_VECTOR_ELT(ans, 3, ScalarReal(R2)); SET_STRING_ELT(nms, 3, mkChar("R2"));
  SET_VECTOR_ELT(ans, 4, ScalarReal(mse_m)); SET_STRING_ELT(nms, 4, mkChar("mse"));
  setAttrib(ans, R_NamesSymbol, nms);
  UNPROTECT(6);
  return ans;
}

/* .Call entry for predict(se.fit = TRUE) with the ridge priors: for the
   models in Rmodels (0-based columns, with 0 for the intercept), the
   squared scales of the t distributions (n - 1 df) of the mean at the rows
   of Xnew (nnew x p, centred and scaled as X), an nnew x (number of models)
   matrix, with the MSE E[S]/(n - 1) of each model (for the predictions of
   new observations) as the attribute "mse" */
// [[register]]
SEXP lm_ridge_predict(SEXP Y, SEXP X, SEXP Rweights, SEXP Rmodels, SEXP Ralpha,
                      SEXP Rmethod, SEXP Xnew) {
  SEXP RXwork = PROTECT(duplicate(X)), RYwork = PROTECT(duplicate(Y));
  int nobs = LENGTH(Y), p = INTEGER(getAttrib(X, R_DimSymbol))[1];
  int nnew = INTEGER(getAttrib(Xnew, R_DimSymbol))[0], M = LENGTH(Rmodels), rank_m;
  double *XtX, *XtY, *XtXwork, *XtYwork, yty = 0.0, SSY = 0.0, mse_m, logmarg;
  PrecomputeData(REAL(RXwork), REAL(RYwork), REAL(Rweights), &XtXwork, &XtYwork,
                 &XtX, &XtY, &yty, &SSY, p, nobs);
  SEXP ans = PROTECT(allocMatrix(REALSXP, nnew, M));
  SEXP mse = PROTECT(allocVector(REALSXP, M));
  for (int m = 0; m < M; m++) {
    SEXP Rmodel = VECTOR_ELT(Rmodels, m);
    int pmodel = LENGTH(Rmodel);
    const void *vmax = vmaxget();
    double *coef = (double *) R_alloc(pmodel, sizeof(double));
    double *se = (double *) R_alloc(pmodel, sizeof(double));
    ridge_fit(coef, se, XtY, XtX, INTEGER(Rmodel), XtYwork, XtXwork, SSY, pmodel, p,
              nobs, &mse_m, &rank_m, REAL(Ralpha)[0], INTEGER(Rmethod)[0], &logmarg,
              REAL(Xnew), nnew, REAL(ans) + (size_t) m * nnew, 1);
    REAL(mse)[m] = mse_m;
    vmaxset(vmax);
  }
  setAttrib(ans, install("mse"), mse);
  UNPROTECT(4);
  return ans;
}
