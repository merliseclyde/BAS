// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include <R.h>
#include <math.h>
#include <Rmath.h>
#include <R_ext/Applic.h>
#include "bas.h"

/* Log of the (truncated) compound confluent hypergeometric integral

     tCCH(a, b, r, s, v, theta) =
       int_0^(1/v) z^(a - 1) (1 - v z)^(b - 1) (theta + (1 - theta) v z)^(-r)
                   exp(-s z) dz,                  a > 0, b > 0, theta > 0,

   which gives the marginal likelihoods and shrinkage for the mixtures of
   g-priors in bas.glm() (Li and Clyde, 2018) through u = 1/(1 + g).
   GitHub issue #116.

   With x = v z in (0, 1) and t = log(x / (1 - x)), this is

     v^(-a) int exp(f(t)) dt,
     f(t) = a log(x) + b log(1 - x) - r log(theta + (1 - theta) x) - (s/v) x,

   whose integrand is smooth on the real line, with no endpoint
   singularities (for example (1 - v z)^(-1/2) for the intrinsic prior), and
   decays like exp(a t) and exp(-b t) in the tails.  The integrand is
   centred at the mode of f, scaled by the curvature there and divided by
   exp(f) at the mode, so that it is about a standard normal density and
   neither underflows nor is too narrow for the quadrature rule, which is
   then run with a relative tolerance of 1e-6 on each side of the mode;
   QUADPACK's error estimate is conservative, and the error in the log
   integral is below 1e-8 for a from 0.25 to 100, b from 0.25 to 5e4, s up
   to 1e5 and the priors used by bas.glm() (tests/testthat/test-tcch.R), at
   about 9 microseconds per integral.  For r = 0 and moderate s a series is
   used instead (below), at about 0.5 microseconds.

   Previously the integral was computed over z with Rdqags(), without
   scaling and with an absolute tolerance of 1.2e-4, which was met by the
   first, inaccurate, estimate whenever the integral was small (for large
   p, large Wald statistics, or the intrinsic and hyper-g/n priors), with
   errors in the log marginal likelihood of 0.01 to 55. */

typedef struct tcch_params
{
  double a, b, r, c, theta;  /* c = s / v */
  double r2, theta2, c2;     /* second factor (theta2 + c2 x)^(-r2), see
                                log_tcch2_integral() */
  double tmode, scale, fmax;
} tcch_params;

/* f(t) */
static double tcch_logf(double t, tcch_params *par)
{
  double logx = -log1pExp(-t), log1mx = -log1pExp(t), x = exp(logx);
  double val = par->a * logx + par->b * log1mx - par->c * x;

  if (par->r != 0.0) val -= par->r * log(par->theta + (1.0 - par->theta) * x);
  if (par->r2 != 0.0) val -= par->r2 * log(par->theta2 + par->c2 * x);
  return val;
}

/* f'(t) and f''(t), with x' = x (1 - x) = q and D = theta + (1 - theta) x */
static void tcch_derivs(double t, tcch_params *par, double *d1, double *d2)
{
  double x = exp(-log1pExp(-t)), omx = exp(-log1pExp(t)), q = x * omx;
  double dq = q * (omx - x);  /* q' = q (1 - 2 x) */
  double D, k;

  *d1 = par->a * omx - par->b * x - par->c * q;
  *d2 = -(par->a + par->b) * q - par->c * dq;
  if (par->r != 0.0) {
    k = par->r * (1.0 - par->theta);
    D = par->theta + (1.0 - par->theta) * x;
    *d1 -= k * q / D;
    *d2 -= k * (dq * D - (1.0 - par->theta) * q * q) / (D * D);
  }
  if (par->r2 != 0.0) {
    k = par->r2 * par->c2;
    D = par->theta2 + par->c2 * x;
    *d1 -= k * q / D;
    *d2 -= k * (dq * D - par->c2 * q * q) / (D * D);
  }
}

static void tcch_integrand(double *w, int n, void *ex)
{
  tcch_params *par = (tcch_params *) ex;
  int i;

  for (i = 0; i < n; i++) {
    w[i] = exp(tcch_logf(par->tmode + par->scale * w[i], par) - par->fmax);
  }
}

/* Find the mode of f, a root of f', which is positive as t -> -Inf (a > 0)
   and negative as t -> Inf (b > 0), by Newton's method safeguarded by
   bisection.  The starting value is the mode for r = 0 and small x,
   log(a / (b + c)), or, when c < -b (s < 0, so that the mass is near
   x = 1), for x near 1, log(-c / b).  Returns the mode and sets
   *curv = -f''(mode). */
static double tcch_mode(tcch_params *par, double *curv)
{
  double lo = R_NegInf, hi = R_PosInf, t, tnew, d1, d2, step;
  int i;

  t = (par->b + par->c > 0.0) ? log(par->a) - log(par->b + par->c)
                               : log(-par->c) - log(par->b);
  for (i = 0; i < 100; i++) {
    tcch_derivs(t, par, &d1, &d2);
    if (d1 > 0.0) lo = t; else hi = t;
    if (fabs(d1) < 1e-10 * (par->a + par->b + fabs(par->c) + fabs(par->r) +
                            fabs(par->r2))) break;
    tnew = (d2 < 0.0) ? t - d1 / d2 : R_NaN;
    if (!R_FINITE(tnew) || tnew <= lo || tnew >= hi) {
      /* bisect, or expand the bracket if it is not yet finite */
      if (R_FINITE(lo) && R_FINITE(hi)) {
        tnew = 0.5 * (lo + hi);
      } else {
        step = 1.0 + fabs(t);
        tnew = R_FINITE(lo) ? t + step : t - step;
      }
    }
    if (fabs(tnew - t) < 1e-8 * (1.0 + fabs(t))) {
      t = tnew;
      break;
    }
    t = tnew;
  }
  tcch_derivs(t, par, &d1, &d2);
  *curv = -d2;
  return t;
}

/* For r = 0 (or theta = 1) the integral is a beta function times a
   confluent hypergeometric function,
     int_0^1 x^(A-1) (1 - x)^(B-1) exp(-c x) dx = B(A, B) 1F1(A; A + B; -c),
   and for moderate |c| the series of Kummer's transformation,
     1F1(A; A + B; -c) = exp(-c) 1F1(B; A + B; c)   (c >= 0),
   has positive terms, so that it is accurate (no cancellation) and much
   faster than numerical integration: about |c| + 10 sqrt(|c|) terms.  The
   Cephes function hyperg() used before was inaccurate for some parameters
   (errors up to 0.15 in the log for hyper.g() with small Wald statistics)
   and overflowed for |c| above about 700. */
#define TCCH_SERIES_MAX 500.0

static double log_beta_exp_series(double A, double B, double c)
{
  double C = A + B, num, term = 1.0, sum = 1.0, k;

  num = (c >= 0.0) ? B : A;
  for (k = 0.0; k < 1e6; k += 1.0) {
    term *= (num + k) / (C + k) * fabs(c) / (k + 1.0);
    sum += term;
    if (k > fabs(c) && term < 1e-17 * sum) break;
  }
  return lbeta(A, B) + log(sum) - ((c >= 0.0) ? c : 0.0);
}

static double log_tcch_compute(double a, double b, double r, double s,
                               double v, double theta, double r2,
                               double theta2)
{
  double bound = 0.0, epsabs = 1e-8, epsrel = 1e-6, lower, upper, abserr, curv;
  double work[4 * 100];
  int inf_lower = -1, inf_upper = 1, neval, ier, limit = 100, lenw = 4 * 100,
      last, iwork[100];
  tcch_params par;

  if (!(a > 0.0) || !(b > 0.0) || !(theta > 0.0) || !(v > 0.0) ||
      !R_FINITE(s) || !R_FINITE(r) || !(theta2 > 0.0) || !R_FINITE(r2)) {
    return R_NaN;
  }
  if (theta2 == 1.0) r2 = 0.0;
  if ((r == 0.0 || theta == 1.0) && r2 == 0.0 && fabs(s / v) <= TCCH_SERIES_MAX) {
    return log_beta_exp_series(a, b, s / v) - a * log(v);
  }
  par.a = a;
  par.b = b;
  par.r = r;
  par.c = s / v;
  par.theta = theta;
  par.r2 = r2;
  par.theta2 = theta2;
  par.c2 = (1.0 - theta2) / v;   /* theta2 + (1 - theta2) z with z = x / v */
  par.tmode = tcch_mode(&par, &curv);
  par.fmax = tcch_logf(par.tmode, &par);

  /* scale by the curvature at the mode */
  par.scale = (R_FINITE(curv) && curv > 0.0) ? 1.0 / sqrt(curv) : 1.0;

  /* integrate below and above the mode separately: over the whole line, the
     first 15-point estimate was occasionally (wrongly) accepted, with
     relative errors of about 1e-4 (for example a = 1.5, b = 5e4, s = 1e3) */
  Rdqagi(tcch_integrand, (void *) &par, &bound, &inf_lower, &epsabs, &epsrel,
         &lower, &abserr, &neval, &ier, &limit, &lenw, &last, iwork, work);
  Rdqagi(tcch_integrand, (void *) &par, &bound, &inf_upper, &epsabs, &epsrel,
         &upper, &abserr, &neval, &ier, &limit, &lenw, &last, iwork, work);

  return log(lower + upper) + log(par.scale) + par.fmax - a * log(v);
}

/* bas.glm() evaluates the same integrals repeatedly: the normalizing
   constant of the prior for every model, and the numerator of the marginal
   likelihood again for the shrinkage.  Keep the last few values. */
#define TCCH_CACHE 4

static double log_tcch_cached(double a, double b, double r, double s, double v,
                              double theta, double r2, double theta2)
{
  static double key[TCCH_CACHE][8], value[TCCH_CACHE];
  static int used = 0, next = 0;
  double k[8] = {a, b, r, s, v, theta, r2, theta2};
  int i, j;

  for (i = 0; i < used; i++) {
    for (j = 0; j < 8; j++) {
      if (key[i][j] != k[j]) break;
    }
    if (j == 8) return value[i];
  }
  i = next;
  for (j = 0; j < 8; j++) key[i][j] = k[j];
  value[i] = log_tcch_compute(a, b, r, s, v, theta, r2, theta2);
  next = (next + 1) % TCCH_CACHE;
  if (used < TCCH_CACHE) used++;
  return value[i];
}

double log_tcch_integral(double a, double b, double r, double s, double v,
                         double theta)
{
  return log_tcch_cached(a, b, r, s, v, theta, 0.0, 1.0);
}

/* The tCCH integral with a second factor,

     int_0^(1/v) z^(a - 1) (1 - v z)^(b - 1) (theta + (1 - theta) v z)^(-r)
                 (theta2 + (1 - theta2) z)^(-r2) exp(-s z) dz,

   theta2 > 0, which gives the marginal likelihoods for GLMs with an unknown
   dispersion (Gaussian and Gamma) once the dispersion is integrated out
   under its reference prior: the likelihood of u = 1/(1 + g) is then
   proportional to u^(p/2) (kappa + (1 - kappa) u)^(-(n - 1)/2), with
   kappa = D / (D + Q) (GitHub issue #106). */
double log_tcch2_integral(double a, double b, double r, double s, double v,
                          double theta, double r2, double theta2)
{
  return log_tcch_cached(a, b, r, s, v, theta, r2, theta2);
}
