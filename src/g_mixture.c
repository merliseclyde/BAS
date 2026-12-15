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

/* Mixtures of g-priors in linear models: log marginal likelihood (Bayes
   factor relative to the null model) and the posterior mean of the shrinkage
   factor g/(1 + g), by numerical integration over u = log(g)
   (GitHub issues #114 and #115).

   With d coefficients (including the intercept), the reference prior on the
   intercept and variance, and R2 the coefficient of determination, the Bayes
   factor of the model relative to the null model is
     m = int (1 + g)^((n - d)/2) (1 + (1 - R2) g)^(-(n - 1)/2) pi(g) dg
   and E[g/(1 + g) | Y] is the same integral with g/(1 + g) in the integrand,
   divided by m.  The prior densities pi(g) are
     JZS:       1/g ~ Gamma(1/2, alpha * n / 2) (alpha = rscale^2 in the
                BayesFactor package)
     hyper-g:   (alpha - 2)/2 (1 + g)^(-alpha/2)
     hyper-g/n: (alpha - 2)/(2 n) (1 + g/n)^(-alpha/2)
   as in Liang et al (2008).

   The integrands are written in u = log(g) (including the Jacobian g),
   centred at the mode of the log integrand, scaled by its curvature there,
   and divided by the integrand at the mode, so that they neither overflow for
   large n nor are too concentrated for the integration rule.

   Special cases:
   * the null model (d = 1) has Bayes factor 1 and shrinkage 1;
   * a saturated model (d = n, so that R2 = 1) has Bayes factor
     int pi(g) dg = 1, as the likelihood does not depend on g, and the
     posterior of g is its prior, so that the shrinkage is the prior mean of
     g/(1 + g) (2/alpha for hyper-g);
   * for a perfect fit with residual degrees of freedom (R2 = 1, d < n) the
     Bayes factor is infinite (this is how these priors resolve the
     "information paradox" of Liang et al 2008), so R2 is capped at
     1 - DBL_EPSILON, giving a very large but finite Bayes factor and
     shrinkage close to 1.  For R2 < 1 the Bayes factor and shrinkage are
     finite for every d < n (as the integrand is O(g^(-(d - 1 + alpha)/2))
     for hyper-g as g -> Inf), so no restriction on the rank is needed. */

/* maximum number of subintervals for Rdqagi; work arrays are on the stack
   rather than from R_alloc(), which is not freed until .C() returns */
#define GMIX_LIMIT 100

typedef struct gmix_params
{
  int prior;     /* GMIX_JZS, GMIX_HYPERG or GMIX_HYPERG_N */
  double R2, n, d, alpha;
  double log1mR2, logn;
  double lprior0;  /* log normalizing constant of the prior */
  double umode;  /* mode of the log integrand in u = log(g) */
  double scale;  /* u = umode + scale * v */
  double lmax;   /* log integrand at the mode */
  int shrinkage; /* k to multiply the integrand by (g/(1 + g))^k */
} gmix_params;

/* log of the integrand, as a function of u = log(g), including the Jacobian */
static double gmix_logf(double u, gmix_params *par)
{
  double val;

  val = .5 * ((par->n - par->d) * log1pExp(u) -
              (par->n - 1.0) * log1pExp(u + par->log1mR2)) + u;
  switch (par->prior) {
  case GMIX_JZS:
    val += par->lprior0 - 1.5 * u - .5 * par->alpha * par->n * exp(-u);
    break;
  case GMIX_HYPERG:
    val += par->lprior0 - .5 * par->alpha * log1pExp(u);
    break;
  case GMIX_HYPERG_N:
    val += par->lprior0 - .5 * par->alpha * log1pExp(u - par->logn);
    break;
  }
  return val;
}

/* maximize the log integrand over [lower, upper] by golden section search,
   which needs only that it is unimodal; about 35 evaluations, as the mode
   is only used to centre and scale the integrand */
static double gmix_mode(double lower, double upper, gmix_params *par)
{
  const double r = 0.5 * (sqrt(5.0) - 1.0);
  double x1, x2, f1, f2;

  x1 = upper - r * (upper - lower);
  x2 = lower + r * (upper - lower);
  f1 = gmix_logf(x1, par);
  f2 = gmix_logf(x2, par);
  while (upper - lower > 1e-4) {
    if (f1 < f2) {
      lower = x1; x1 = x2; f1 = f2;
      x2 = lower + r * (upper - lower);
      f2 = gmix_logf(x2, par);
    } else {
      upper = x2; x2 = x1; f2 = f1;
      x1 = upper - r * (upper - lower);
      f1 = gmix_logf(x1, par);
    }
  }
  return 0.5 * (lower + upper);
}

static void gmix_integrand(double *x, int n, void *ex)
{
  gmix_params *par = (gmix_params *) ex;
  double u, val;
  int i;

  for (i = 0; i < n; i++) {
    u = par->umode + par->scale * x[i];
    val = gmix_logf(u, par) - par->lmax;
    if (par->shrinkage) val -= par->shrinkage * log1pExp(-u);  /* k log(g/(1 + g)) */
    x[i] = exp(val);
  }
}

static double gmix_integrate(gmix_params *par)
{
  double bound = 0.0, epsabs, epsrel, result, abserr, work[4 * GMIX_LIMIT];
  int inf = 2, neval, ier, limit = GMIX_LIMIT, lenw, last, iwork[GMIX_LIMIT];

  /* the integrand is 1 at v = 0 and has unit curvature, so that the
     integral is about sqrt(2 pi) */
  epsabs = 1e-8;
  epsrel = 1e-8;
  lenw = 4 * limit;

  /* inf = 2: integrate v over (-Inf, Inf) */
  Rdqagi(gmix_integrand, (void *) par, &bound, &inf, &epsabs, &epsrel,
         &result, &abserr, &neval, &ier, &limit, &lenw, &last, iwork, work);
  return result;
}

/* the log Bayes factor and E[s | Y] and, if shrinkage2 is not NULL,
   E[s^2 | Y], s = g/(1 + g) */
static void gmix_moments(int prior, double R2, int n, int d, double alpha,
                         double *logmarg, double *shrinkage, double *shrinkage2);

void gmix_logmarg_shrinkage(int prior, double R2, int n, int d, double alpha,
                            double *logmarg, double *shrinkage)
{
  gmix_moments(prior, R2, n, d, alpha, logmarg, shrinkage, NULL);
}

/* the first two posterior moments of the shrinkage s = g/(1 + g) (for the
   posterior variances of the coefficients, coef.bas()) */
void gmix_shrinkage_moments(int prior, double R2, int n, int d, double alpha,
                            double *shrinkage, double *shrinkage2)
{
  double logmarg;
  gmix_moments(prior, R2, n, d, alpha, &logmarg, shrinkage, shrinkage2);
}

static void gmix_moments(int prior, double R2, int n, int d, double alpha,
                         double *logmarg, double *shrinkage, double *shrinkage2)
{
  double integral, integral_shrinkage, lower, upper, h, curv;
  gmix_params par;

  *logmarg = 0.0;
  *shrinkage = 1.0;
  if (shrinkage2 != NULL) *shrinkage2 = 1.0;
  if (d <= 1) return;
  if (d >= n) {
    /* saturated model: the Bayes factor is 1, and the shrinkage is the
       prior mean of g/(1 + g), Beta(1, alpha/2 - 1) for hyper-g */
    if (prior == GMIX_HYPERG) {
      *shrinkage = 2.0 / alpha;
      if (shrinkage2 != NULL) *shrinkage2 = 8.0 / (alpha * (alpha + 2.0));
      return;
    }
    R2 = 1.0;
    d = n;
  } else if (R2 > 1.0 - DBL_EPSILON) {
    R2 = 1.0 - DBL_EPSILON;
  }

  par.prior = prior;
  par.R2 = R2;
  par.n = (double) n;
  par.d = (double) d;
  par.alpha = alpha;
  par.log1mR2 = (R2 >= 1.0) ? R_NegInf : log1p(-R2);
  par.logn = log((double) n);
  par.shrinkage = 0;
  switch (prior) {
  case GMIX_JZS:
    par.lprior0 = .5 * log(.5 * par.n * alpha) - lgammafn(.5);
    break;
  case GMIX_HYPERG:
    par.lprior0 = log(.5 * alpha - 1.0);
    break;
  default:  /* GMIX_HYPERG_N */
    par.lprior0 = log(.5 * alpha - 1.0) - par.logn;
    break;
  }

  /* The mode of g is at most of order n/(1 - R2) and, for the hyper-g
     priors, at least of order 1/n (for JZS, alpha n); the interval is wide
     enough to contain it. */
  lower = -par.logn - 20.0;
  if (prior == GMIX_JZS) lower += log(alpha);
  upper = par.logn + 20.0 + ((R2 >= 1.0) ? 20.0 : -par.log1mR2);
  if (prior == GMIX_JZS && log(alpha) > 0.0) upper += log(alpha);
  par.umode = gmix_mode(lower, upper, &par);
  par.lmax = gmix_logf(par.umode, &par);

  /* scale by the curvature at the mode */
  h = 1e-3;
  curv = (2.0 * par.lmax - gmix_logf(par.umode + h, &par) -
          gmix_logf(par.umode - h, &par)) / (h * h);
  par.scale = (R_FINITE(curv) && curv > 0.0) ? 1.0 / sqrt(curv) : 1.0;

  integral = gmix_integrate(&par);
  par.shrinkage = 1;
  integral_shrinkage = gmix_integrate(&par);

  /* for a saturated model the integral is that of the prior, which is 1 */
  *logmarg = (d >= n) ? 0.0 : log(integral) + log(par.scale) + par.lmax;
  *shrinkage = integral_shrinkage / integral;
  if (shrinkage2 != NULL) {
    par.shrinkage = 2;
    *shrinkage2 = gmix_integrate(&par) / integral;
  }
}
