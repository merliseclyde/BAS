// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

/* Marginal likelihoods for GLMs with an unknown dispersion phi (Gaussian and
   Gamma families), GitHub issue #106.

   With the information I, the Wald statistic Q and the deviance D at unit
   dispersion, the g-prior beta | g, phi ~ N(0, g phi I^(-1)) and the
   reference prior p(alpha, phi) = 1/phi, the integrated Laplace
   approximation with the saddlepoint (extended quasi-likelihood) form of the
   likelihood, exact for the Gaussian family, gives after integrating phi

     p(Y | M, g) = K(Y) I_alpha^(-1/2) (1 + g)^(-p/2) (D + Q/(1 + g))^(-(n-1)/2),

     K(Y) = C(Y) sqrt(2 pi) Gamma((n-1)/2) 2^((n-1)/2),

   where C(Y) = prod (2 pi V(y_i) / w_i)^(-1/2) does not depend on the model,
   and phi | Y, M, g ~ IG((n-1)/2, (D + Q/(1+g))/2).  For the normal linear
   model D + Q is the total sum of squares and this is the marginal
   likelihood of Liang et al. (2008).  In terms of u = 1/(1 + g),

     p(Y | M, u) propto u^(p/2) (D + Q)^(-(n-1)/2) (kappa + (1 - kappa) u)^(-(n-1)/2),

   kappa = D / (D + Q), so that for the mixtures of g-priors that are tCCH
   distributions on u (all except g.prior and EB.local, which are closed
   form) the marginal likelihood is a tCCH integral with a second factor
   (log_tcch2_integral()).  For the Gamma family the exact likelihood
   multiplies this by exp(c(D + Q u)) (phi_correction_A()), with the
   exponent expanded to second order in u: the linear term keeps the result
   a tCCH integral and the quadratic term is replaced by its expectation.
   See the derivations for issues #15 and #106. */


/* the prior on u = 1/(1 + g) as tCCH(A, B, R, S, V, Theta), with density
   proportional to
     u^(A - 1) (1 - V u)^(B - 1) (Theta + (1 - Theta) V u)^(-R) exp(-S u)
   on (0, 1/V); *normalize is 0 for the improper Jeffreys prior.  Returns 0
   if the prior is not of this form. */
static int prior_tcch(betapriorptr *bp, double p, double *A, double *B,
                      double *R, double *S, double *V, double *Theta,
                      int *normalize)
{
  SEXP hyper = bp->hyperparams;
  const char *fam = bp->priorfamily;
  double n;

  *R = 0.0; *S = 0.0; *V = 1.0; *Theta = 1.0; *normalize = 1;

  if (strcmp(fam, "CCH") == 0 || strcmp(fam, "Jeffreys") == 0) {
    *A = REAL(getListElement(hyper, "alpha"))[0] / 2.0;
    *B = REAL(getListElement(hyper, "beta"))[0] / 2.0;
    *S = REAL(getListElement(hyper, "s"))[0] / 2.0;
    if (strcmp(fam, "Jeffreys") == 0) *normalize = 0;
  } else if (strcmp(fam, "tCCH") == 0 || strcmp(fam, "hyper-g/n") == 0) {
    *A = REAL(getListElement(hyper, "alpha"))[0] / 2.0;
    *B = REAL(getListElement(hyper, "beta"))[0] / 2.0;
    *S = REAL(getListElement(hyper, "s"))[0] / 2.0;
    *R = REAL(getListElement(hyper, "r"))[0];
    *V = REAL(getListElement(hyper, "v"))[0];
    *Theta = REAL(getListElement(hyper, "theta"))[0];
  } else if (strcmp(fam, "intrinsic") == 0) {
    n = REAL(getListElement(hyper, "n"))[0];
    *A = REAL(getListElement(hyper, "alpha"))[0] / 2.0;
    *B = REAL(getListElement(hyper, "beta"))[0] / 2.0;
    *S = REAL(getListElement(hyper, "s"))[0] / 2.0;
    *R = REAL(getListElement(hyper, "r"))[0];
    *V = (n + p + 1.0) / (p + 1.0);
    *Theta = (n + p + 1.0) / n;
  } else if (strcmp(fam, "betaprime") == 0) {
    n = REAL(getListElement(hyper, "n"))[0];
    *A = REAL(getListElement(hyper, "alpha"))[0] / 2.0;
    *B = (n - p - 1.5) / 2.0;
  } else if (strcmp(fam, "robust") == 0) {
    /* u ~ u^(-1/2) on (0, (p + 1)/(n + 1)), as in robust_glm_logmarg() */
    n = REAL(getListElement(hyper, "n"))[0];
    *A = 0.5;
    *B = 1.0;
    *V = (n + 1.0) / (p + 1.0);
  } else if (strcmp(fam, "TG") == 0) {
    /* u ~ u^(a/2 - 1) on (0, 1), as in TG_glm_logmarg() */
    *A = REAL(getListElement(hyper, "alpha"))[0] / 2.0;
    *B = 1.0;
  } else {
    /* not reached: the other priors (g.prior, EB-local, IC, testBF) are
       handled before this is called */
    return 0; // # nocov
  }
  return 1;
}

/* log int u^(p/2) (kappa + (1 - kappa) u)^(-(n-1)/2) exp(-dS u) pi(u) du and, if
   Eu is not NULL, E(u | Y, M) */
static double log_mix(double A, double B, double R, double S, double V,
                      double Theta, int normalize, double p, double n,
                      double kappa, double dS, double *Eu)
{
  double r2 = 0.5 * (n - 1.0), lnum;

  /* dS: the likelihood has the extra factor exp(-dS u) */
  lnum = log_tcch2_integral(A + 0.5 * p, B, R, S + dS, V, Theta, r2, kappa);
  if (Eu != NULL) {
    *Eu = exp(log_tcch2_integral(A + 0.5 * p + 1.0, B, R, S + dS, V, Theta, r2, kappa)
              - lnum);
  }
  if (normalize) lnum -= log_tcch_integral(A, B, R, S, V, Theta);
  return lnum;
}

/* Exact likelihood for the Gamma family.  The Gamma log-likelihood at the
   MLEs is exactly

     -D/(2 phi) + sum_i h(w_i/phi) - sum_i log(y_i),
     h(nu) = nu log(nu) - nu - log Gamma(nu),

   and the saddlepoint form replaces h(nu) by its leading Stirling term
   -log(2 pi/nu)/2, leaving R(phi) = sum_i [h(w_i/phi) + log(2 pi phi/w_i)/2]
   = -sum_i phi/(12 w_i) + O(phi^3) (fam->phi_correction).  Integrating phi
   out of the exact likelihood multiplies the saddlepoint result, as a
   function of A = D + Q u, by

     exp(c(A)),  c(A) = log E(exp(R(phi))),  phi ~ IG((n-1)/2, A/2),

   the posterior of phi under the saddlepoint form.  c(A) is small (about
   -n A/(12 (n - 3)) for unit weights) and smooth, so it is expanded about
   Abar = D + Q u0, c(A) = c0 + c1 (A - Abar) + c2 (A - Abar)^2/2, and
   exp(c1 Q u) is absorbed into the exp(-s u) term of the tCCH integral.
   Ignoring c(A) understates the log Bayes factors by about
   n (phi_0 - phi_M)/12 when the dispersions of the models differ (by 1 to
   1.5 for n = 60 and shape 4 in the derivations for issue #106). */
/* c(A) = G(A) - Gsp(A), with

     G(A) = log int exp(f(t)) dt,  f(t) = -A exp(-t)/2 - k t + R(exp(t)),

   t = log(phi) and k = (n - 1)/2, the integral over phi of the exact
   likelihood (apart from terms common to both), and
   Gsp(A) = log Gamma(k) - k log(A/2), the same integral with R = 0.  The
   integrand is unimodal and, for k at least 15, close to normal in t, so
   the integral is computed by Gauss-Hermite quadrature centred at the mode
   and scaled by the curvature (an adaptive Gauss-Hermite rule, as in
   Liu and Pierce, 1994); for smaller k by QUADPACK on each side of the
   mode.  c'(A) = -E(exp(-t))/2 + k/A, the expectation over the
   normalized integrand. */
#define GH_NODES 32

/* Gauss-Hermite rule for int exp(-z^2) f(z) dz (Golub and Welsch, 1969),
   computed once */
static int hermite_rule(double *z, double *wt)
{
  static double cz[GH_NODES], cw[GH_NODES];
  static int done = 0, ok = 0;
  double d[GH_NODES], e[GH_NODES], v[GH_NODES * GH_NODES],
    work[2 * GH_NODES];
  int i, m = GH_NODES, info;

  if (!done) {
    for (i = 0; i < m; i++) {
      d[i] = 0.0;
      e[i] = (i < m - 1) ? sqrt(0.5 * (i + 1.0)) : 0.0;
    }
    F77_CALL(dstev)("V", &m, d, e, v, &m, work, &info FCONE);
    ok = (info == 0);
    for (i = 0; i < m; i++) {
      cz[i] = d[i];
      cw[i] = M_SQRT_PI * v[i * m] * v[i * m];
    }
    done = 1;
  }
  for (i = 0; i < m; i++) {
    z[i] = cz[i];
    wt[i] = cw[i];
  }
  return ok;
}

typedef struct corr_info {
  glmstptr *fam;
  double *w, A, k, fmax;
  int n, moment;   /* weight by exp(-moment t) */
} corr_info;

static double corr_f(double t, corr_info *c)
{
  double R;

  c->fam->phi_correction_t(t, c->w, c->n, &R, NULL, NULL);
  return -0.5 * c->A * exp(-t) - c->k * t + R;
}

static void corr_integrand(double *t, int m, void *ex)
{
  corr_info *c = (corr_info *) ex;
  double val;

  for (int i = 0; i < m; i++) {
    val = corr_f(t[i], c) - c->fmax;
    val -= c->moment * t[i];
    /* the tails, where phi overflows, contribute nothing */
    t[i] = R_FINITE(val) ? exp(val) : 0.0;
  }
}

static double corr_quadpack(corr_info *c, double mode)
{
  double epsabs = 0.0, epsrel = 1e-10, lower, upper, abserr;
  double work[4 * 100];
  int inf_lower = -1, inf_upper = 1, neval, ier, limit = 100, lenw = 4 * 100,
      last, iwork[100];

  Rdqagi(corr_integrand, (void *) c, &mode, &inf_lower, &epsabs, &epsrel,
         &lower, &abserr, &neval, &ier, &limit, &lenw, &last, iwork, work);
  Rdqagi(corr_integrand, (void *) c, &mode, &inf_upper, &epsabs, &epsrel,
         &upper, &abserr, &neval, &ier, &limit, &lenw, &last, iwork, work);
  return lower + upper;
}

static double phi_correction_A(glmstptr *fam, double *w, int n, double A,
                               double *c1, double *c2)
{
  corr_info c = {fam, w, A, 0.5 * (n - 1.0), 0.0, n, 0};
  double t, R, R1, R2, d1, d2 = -1.0, step, sd, z[GH_NODES], wt[GH_NODES],
    tj, fj, I0 = 0.0, I1 = 0.0, I2 = 0.0;
  int it, j;

  /* the mode, by Newton's method from the mode for R = 0, phi = A/(2k) */
  t = log(0.5 * A / c.k);
  for (it = 0; it < 50; it++) {
    fam->phi_correction_t(t, w, n, &R, &R1, &R2);
    d1 = 0.5 * A * exp(-t) - c.k + R1;
    d2 = -0.5 * A * exp(-t) + R2;
    if (!(d2 < 0.0)) break;   // # nocov: the integrand is log-concave
    step = -d1 / d2;
    if (fabs(step) > 1.0) step = (step > 0.0) ? 1.0 : -1.0;
    t += step;
    if (fabs(step) < 1e-10) break;
  }
  c.fmax = corr_f(t, &c);

  if (c.k >= 15.0 && d2 < 0.0 && hermite_rule(z, wt)) {
    sd = sqrt(-1.0 / d2);
    for (j = 0; j < GH_NODES; j++) {
      tj = t + M_SQRT2 * sd * z[j];
      fj = wt[j] * exp(z[j] * z[j] + corr_f(tj, &c) - c.fmax);
      if (!R_FINITE(fj)) fj = 0.0;   // # nocov
      I0 += fj;
      I1 += fj * exp(-tj);
      I2 += fj * exp(-2.0 * tj);
    }
    I0 *= M_SQRT2 * sd;
    I1 *= M_SQRT2 * sd;
    I2 *= M_SQRT2 * sd;
  } else {
    I0 = corr_quadpack(&c, t);
    if (c1 != NULL) {
      c.moment = 1;
      I1 = corr_quadpack(&c, t);
      c.moment = 2;
      I2 = corr_quadpack(&c, t);
    }
  }
  if (c1 != NULL) {
    /* c'(A) = -E(1/phi)/2 + k/A, c''(A) = Var(1/phi)/4 - k/A^2 */
    *c1 = -0.5 * I1 / I0 + c.k / A;
    *c2 = 0.25 * (I2 / I0 - (I1 / I0) * (I1 / I0)) - c.k / (A * A);
  }
  return log(I0) + c.fmax - (lgammafn(c.k) - c.k * log(0.5 * A));
}

/* Marginal likelihood with phi integrated out.  Sets *shrinkage to
   E(g/(1 + g) | Y, M) and *disp to E(D + Q u | Y, M)/(n - 1), the scale of
   the posterior of phi that is used, with n - 1 degrees of freedom, for the
   Student t posterior of the coefficients and predictions; it is the
   estimate SSY (1 - shrinkage R2)/(n - 1) of bas.lm() for the Gaussian
   family.  The posterior mean of phi is (n - 1)/(n - 3) times this. */
static double dispersion_integrate(betapriorptr *bp, glmstptr *fam,
                                   double logC, double *w, int pmodel,
                                   int nobs, double D, double Q,
                                   double logdet_Iintercept,
                                   double *shrinkage, double *disp)
{
  double p = (double) pmodel, n = (double) nobs, A, B, R, S, V, Theta, kappa,
    g, Eu = 1.0, Eu2, F, lK, lpY, Abar, u0, c0, c1, c2;
  int normalize, exact = (fam->phi_correction != NULL);

  /* a perfect fit (D = 0) is not possible for continuous data, but guard
     against log(0) and kappa = 0, for which the integral diverges */
  D = fmax2(D, DBL_EPSILON * fmax2(D + Q, 1.0));
  lK = logC + M_LN_SQRT_2PI + lgammafn(0.5 * (n - 1.0)) + 0.5 * (n - 1.0) * M_LN2
       - 0.5 * logdet_Iintercept;

  if (pmodel < 1) {
    lpY = lK - 0.5 * (n - 1.0) * log(D);
    if (exact) lpY += phi_correction_A(fam, w, nobs, D, NULL, NULL);
  } else if (strcmp(bp->priorfamily, "g.prior") == 0 ||
             strcmp(bp->priorfamily, "EB-local") == 0) {
    if (strcmp(bp->priorfamily, "g.prior") == 0) {
      g = REAL(getListElement(bp->hyperparams, "g"))[0];
    } else {
      /* maximizes (1 + g)^(-p/2) (D + Q/(1 + g))^(-(n-1)/2):
         g = max(F - 1, 0) with F = (Q/p) / (D/(n - 1 - p)), the local EB
         estimate of Liang et al. (2008), and g = 0 if p >= n - 1 */
      F = (n - 1.0 - p > 0.0) ? (Q / p) / (D / (n - 1.0 - p)) : 0.0;
      g = fmax2(F - 1.0, 0.0);
    }
    Eu = 1.0 / (1.0 + g);
    lpY = lK - 0.5 * p * log1p(g) - 0.5 * (n - 1.0) * log(D + Q * Eu);
    if (exact) lpY += phi_correction_A(fam, w, nobs, D + Q * Eu, NULL, NULL);
  } else if (prior_tcch(bp, p, &A, &B, &R, &S, &V, &Theta, &normalize)) {
    /* the beta-prime prior is improper for p >= n - 1.5 */
    if (!(B > 0.0)) {
      *shrinkage = 1.0;
      *disp = NA_REAL;
      return R_NegInf;
    }
    kappa = D / (D + Q);
    c0 = c1 = c2 = 0.0;
    if (exact) {
      /* expand c(A) about A at the maximum of the likelihood of u,
         u0 = min(p D/((n - 1 - p) Q), 1) (as for EB-local): the linear term
         is absorbed into the tCCH integral and the quadratic term is
         approximated by its posterior expectation,
         c2 Q^2 E((u - u0)^2 | Y, M)/2 */
      u0 = (n - 1.0 - p > 0.0) ? fmin2(p * D / ((n - 1.0 - p) * Q), 1.0) : 1.0;
      Abar = D + Q * u0;
      c0 = phi_correction_A(fam, w, nobs, Abar, &c1, &c2) + c1 * (D - Abar);
    }
    lpY = lK - 0.5 * (n - 1.0) * log(D + Q) + c0 +
          log_mix(A, B, R, S, V, Theta, normalize, p, n, kappa, -c1 * Q, &Eu);
    if (exact) {
      Eu2 = exp(log_tcch2_integral(A + 0.5 * p + 2.0, B, R, S - c1 * Q, V,
                                   Theta, 0.5 * (n - 1.0), kappa) -
                log_tcch2_integral(A + 0.5 * p, B, R, S - c1 * Q, V, Theta,
                                   0.5 * (n - 1.0), kappa));
      lpY += 0.5 * c2 * Q * Q * (Eu2 - 2.0 * u0 * Eu + u0 * u0);
    }
  } else {
    error("prior %s is not available for the %s family", // # nocov
          bp->priorfamily, bp->samplingmodel);          // # nocov
  }
  /* the null model: the same value as for a known dispersion */
  *shrinkage = (pmodel >= 1) ? 1.0 - Eu : bp->shrinkage_fun(bp->hyperparams, 0, 0.0, 0);
  *disp = (D + Q * Eu) / (n - 1.0);
  return lpY;
}


/* Empirical Bayes: phi maximizes the marginal likelihood p(Y | M, phi),
   with g integrated out, which is the marginal likelihood for a known
   dispersion phi (the prior's own logmarglik_fun) with the Wald statistic
   Q/phi, the information I/phi and the log-likelihood at phi. */
typedef struct eb_info {
  betapriorptr *bp;
  glmstptr *fam;
  double *Y, *mu, *w, D, Q, logdet_Iintercept;
  int n, pmodel;
} eb_info;

/* Brent's (1973) minimizer on [ax, bx] (golden section with parabolic
   interpolation); Brent_fmin() in R is not part of the API */
static double fmin_brent(double ax, double bx, double (*f)(double, void *),
                         void *info, double tol)
{
  const double c = (3.0 - sqrt(5.0)) * 0.5, eps = sqrt(DBL_EPSILON);
  double a = ax, b = bx, v, w, x, d = 0.0, e = 0.0, fu, fv, fw, fx, p, q, r,
         tol1, tol2, u, xm;

  v = w = x = a + c * (b - a);
  fv = fw = fx = f(x, info);
  for (int it = 0; it < 200; it++) {
    xm = 0.5 * (a + b);
    tol1 = eps * fabs(x) + tol / 3.0;
    tol2 = 2.0 * tol1;
    if (fabs(x - xm) <= tol2 - 0.5 * (b - a)) break;
    p = q = r = 0.0;
    if (fabs(e) > tol1) {
      r = (x - w) * (fx - fv);
      q = (x - v) * (fx - fw);
      p = (x - v) * q - (x - w) * r;
      q = 2.0 * (q - r);
      if (q > 0.0) p = -p; else q = -q;
      r = e;
      e = d;
    }
    if (fabs(p) >= fabs(0.5 * q * r) || p <= q * (a - x) || p >= q * (b - x)) {
      e = (x < xm) ? b - x : a - x;   /* golden section step */
      d = c * e;
    } else {
      d = p / q;                      /* parabolic step */
      u = x + d;
      if (u - a < tol2 || b - u < tol2) d = (x < xm) ? tol1 : -tol1;
    }
    u = (fabs(d) >= tol1) ? x + d : ((d > 0.0) ? x + tol1 : x - tol1);
    fu = f(u, info);
    if (fu <= fx) {
      if (u < x) b = x; else a = x;
      v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
    } else {
      if (u < x) a = u; else b = u;
      if (fu <= fw || w == x) {
        v = w; fv = fw; w = u; fw = fu;
      } else if (fu <= fv || v == x || v == w) {
        v = u; fv = fu;
      }
    }
  }
  return x;
}

static double eb_negloglik(double logphi, void *ex)
{
  eb_info *e = (eb_info *) ex;
  double phi = exp(logphi), val;

  val = e->bp->logmarglik_fun(e->bp->hyperparams, e->pmodel, e->Q / phi,
                              e->fam->loglik_phi(e->Y, e->mu, e->w, e->D, phi, e->n),
                              e->logdet_Iintercept - logphi, 0);
  return R_FINITE(val) ? -val : DBL_MAX;
}

/* the maximizer of p(Y | M, phi) over log(phi) */
static double eb_mode(eb_info *e)
{
  double lo, hi, Dpos = fmax2(e->D, DBL_EPSILON * fmax2(e->D + e->Q, 1.0));

  /* the estimate is near D/n to (D + Q)/(n - 1 - p); search a wider
     interval on the log scale */
  lo = log(Dpos / (double) e->n) - 3.0;
  hi = log((Dpos + e->Q) / fmax2((double) (e->n - 1 - e->pmodel), 1.0)) + 3.0;
  return fmin_brent(lo, hi, eb_negloglik, e, 1e-8);
}

static double dispersion_EB(betapriorptr *bp, glmstptr *fam, double *Y,
                            double *mu, double *w, int n, int pmodel, double D,
                            double Q, double logdet_Iintercept,
                            double *shrinkage, double *disp)
{
  eb_info e = {bp, fam, Y, mu, w, D, Q, logdet_Iintercept, n, pmodel};
  double logphi = eb_mode(&e);

  *disp = exp(logphi);
  *shrinkage = bp->shrinkage_fun(bp->hyperparams, pmodel, Q / *disp, 0);
  return -eb_negloglik(logphi, &e);
}


/* Log marginal likelihood for a family with an unknown dispersion, or NaN
   (in which case the caller uses the known-dispersion code) for the
   priors that do not integrate over phi: AIC, BIC and the test-based Bayes
   factors use the log-likelihood at the plug-in dispersion, as before. */
double dispersion_glm_logmarg(betapriorptr *bp, glmstptr *fam, double *Y,
                              double *mu, double *w, int n, int pmodel,
                              double D, double Q, double logdet_Iintercept,
                              double *shrinkage, double *disp)
{
  *disp = NA_REAL;
  if (fam->dispersion_method == 0 ||
      strcmp(bp->priorclass, "IC") == 0 ||
      strcmp(bp->priorfamily, "testBF.prior") == 0) {
    return R_NaN;
  }
  if (fam->dispersion_method == 2) {
    return dispersion_EB(bp, fam, Y, mu, w, n, pmodel, D, Q,
                         logdet_Iintercept, shrinkage, disp);
  }
  return dispersion_integrate(bp, fam, fam->eql_logconst(Y, w, n), w, pmodel,
                              n, D, Q, logdet_Iintercept, shrinkage, disp);
}
