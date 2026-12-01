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

/* JZS (Jeffreys-Zellner-Siow) prior: log marginal likelihood (Bayes factor
   relative to the null model) and posterior expectation of the shrinkage
   factor g/(1 + g), by numerical integration over u = log(g)
   (GitHub issue #114).

   With d coefficients (including the intercept) and 1/g ~ Gamma(1/2,
   rscale * n / 2), the integrands are
     (1 + g)^((n - d)/2) (1 + (1 - R2) g)^(-(n - 1)/2) pi(g) g
   and the same times g/(1 + g); g is the Jacobian of u = log(g).  Both are
   shifted by the mode of g and scaled by the log integrand at the mode, so
   that they do not overflow for large n.  Previously the shrinkage was
   integrated over g without this scaling (so that it was set to 1 when the
   integral overflowed), the log marginal likelihood was computed twice, and
   for saturated models (n - d <= 1) the shrinkage was not 1, so that it
   could be greater than 1. */

typedef struct ZS_params
{
  double R2, n, d, rscale;
  double mode;   /* log integrand at the mode, subtracted */
  double shift;  /* mode of g; u is log(g / shift) */
  int shrinkage; /* 1 to multiply by g/(1 + g) */
} ZS_params;

static void ZS_integrand(double *x, int n, void *ex)
{
  ZS_params *par = (ZS_params *) ex;
  double u, val;
  int i;

  for (i = 0; i < n; i++) {
    u = x[i] + log(par->shift);  /* log(g) */
    val = -par->mode;
    val += .5 * (log1pExp(u) * (par->n - par->d) -
                 (par->n - 1.0) * log1pExp(u + log(1.0 - par->R2)));
    val += .5 * log(.5 * par->n * par->rscale) - lgamma(.5) -
           1.5 * u - .5 * par->rscale * par->n * exp(-u);
    val += u;  /* log Jacobian */
    if (par->shrinkage) {
      val -= log1pExp(-u);  /* log(g/(1 + g)) */
    }
    x[i] = exp(val);
  }
}

static double ZS_integrate(ZS_params *par)
{
  double bound = 0.0, epsabs, epsrel, result, abserr, *work;
  int inf = 2, neval, ier, limit = 200, lenw, last, *iwork;

  epsabs = R_pow(DBL_EPSILON, 0.25);
  epsrel = epsabs;
  lenw = 4 * limit;
  iwork = (int *) R_alloc((size_t) limit, sizeof(int));
  work = (double *) R_alloc((size_t) lenw, sizeof(double));

  /* inf = 2: integrate u over (-Inf, Inf) */
  Rdqagi(ZS_integrand, (void *) par, &bound, &inf, &epsabs, &epsrel,
         &result, &abserr, &neval, &ier, &limit, &lenw, &last, iwork, work);
  return result;
}

void ZS_logmarg_shrinkage(double R2, int n, int d, double rscale,
                          double *logmarg, double *shrinkage)
{
  double integral, integral_shrinkage, root = 0.0, status = 1.0;
  ZS_params par;

  /* null model, saturated models and a perfect fit: as for "ZS-null" */
  *logmarg = 0.0;
  *shrinkage = 1.0;
  if (d <= 1 || n - d <= 1 || R2 >= 1.0) return;

  par.R2 = R2;
  par.n = (double) n;
  par.d = (double) d;
  par.rscale = rscale;
  par.mode = find_mode_g_JZS(R2, n, d, &root, &status);
  par.shift = root;

  par.shrinkage = 0;
  integral = ZS_integrate(&par);
  par.shrinkage = 1;
  integral_shrinkage = ZS_integrate(&par);

  *logmarg = log(integral) + par.mode;
  *shrinkage = integral_shrinkage / integral;
}

// // return log(1 + exp(x)), preventing cancellation and overflow */
// From http://www.codeproject.com/KB/recipes/avoiding_overflow.aspx
// from  BayesFactor  bfutility
double log1pExp(double x)
{
  const double LOG_DBL_EPSILON = log(DBL_EPSILON);
  const double LOG_ONE_QUARTER = log(0.25);

  if (x > -LOG_DBL_EPSILON)
  {
    // log(exp(x) + 1) == x to machine precision
    return x;
  }
  else if (x > LOG_ONE_QUARTER)
  {
    return log( 1.0 + exp(x) );
  }
  else
  {
    // Prevent loss of precision that would result from adding small argument to 1.
    return log1p( exp(x) );
  }
}

double LogBF_ZS_null(double R2, int n, int d) {

/* this computes a Laplace approximation to the log of the Bayes factor
   with respect to the null model (intercept only), log(m_k)-log(m_0)

   R2 = 1-SSE/SST; the coefficient of determination
   n  = sample size;
   k  = number of covariates of the current model

   The prior under consideration is Zellner & Siow (1980)
*/

/* this version: JAN 14 2003 */

  void posroot(double a, double b, double c, double *root, double *status);
  double lik_null(double g, double R2,int n,int k);
  double info_null(double g, double R2, int n, int k);

  double status,root;
  double a,b,c,aux;
  int k;

  k = d - 1;
  aux=-(1-R2)*((double)k+3.);
  a=(double)n-4.-(double)k-2.*(1-R2);
  b=(double)n*(2.-R2)-3.;
  c=(double)n;

  a=a/aux;
  b=b/aux;
  c=c/aux;


  posroot(a,b,c,&root,&status);
    if (k == 0 || n <= k+1 || R2 >= 1.0) { return(0.0); }
    else {// # nocov start
      if(status!=1.){ 
	      if(status==0.) {
	        Rprintf("No positive roots R2=%lf n=%d k=%d\n",R2,n,k);}
	      else {
	        Rprintf("\n More than one positive root  R2=%lf n=%d k=%d\n",R2,n,k);}
        }
          //    else{return(lik_null(root,R2,n,k)+(log(4.*asin(1.)) - log(info_null(root,R2,n,k)))/2.);}
        else{return(lik_null(root,R2,n,k)+ log(sqrt(2.*M_PI)) - .5*log(info_null(root,R2,n,k)));}
    // # nocov  end
    // theorertically should not occur 
    }
  return(NA_REAL);  // # nocov
}

double find_mode_g_JZS(double R2, int n, int d, double *root, double *status) {
  int k;
  double aux, a, b, c, mode;
// d is dimension of model with intercept

void posroot(double a, double b, double c, double *root, double *status);
double lik_null(double g, double R2,int n,int k);

k = d - 1;
aux=-(1.0-R2)*((double)k+3.);
a=(double)n-4.-(double)k-2.*(1.0-R2);
b=(double)n*(2.-R2)-3.;
c=(double)n;

a=a/aux;
b=b/aux;
c=c/aux;

posroot(a,b,c,root,status);


if (*status != 1.0)  *root = n/20.0;  //should not occur but fix

mode = lik_null(*root,R2,n,k);  // this is log marginal at mode

return(mode);
}


double lik_null(double g, double R2, int n, int k){
/* this computes log(likelihood  x prior), where the likelihood is marginal
   on the intercept, regression coefficients and the variance
*/
  double aux;
  if (R2 >= 1.0) R2 = 1.0;
  aux=((double)n-1.-(double)k)*log(1.+g)-((double)n-1.)*log(1.+(1.-R2)*g)-
    3.*log(g)-((double)n)/g;
  aux=aux/2.;
  aux=aux+log((double)n/2.)/2.-lgammafn(.5);
  return(aux);
}


double info_null(double g,double R2,int n,int k){
  double aux;

  aux= -((double)n-1.-(double)k)/R_pow_di(1.+g,2);
  aux=aux+((double)n-1.)*R_pow_di(1.-R2,2)/R_pow_di(1.+(1.-R2)*g,2)+3/R_pow_di(g,2);
  aux=aux-2.*(double)n/R_pow_di(g,3);
  aux=-aux/2.;
  return(aux);
}

void posroot(double a, double b, double c, double *root, double *status)
{ /* this computes the real roots of a cubic polynomial; in the end, if
     status==1, root stores the nonegative root; if status is not one,
     then status is the total number of nonegative roots and root is
     useless
  */

  int i;
  double Q,R,disc,Q3,A,B,aux,x[3];

  *root = 0.;
  *status=0.;

  Q=(R_pow_di(a,2)-3.*b)/9.;
  R=(2*R_pow_di(a,3)-9*a*b+27.*c)/54.;
  Q3=R_pow_di(Q,3);

  disc=R_pow_di(R,2)-Q3;

  if(disc>=0.){
    if(R>=0) A=-cbrt(R+sqrt(disc));
    else A=-cbrt(R-sqrt(disc));

    if(A==0.) B=0.;
    else B=Q/(A);
    *root=(A+B)-a/3.;
    if(*root>=0) *status=1.;
  }
  // # nocov start
  else{
    A=acos(R/sqrt(Q3));
    aux= 2. * sqrt(Q);
    x[0]=-aux * cos(A/3.);
    x[1]=-aux * cos((A+4.*asin(1.))/3.);
    x[2]=-aux * cos((A-4.*asin(1.))/3.);
    aux=a/3.;
    for(i=0;i<3;i++) x[i]=x[i]-aux;
    for(i=0;i<3;i++){
      if (x[i]>=0.){
    	*status=*status+1.;
    	*root=x[i];
      }
    }
  } // # nocov  end
}
