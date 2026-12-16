// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"



/* column j of the lazy X'X: X'x_j, computed (O(np)) and kept */
const double *xtx_column(XtXmat *M, int j) {
  if (M->col[j] == NULL) {
    double one = 1.0, zero = 0.0;
    int inc = 1;
    double *c = (double *) R_alloc(M->p, sizeof(double));
    F77_NAME(dgemv)("T", &M->n, &M->p, &one, M->X, &M->n, M->X + (size_t) j * M->n, &inc,
                    &zero, c, &inc FCONE);
    M->col[j] = c;
    M->ncol++;
  }
  return M->col[j];
}

/* the workspace for the X'X of a model, made before a region whose R_alloc
   memory is released (vmaxset) */
void xtx_prepare(XtXmat *M, const int *model_m, int pmodel) {
  if (M->dense != NULL) return;
  xtx_work(M, (size_t) pmodel * pmodel, 0);
}

/* workspace of at least len doubles (which: 0 for work, 1 for work2) */
double *xtx_work(XtXmat *M, size_t len, int which) {
  double **w = which ? &M->work2 : &M->work;
  size_t *cap = which ? &M->wcap2 : &M->wcap;
  if (*cap < len) {
    size_t c = (*cap > 0) ? *cap : 64;
    while (c < len) c *= 2;
    *w = (double *) R_alloc(c, sizeof(double));
    *cap = c;
  }
  return *w;
}

void PrecomputeData(double *Xwork, double *Ywork, double *wts, double **pXtXwork, double **pXtYwork, XtXmat **pXtX, double **pXtY, double *yty, double *SSY, int p, int nobs, int allow_lazy) {
//	char uplo[] = "U", trans[]="T";
	double one=1.0, zero=0.0, nwts=0.0;
	int inc=1, i, j,l;

	/* dense unless the two p x p matrices (X'X and the workspace) would take
	   more than getOption("BAS.xtx.mb") MB */
	double mb = 512.0;
	SEXP opt = GetOption1(install("BAS.xtx.mb"));
	if (opt != R_NilValue && length(opt) == 1 && !ISNAN(asReal(opt))) mb = asReal(opt);
	int lazy = allow_lazy && (16.0 * (double) p * (double) p > mb * 1048576.0);

	XtXmat *M = (XtXmat *) R_alloc(1, sizeof(XtXmat));
	M->p = p; M->n = nobs; M->dense = NULL; M->X = Xwork; M->col = NULL; M->ncol = 0;
	M->work = NULL; M->work2 = NULL; M->wcap = 0; M->wcap2 = 0;
	*pXtX = M;
	size_t p2 = (size_t) p * p;
	if (lazy) {
	  M->col = (double **) R_alloc(p, sizeof(double *));
	  for (j = 0; j < p; j++) M->col[j] = NULL;
	  *pXtXwork = xtx_work(M, 4096, 0);
	} else {
	  M->dense = (double *) R_alloc(p2, sizeof(double));
	  memset(M->dense, 0, p2 * sizeof(double));
	  M->work = (double *) R_alloc(p2, sizeof(double));
	  M->wcap = p2;
	  *pXtXwork = M->work;
	}
	*pXtYwork = (double *) R_alloc(p, sizeof(double));
	*pXtY = (double *) R_alloc(p, sizeof(double));
	memset(*pXtY,0.0, p * sizeof(double));

	for (j=0, l=0; j < p; j++) {
	  for	 (i=0; i < nobs; i++) {
	    Xwork[l] = Xwork[l]*wts[i];
	    l = l + 1;
	  }
	}

// wts are actully sqrt of weights
	for (i = 0; i< nobs; i++) {
	   Ywork[i] = Ywork[i]*wts[i];
	   *yty += Ywork[i]*Ywork[i];
	}

	//precompute XtX

	if (!lazy)
	  F77_NAME(dsyrk)("U", "T", &p, &nobs, &one, &Xwork[0], &nobs, &zero, M->dense, &p FCONE FCONE);

	double ybar = 0.0;

	ybar = F77_NAME(ddot)(&nobs, &Ywork[0], &inc, &wts[0], &inc);	// sum y*wts^2
	nwts = F77_NAME(ddot)(&nobs, &wts[0], &inc, &wts[0], &inc);	// sum wts^2
	ybar = ybar/nwts;

	*yty = F77_NAME(ddot)(&nobs, &Ywork[0], &inc, &Ywork[0], &inc);
	*SSY = *yty - (double) nwts* ybar *ybar;

// compute X^TY
	F77_NAME(dgemv)("T", &nobs, &p, &one, &Xwork[0], &nobs, &Ywork[0], &inc, &zero, 
                  *pXtY,&inc FCONE);
}


/* Version of gexpectations that can be called directly from R */
/* E[s^2 | Y] for the shrinkage s = g/(1 + g) of each model (rank pmodel,
   R2), given E[s | Y] in shrinkage (as stored by the samplers), for the
   posterior variances of the coefficients in coef.bas(): E[s]^2 + Var(s | Y).
   Var(s | Y) is 0 with g fixed (g-prior; EB-local and EB-global, which plug
   in an estimate of g; ZS-full, which has no exact form here) and, for the
   mixtures of g-priors, from numerical integration (g_mixture.c), also for
   the Laplace approximations hyper-g-laplace (hyper-g) and ZS-null (JZS). */
void shrinkage_moments_vect(int *nmodels, int *pmodel, int *nobs, double *R2,
                            double *alpha, int *method, double *shrinkage,
                            double *shrinkage2) {
  for (int i = 0; i < *nmodels; i++) {
    double m1, m2, var = 0.0;
    int prior = -1;
    switch (*method) {
    case 1: case 6: prior = GMIX_HYPERG; break;
    case 4: case 9: prior = GMIX_JZS; break;
    case 8: prior = GMIX_HYPERG_N; break;
    default: break;
    }
    if (prior >= 0 && pmodel[i] > 1) {
      gmix_shrinkage_moments(prior, R2[i], *nobs, pmodel[i], *alpha, &m1, &m2);
      var = m2 - m1 * m1;
      if (!(var > 0.0)) var = 0.0;
    }
    shrinkage2[i] = shrinkage[i] * shrinkage[i] + var;
  }
}

void gexpectations_vect(int *nmodels, int *p, int *pmodel, int *nobs, double *R2, double *alpha, int *method,
                        double *RSquareFull, double *SSY, double *logmarg, double *shrinkage) {

  int i;
     for (i=0; i < *nmodels; i++) {
	 gexpectations(*p, pmodel[i],  *nobs,  R2[i], *alpha, *method,
		        *RSquareFull,  *SSY,  &logmarg[i],  &shrinkage[i]);

	     }
}



void gexpectations(int p, int pmodel, int nobs, double R2, double alpha, int method,  double RSquareFull, double SSY, double *logmarg, double *shrinkage) {


  *shrinkage = 1.0;

   if (!R_FINITE(R2) || R2 > 1.0 + sqrt(DBL_EPSILON) || R2 < 0.0) {
     *logmarg = NA_REAL;
     return;
     }
   // R2 slightly above 1 from rounding error for saturated models or perfect
   // fits (GitHub issue #115)
   if (R2 > 1.0) R2 = 1.0;
    switch (method) {
     case 0:
      *logmarg = logBF_gprior(R2, nobs, pmodel,alpha);
      if (pmodel > 1) *shrinkage = alpha/(1.0 + alpha);

      break;
     case 1:
      // Gauss hypergeometric function, with numerical integration when it
      // overflows or is not accurate
      *logmarg = logBF_hyperGprior(R2, nobs, pmodel,alpha);
      *shrinkage = shrinkage_hyperg(R2, nobs, pmodel, alpha);
      if (!R_FINITE(*logmarg) || !R_FINITE(*shrinkage)) {
        gmix_logmarg_shrinkage(GMIX_HYPERG, R2, nobs, pmodel, alpha,
                               logmarg, shrinkage);
      }
      break;
     case 2:
      *logmarg = logBF_EB(R2, nobs, pmodel,alpha);
      *shrinkage = shrinkage_EB_local(R2, nobs, pmodel,alpha);
      break;
     case 3:
     *logmarg = BIC(R2, nobs, pmodel,SSY);
     *shrinkage = 1.0;
      break;
     case 4:
      *logmarg = LogBF_ZS_null(R2, nobs, pmodel);
      *shrinkage = E_ZS_approx_null(R2,nobs,pmodel-1);
      break;
     case 5:
       *logmarg = LogBF_ZS_full(RSquareFull, R2, nobs, p, pmodel);
       *shrinkage = 1.0;
      break;
      case 6:
        *logmarg =  logBF_hyperGprior_laplace(R2, nobs, pmodel,alpha);
      	*shrinkage = shrinkage_laplace(R2, nobs, pmodel, alpha);
      break;
      case 7:
	*logmarg =  AIC(R2,  nobs, pmodel,SSY);
	*shrinkage = 1.0;
      break;
      case 8:
      gmix_logmarg_shrinkage(GMIX_HYPERG_N, R2, nobs, pmodel, alpha,
                             logmarg, shrinkage);
      break;
    case 9:
      // alpha is rscale as in BayesFactor package
      gmix_logmarg_shrinkage(GMIX_JZS, R2, nobs, pmodel, alpha,
                             logmarg, shrinkage);
      break;
  default: // # nocov start
      // should not get here: bas.lm() checks the prior
      error("Method must be one of g-prior, hyper-g, laplace (hyper-g), AIC, BIC, ZS-null, or ZS-full\n");
      break; // # nocov end
    }
}




int cholregpivot(double *XtY, double *XtX, double *coefficients, double *se, double *mse, int p, int n,
                 int pivot, double tol)
{
	/* On entry *coefficients equals X'Y, which is over written with the OLS estimates */
	/* On entry MSE = Y'Y */

  double  ete=0.0,  *work, *tmpcoef;
	int  job, l, i, j, info, inc, rank, *piv;

	inc = 1;
	job = 01;
	info = 1;

	/* the work arrays are released on return (vmaxset below); R_alloc alone
	   keeps them until the .Call returns, about 1.4 KB for every model fit
	   by a sampler (GitHub issue #20) */
	const void *vmax = vmaxget();
	piv  = (int *)  R_alloc(p, sizeof(int));
	memset(piv, 0, p*sizeof(int));

	tmpcoef  = (double *)  R_alloc(p, sizeof(double));
	if (p > 1) {
    work =  (double *) R_alloc(p*p, sizeof(double)); }
	else {
	 // error(" called cholreg with p = 1 \n Fixme \n");
	  work = (double *) R_alloc(2*p, sizeof(double));
	}

// compute Cholesky decomposition of X^TX using pivoting
	F77_NAME(dpstrf)("U", &p, &XtX[0], &p, &piv[0], &rank, &tol, &work[0], &info FCONE);

	// copy XtY to tmpcoef based on pivot order
  for (i=0; i < p; i++){
    tmpcoef[i] = XtY[piv[i]-1];
  }


  if (rank < p) {
    memset(work, 0.0 , p*p*sizeof(double));
  // get  r x r part of pivoted XtX
    for (j =0, l=0; j < rank; j++) {
      for (i=0; i <  rank; i++) {
       work[l] = XtX[j*p + i];
         l += 1;
        }
      }
  }
  else {
    memcpy(work, XtX, p*p*sizeof(double));
    }
 // solve for OLS as before
 //
 F77_NAME(dpotrs)("U", &rank, &inc, &work[0],&rank,&tmpcoef[0],&rank, &info FCONE);


 /* R^TR b = XtY
  * let  m = R b
  * solve for m R^T m = XtY
  * solve for b Rb = m
  */

//  F77_NAME(dtrsm)("L", "U", "T", "N", &rank, &inc, &one,
//                  &work[0], &rank, &tmpcoef[0], &rank);

// now solve second
//
//  F77_NAME(dtrsm)("L", "U", "N", "N", &rank, &inc, &one,
//           &work[0], &rank, &tmpcoef[0], &rank);


 // memset(coefficients, 0.0, p*sizeof(double));
for (i = rank; i < p; i++) {tmpcoef[i] = 0.0;}
//  copy back in correct order; non-estimable coefficients are 0
	for (i = 0; i < p; i++) {
	  coefficients[piv[i] -1] = tmpcoef[i];
//	  Rprintf("%d %lf\n", piv[i]-1, coefficients[piv[i]-1]);
	}



//  Find inverse
//   extract upper rank x rank component of R

// calculate hat-beta^T X^TX hat-beta = hat-beta^T R^TR hat-beta
// so calculate w = R hat-beta using chol
// then calculate w^Tw using ddot
ete = 0.0;
// F77_CALL(dtrmv)("U", "N", "N", &rank, &XtX[0], &p, &tmpcoef[0], &inc);
//  ete = F77_NAME(ddot)(&rank, &tmpcoef[0], &inc, &tmpcoef[0], &inc);

//	Rprintf("using chol YtY= %lf ete = %lf rank = %d,  p = %d\n", *mse, ete, rank, p);

	// calculate regression Sum of Squares
		ete = F77_NAME(ddot)(&p, &coefficients[0], &inc, &XtY[0], &inc);

//	Rprintf("YtY= %lf ete = %lf rank = %d,  p = %d", *mse, ete, rank, p);

//	Issue #96
	if ( n <= rank ) {
	  *mse = 0.0;
	}
	else {
	  *mse = (*mse - ete)/((double) (n - rank));
	}

//	Rprintf(" mse = %lf\n", *mse);

   F77_NAME(dpotri)("U", &rank, &work[0],&rank, &job FCONE);
//  QR2cov(&XtX[0], &work[0], &XtX[0], rank, p);

  memset(se, 0.0, p*sizeof(double));

	for (j=0, l=0; j < rank; j++)  {
		for (i=0; i <  rank; i++) {
			if (i == j)  {
  				se[piv[j]-1] = sqrt(work[l] * *mse);
			}
			l += 1;
		}
	}
	vmaxset(vmax);
return(rank);
  }

void cholreg(double *XtY, double *XtX, double *coefficients, double *se, double *mse, int p, int n)
{
  /* On entry *coefficients equals X'Y, which is over written with the OLS estimates */
  /* On entry MSE = Y'Y */

  double   ete = 0.0;
//  double   tol=100*DBL_EPSILON;
  int  job, l, i, j, info, inc;

  inc = 1;
  job = 01;
  info = 1;

  // LAPACK Equivalent
  // compute Cholesky decomposition of X^TX using pivoting
  //  F77_NAME(dpstrf)("U", &p, &XtX[0],&p, &piv[0], &rank, &tol, &work[0], &info);

  // compute Cholesky decomposition of X^TX; no pivoting
   F77_NAME(dpotrf)("U",&p, &XtX[0],&p, &info FCONE);
 // solve for coefficients
   F77_NAME(dpotrs)("U", &p, &inc, &XtX[0],&p,&coefficients[0],&p, &info FCONE);

  // Find inverse to obtain SE
  F77_NAME(dpotri)("U", &p, &XtX[0],&p, &job FCONE);
  ete = F77_NAME(ddot)(&p, &coefficients[0], &inc, &XtY[0], &inc);

  if ( n <= p) {
    *mse = 0.0;
  }
  else {
    *mse = (*mse - ete)/((double) (n - p));
  }

  for (j=0, l=0; j < p; j++)  {
    for (i=0; i <  p; i++) {
      if (i == j)  {
        se[j] = sqrt(XtX[l] * *mse);
      }
      l += 1;
    }
  }
}



double logBF_gprior( double Rsquare, int n,  int p, double g)
  {  double logmargy;
  /* log Marginal under reference prior for phi, intercept and
     g prior for regression coefficients
     log marginal for null model is 0 */
    logmargy =  .5*(log(1.0 + g) * ((double) (n - p))  - log(1.0 + g * (1.0- Rsquare)) * ((double)(n - 1)));
  if (p == 1 ||  p >= n) logmargy = 0.0;
  return(logmargy);
  }


double BIC(double Rsquare, int n,  int p, double SSY)
  {  double logmargy, sigma2, dn, dp;
  dn = (double) n;
  dp = (double) p;
  sigma2 = SSY*(1.0 - Rsquare);
  logmargy =  -.5*(dn*log(sigma2) +  dp*log(dn));
  return(logmargy);
  }


double AIC(double Rsquare, int n,  int p, double SSY)
  {  double logmargy, sigma2, dn, dp;
  dn = (double) n;
  dp = (double) p;
  sigma2 = SSY*(1.0 - Rsquare);
  logmargy =  -.5*(dn*log(sigma2) +  dp*2.0);
  return(logmargy);
  }


double shrinkage_EB_local(double R2, int n, int p, double alpha)
 {
   /* R2 = Y'PxY/Y'Y
      n = sample size
      p = number of rank of X (including intercept)
      alpha = prior hyperparameter
   */

   double  ghat, dn, dp, shrinkage;

    dn = (double) n - 1.0;
    dp = (double) p - 1.0;
    if (dp > 0.0) {
      ghat =  (((dn-dp)/dp)*R2/(1.0 - R2)) - 1.0;
      if (ghat < 0.0) ghat = 0.0;
      shrinkage = ghat/(1.0 + ghat);
      if (dp >= dn) shrinkage = 0.0;
    }
    else shrinkage = 1.0;

  return(shrinkage);
}

extern double hyp2f1(double a, double b, double c, double x);

/* hyper-g prior (Liang et al 2008), with d = p coefficients including the
   intercept: the Bayes factor relative to the null model is
     (alpha - 2)/(p - 1 + alpha - 2) 2F1((n - 1)/2, 1; (p - 1 + alpha)/2; R2)
   and E[g/(1 + g) | Y] is
     2/(p - 1 + alpha) 2F1((n - 1)/2, 2; (p + 1 + alpha)/2; R2) /
                       2F1((n - 1)/2, 1; (p - 1 + alpha)/2; R2).
   These return NA_REAL when 2F1 overflows (hyp2f1() then returns DBL_MAX) or
   is otherwise not usable, and the caller then uses numerical integration
   (GitHub issue #115).  Previously the Bayes factor was set to 1 when
   n - p <= alpha, and the Laplace approximation was used on overflow. */

double shrinkage_hyperg(double R2, int n, int p, double alpha)
{ double a, c, Eg, Egplus1, s;

  if (p == 1) return(1.0);
  /* saturated model: the posterior of g is its prior, with
     E[g/(1 + g)] = 2/alpha */
  if (p >= n) return(2.0/alpha);
  /* a perfect fit: use numerical integration with R2 = 1 - DBL_EPSILON */
  if (R2 > 1.0 - DBL_EPSILON) return(NA_REAL);
  a = ((double) n - 1.0 ) / 2.0;
  c = (double) p  - 1.0 + alpha;
  Eg = hyp2f1(a, 2.0, (c + 2.0)/2.0, R2);
  Egplus1 =  hyp2f1(a, 1.0, c/2.0, R2);
  if (!R_FINITE(Eg) || !R_FINITE(Egplus1) || Eg >= DBL_MAX ||
      Egplus1 >= DBL_MAX) return(NA_REAL);
  s = 2.0*(Eg/Egplus1)/c;
  if (!R_FINITE(s) || s <= 0.0 || s > 1.0) return(NA_REAL);
  return(s);
}


double logBF_hyperGprior(double R2, int n, int p, double alpha)
{ double a, c, hf1;

  if (p == 1 || p >= n) return(0.0);
  if (R2 > 1.0 - DBL_EPSILON) return(NA_REAL);
  a = ((double) n - 1.0)/2.0;
  c = ((double) p - 1.0  + alpha)/2.0;
  hf1 = hyp2f1(a, 1.0, c, R2);
  if (!R_FINITE(hf1) || hf1 <= 0.0 || hf1 >= DBL_MAX) return(NA_REAL);
  return(log(hf1) - log((double) p - 1.0 + alpha - 2.0) + log(alpha - 2.0));
}


double logBF_hyperGprior_laplace(double R2, int n, int p, double alpha)
 {
   /* R2 = usual coefficient of determination
      n = sample size
      p = number of rank of X (including intercept)
      alpha = prior hyperparameter
      n and p are adjusted by subtrating off one
      because of the flat prior on the intercept
   */

   double lognc, ghat, dn, dp, logmarg,sigmahat;

    dn = (double) n - 1.0;
    dp = (double) p - 1.0;
/*  Laplace approximation in terms of exp(tau) = g  */
/*  Agrees with Mathematica but not paper  */
  if (p == 1 || dn <= dp) logmarg = 0.0;
  else {
    ghat = (-4.+ alpha + dp + (2. - dn)*R2 -
	    sqrt(-8.*(-2. + alpha + dp)*(-1.0 + R2) + (-4. + alpha + dp + (2.-dn)* R2)*(-4. + alpha + dp + (2.-dn)* R2)))/(2.*(-2. + alpha + dp)*(-1. + R2));

    if (ghat <= 0.0)  { Rprintf("ERROR: In Laplace approximation to  logmarg,  ghat =  %f  R2 = %f p = %d  n = %d\n", ghat, R2, p,n);}


    /*  Substitute ghat (unconstrained) into sigma, simplify, then plug in ghat
	Seems to perform better */


    sigmahat =1.0/(-ghat*(dn - alpha - dp)/(2.*(1. + ghat)*(1.+ghat)) +
                    dn*(ghat*(1. - R2))/(2.*(1.+ghat*(1.-R2))*(1.+ghat*(1.-R2))));

    if (sigmahat <= 0 ) Rprintf("ERROR in LAPLACE APPROXIMATION to logmarg sigmhat = %f, ghat =  %f  R2 = %f p = %d  n = %d\n", sigmahat, ghat, R2, p,n);
    lognc = log(alpha/2.0 - 1.0);
    logmarg = lognc +
              .5*( log(2.0*M_PI)
                     - (dp + alpha)*log(1.0 + ghat)
	             -  dn*log(1.0-(ghat/(1.0 + ghat))*R2)
	             + log(sigmahat)) + log(ghat);
  }
  return(logmarg);
}


double shrinkage_laplace(double R2, int n, int p, double alpha)
 {
   /* R2 = usual R2
      n = sample size
      p = number of rank of X (including intercept)
      alpha = prior hyperparameter
   */

     double  ghat, dn, dp, lognum, logden, shrinkage,sigmahat, lognc;

   /* numerator Laplace approximation E[g/(1 + g) | Y, model] */

    dn = (double) (n - 1);
    dp = (double) (p - 1);
   if (p == 1) shrinkage = 1.0;
   else {
     if ( p >= n) shrinkage = 2.0/alpha;  // prior mean of g/(1 + g)
     else {
       lognc = log(alpha/2.0 - 1.0);
       ghat = (-6.+ alpha + dp + (4. - dn)*R2 -
	    sqrt(-16.*(-2. + alpha + dp)*(-1.0 + R2) + (-6. + alpha + dp + (4.-dn)* R2)*(-6. + alpha + dp + (4.-dn)* R2)))/(2.*(-2. + alpha + dp)*(-1. + R2));

       if (ghat <=0.0) { Rprintf("ERROR: In Laplace approximation to  E[g/(1 + g)] ghat = %f %f %d %d\n", ghat, R2, p,n );

       }
       sigmahat =2.0/(ghat*(-dn + 2.+ alpha + dp)/((1. + ghat)*(1.+ghat)) +
		  dn*(ghat*(1. - R2))/((1.+ghat*(1.-R2))*(1.+ghat*(1.-R2))));

       if (sigmahat <= 0 ) Rprintf("ERROR in LAPLACE APPROXIMATION to E[g/(1 + g)] sigmahat = %f %f %f %d %d\n", sigmahat, ghat, R2, p,n);

       lognum= .5*( log(2.0*M_PI) + 2.0*log(ghat)
		- (dp + alpha + 2.0 - dn)*log(1.0 + ghat)
		- dn*log(1.0 + ghat*(1. -R2))
		+ log(sigmahat))  +  lognc + log(ghat);
       logden = logBF_hyperGprior_laplace( R2,  n, p, alpha);
   // lognc is included here so that it cancels wth lognc for denominator
       shrinkage = exp(lognum - logden);
   //  Rprintf("%f %f %f  %f %f %f \n", ghat, sigmahat, normalpart,
   //  lognum, logden, shrinkage);
     }}
  return(shrinkage);
 }


double log_laplace_2F1(double a, double b, double c, double z)
 {

   double ghat,logint,sigmahat, D, A, B, C;

   // 2F1(a,b,c, Z)      =        Gamma(c)
   //                        --------------------- * integral
   //			     Gamma(b) Gamma(c - b)

   // integral = \int_0^\infty  g^{b -1} (1 + g)^{c - b - 1}(1 + (1 - z)g)^{-a}

   logint = 0.0;

   if (c >= b && b > 0) {
     logint = lgammafn(c) - lgammafn(b) - lgammafn(c - b);
   }

   if ( z == 1.0) {
     if (c > b + a)
     logint =  lgammafn(c) + lgammafn(c - a - b) - lgammafn(c - b)
       - lgammafn(c - a);
     else logint = log(0.0); // # nocov: hypergeometric2F1() returns Inf first
   }
   else{
/*  Laplace approximation in terms of exp(tau) = g  */
//
//  Integrate[g^(b-1) (1 + g)^(a - c) (1 + (1 - z) g)^(-a) dg
//  Integrate[e^tau b (1 + e^g)^(a - c) *( 1 + (1 -z)e^g)^(-a) dtau
//  Jacobian e^tau

   A = (b - c)*(1. - z);
   B = 2.*b - c + (a-b)*z;
   C = b;
   D = B*B - 4.*A*C;

   if (D < 0 )    Rprintf("ERROR: In Laplace approximation to 2F1");

  // root1 = (-B - sqrt(D))/(2.*A);
  // root2 = (-B + sqrt(D))/(2.*A);

 // ghat1 = (2.*b)/(c + b*(z - 2.0) - a*z + sqrt(c*c + 4*a*b*z -  2.0*(a + b)*c *z + (a -b )*(a-b)*z*z));
  ghat = (2.*b)/(c + b*(z - 2.0) - a*z + sqrt(c*c + 4*a*b*z -  2.0*(a + b)*c *z + (a -b )*(a-b)*z*z));

 //  ghat2 =  -(c +b*(-2. + z) - a*z + sqrt(c*c + 4*a*b*z -  2.0*(a + b)*c *z + (a -b )*(a-b)*z*z))/(2.*(b - c)*(z - 1.));

 // Rprintf("+root = %lf -root = %lf ghat1  = %lf hgat2 = %lf\n", root2, root1, ghat1, ghat2);
 //  ghat = ghat1;
   if ( ghat < 0) Rprintf("ERROR: In Laplace approximation to 2F1");

   sigmahat =1.0/((-a + c)*((ghat/(1 + ghat))*(1 - ghat/(1 + ghat))) +
		    a*((ghat*(1.-z))/(1.+ghat*(1.-z))*
		       (1. - (ghat*(1.-z))/(1.+ghat*(1.-z)))));

    if (sigmahat <= 0 ) Rprintf("ERROR in LAPLACE APPROXIMATION to in 2F1 sigmhat = %f, ghat =  %f  z = %f \n", sigmahat, ghat, z);
    logint = logint
                   + .5*( log(2.0*M_PI) +  log(sigmahat)) +
		      b*log(ghat) + (a - c)*log(1.0 + ghat)
                   -  a*log(1.0 + ghat*(1. - z));
   }
  return(logint);
 }


void logHyperGauss2F1(double *a, double  *b, double *c, double *z, double *integral){
  // version that can be called from R using .Call
  *integral = log_laplace_2F1(*a, *b, *c, *z);
}


double logBF_EB(double R2, int n, int p, double alpha)
 {
   double  ghat, dn, dp, logmarg;
    dn = (double) n -1.0;
    dp = (double) p -1.0;
    ghat =  (((dn-dp)/dp)*R2/(1.0 - R2)) - 1.0;
    if (ghat < 0.0) ghat = 0.0;
    logmarg = .5*( - dn*log(1.0-(ghat/(1.0 + ghat))*R2)
		   - dp*log(1.0 + ghat));
    if (p == 1 || p >= n) logmarg = 0.0;
    return(logmarg);
}

double CalculateRSquareFull(double *XtY, XtXmat *XtX, double *XtXwork, double *XtYwork,
							SEXP Rcoef_m, SEXP Rse_m, int p, int nobs, double yty, double SSY) {
	double RSquareFull;
	if (nobs <= p) {
		RSquareFull = 1.0;
	} else if (XtX->dense == NULL) {
		/* lazy X'X with n > p: not computed (only ZS-full uses it, and
		   bas.lm() refuses that) */
		RSquareFull = NA_REAL;
	} else {
		PROTECT(Rcoef_m = NEW_NUMERIC(p));
		PROTECT(Rse_m = NEW_NUMERIC(p));
		double *coefficients = REAL(Rcoef_m);
		double *se_m = REAL(Rse_m);
		memcpy(coefficients, XtY,  p*sizeof(double));
		memcpy(XtXwork, XtX->dense, (size_t) p * p *sizeof(double));
		memcpy(XtYwork, XtY,  p*sizeof(double));

		double mse_m = yty;
		cholreg(XtYwork, XtXwork, coefficients, se_m, &mse_m, p, nobs);

		RSquareFull =  1.0 - (mse_m * (double) ( nobs - p))/SSY;
		UNPROTECT(2);
	}
	return RSquareFull;
}
