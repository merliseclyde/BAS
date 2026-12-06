// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
/* Code for implementing GLM families in C   */

# include "bas.h"

static const double THRESH = 30.;
static const double MTHRESH = -30.;
static const double INVEPS = 1/DBL_EPSILON;

/**
 * Evaluate x/(1 - x). An inline function is used so that x is
 * evaluated once only.
 *
 * @param x input in the range (0, 1)
 *
 * @return x/(1 - x)
 */
static R_INLINE double x_d_omx(double x) {
    if (x < 0 || x > 1)
  // # nocov start    
	error("Value %lf out of range (0, 1)", x);
  // # nocov end  
    return x/(1 - x);
}

/**
 * Evaluate x/(1 + x). An inline function is used so that x is
 * evaluated once only. [but inlining is optional!]
 *
 * @param x input
 *
 * @return x/(1 + x)
 */
static R_INLINE double x_d_opx(double x) {return x/(1 + x);}


double poisson_loglik(double *Y, double*mu, double *wts, double devb, int n) {
  int i;
  double ll = 0.0;

  for (i = 0; i < n; i++) {
    ll += wts[i]*dpois(Y[i],mu[i],1);
  }
  return(ll);
}


void poisson_variance(double *mu, double *var, int n) {

  int i;

  for (i = 0; i<n; i++) {
    var[i] = mu[i];
  }
}


void poisson_log_info(double *y, double *mu, double *weights, double *var, int n) {

  int i;
//  CHECK IF USE OF WEIGHTS IS CORRECT
  for (i = 0; i<n; i++) {
    var[i] = weights[i]*mu[i];
  }
}


void log_link(double *rmu, double *rans, int n) {
    int i;

    for (i = 0; i < n; i++)
	rans[i] = log(rmu[i]);
}


void log_linkinv(double *reta, double *rans, int n) {

    int i;

    for (i = 0; i < n; i++) {
      rans[i] = fmax2(exp(reta[i]), DBL_EPSILON);
    }
}


void log_mu_eta(double *reta, double *rans, int n)
{
    int i;
    for (i = 0; i < n; i++) {
      rans[i] = fmax2(exp(reta[i]), DBL_EPSILON);
    }
}


void poisson_dev_resids(double *ry, double *rmu, double *rwt, double *rans, int n)
{
  int i;
  double mui, yi, wti;

  	for (i = 0; i < n; i++) {
	    mui = rmu[i];
	    yi = ry[i];
	    wti = rwt[i];
	    rans[i] = mui * wti;
	    if (yi > 0) {
	      rans[i] = wti*(yi*log(yi/mui) - (yi - mui));
	    }
	    rans[i] *= 2.0;
	}
}


void poisson_initialize(double *Y, double *mu,  double *weights, int n) {
  int i;
  for (i = 0; i < n; i++) {
    if (Y[i] < 0.0) error("negative values not allowed for Poisson");
    mu[i] =  Y[i] + 0.1;
  }
}


double poisson_dispersion(double *resid,  double *weights, int n, int rank) {
  return(1.0);
}


/* Gamma */

double gamma_loglik(double *Y, double*mu, double *wts, double devb, int n) {
  int i=0;
  double ll = 0.0;
  double disp= 0.0, ntemp = 0.0;
  
  
  for (i = 0; i < n; i++) {
    ntemp += wts[i];
  }
  
  disp = devb/ntemp;
  
  /* the third argument of dgamma in the R C API is the scale, which is
     mu * disp for a Gamma distribution with mean mu and dispersion disp,
     as in the aic function of R's Gamma() family (GitHub issue #113);
     previously the scale was 1/(mu * disp) */
  for (i = 0; i < n; i++) {
    ll += wts[i]*dgamma(Y[i], 1.0/disp, mu[i]*disp, 1);
  }
  return(ll);
}

/* Expected (Fisher) information for the linear predictor for the Gamma
   family with log link at unit dispersion,
     weights * mu.eta(eta)^2 / variance(mu) = weights,
   as mu.eta(eta) = mu and variance(mu) = mu^2.  The dispersion phi is
   integrated out (or estimated) when the marginal likelihood is computed
   (GitHub issue #106), so the information, the Wald statistic Q and the
   g-prior are all at unit dispersion, with the g-prior covariance
   g phi I^(-1).  Previously (GitHub issue #113) the information was divided
   by the plug-in estimate deviance / sum(weights) and the dispersion was
   then treated as known. */
void gamma_log_info(double *y, double *mu, double *weights, double *var, int n) {
  int i;

  for (i = 0; i < n; i++) {
    var[i] = weights[i];
  }
}

/* Gamma log-likelihood at dispersion phi, with shape w / phi and mean mu
   (prior weights w as in a(phi) = phi / w), for the empirical Bayes
   estimate of phi (GitHub issue #106) */
double gamma_loglik_phi(double *Y, double *mu, double *wts, double devb,
                        double phi, int n) {
  /* sum_i log dgamma(y_i, shape = w_i/phi, scale = mu_i phi/w_i)
     = -D/(2 phi) + sum_i h(w_i/phi) - sum_i log(y_i), written with the
     saddlepoint form and its correction R(phi), which is O(1) for equal
     weights */
  int i;
  double ll = -0.5 * devb / phi + gamma_phi_correction(phi, wts, n);

  for (i = 0; i < n; i++) {
    ll -= M_LN_SQRT_2PI + 0.5 * log(phi / wts[i]) + log(Y[i]);
  }
  return(ll);
}

/* R(phi) = sum_i r(w_i/phi), r(nu) = h(nu) + log(2 pi/nu)/2,
   h(nu) = nu log(nu) - nu - log Gamma(nu): the exact Gamma log-likelihood
   in phi minus its saddlepoint form (see dispersion.c); about
   -sum_i phi/(12 w_i).  Also its first and second derivatives with respect
   to t = log(phi), dR/dt = -sum nu r'(nu) and
   d2R/dt2 = sum [nu r'(nu) + nu^2 r''(nu)], with
   r'(nu) = log(nu) - digamma(nu) - 1/(2 nu) and
   r''(nu) = 1/nu - trigamma(nu) + 1/(2 nu^2). */
static void gamma_phi_corr1(double nu, double *r, double *r1, double *r2) {
  double d1;

  *r += nu * log(nu) - nu - lgammafn(nu) + M_LN_SQRT_2PI - 0.5 * log(nu);
  if (r1 != NULL) {
    d1 = nu * (log(nu) - digamma(nu) - 0.5 / nu);
    *r1 -= d1;
    *r2 += d1 + nu * nu * (1.0 / nu - trigamma(nu) + 0.5 / (nu * nu));
  }
}

void gamma_phi_correction_t(double t, double *wts, int n, double *R,
                            double *R1, double *R2) {
  int i;
  double phi = exp(t), r = 0.0, r1 = 0.0, r2 = 0.0;

  for (i = 1; i < n; i++) {
    if (wts[i] != wts[0]) break;
  }
  if (i == n) {
    gamma_phi_corr1(wts[0] / phi, &r, (R1 != NULL) ? &r1 : NULL, &r2);
    r *= n; r1 *= n; r2 *= n;
  } else {
    for (i = 0; i < n; i++) {
      gamma_phi_corr1(wts[i] / phi, &r, (R1 != NULL) ? &r1 : NULL, &r2);
    }
  }
  *R = r;
  if (R1 != NULL) {
    *R1 = r1;
    *R2 = r2;
  }
}

double gamma_phi_correction(double phi, double *wts, int n) {
  double R;
  gamma_phi_correction_t(log(phi), wts, n, &R, NULL, NULL);
  return R;
}

/* sum_i -0.5 log(2 pi V(y_i) / w_i), V(y) = y^2 */
double gamma_eql_logconst(double *Y, double *wts, int n) {
  int i;
  double val = 0.0;

  for (i = 0; i < n; i++) {
    val -= M_LN_SQRT_2PI + log(Y[i]) - 0.5 * log(wts[i]);
  }
  return(val);
}

void gamma_variance(double *mu, double *var, int n) {
  
  int i=0;
  
  for (i = 0; i<n; i++) {
    var[i] = pow (mu[i],2.0);
  }
}


void gamma_dev_resids(double *ry, double *rmu, double *rwt, double *rans, int n)
{
  int i=0;
  double mui=1.0, yi=0.0, wti=0.0;
  
  for (i = 0; i < n; i++) {
    mui = rmu[i];
    yi = ry[i];
    wti = rwt[i];
    rans[i] = 2.0 *  wti * (yi - mui)/mui;
    if (yi > 0) {
      rans[i] += -2.0 * wti * log(yi/mui) ;
    }
  }
}


void gamma_initialize(double *Y, double *mu,  double *weights, int n) {
  int i;
  for (i = 0; i < n; i++) {
    if (Y[i] < 0.0) error("negative values not allowed for Gamma");
    mu[i] =  Y[i];
  }
}


/* Binomial */

double binomial_loglik(double *Y, double*mu, double *wts, double devb, int n) {
  int i;
  double ll = 0.0;

  for (i = 0; i < n; i++) {
//    ll += wts[i]*dbinom(Y[i],1.0,mu[i],1);
     ll += wts[i]*(Y[i]*log(x_d_omx(mu[i])) + log(1.0 - mu[i]));
  }
  return(ll);
}


void logit_variance(double *mu, double *var, int n) {

  int i;

  for (i = 0; i<n; i++) {
    var[i] = mu[i]*(1.0 - mu[i]);
  }
}


void logit_info(double *y, double *mu, double *weights, double *var, int n) {

  int i;

  for (i = 0; i<n; i++) {
    var[i] = mu[i]*(1.0 - mu[i])*weights[i];
  }
}

/*  not used right now
 
void logit_precision(double *mu, double *prec, int n) {

  int i;

  for (i = 0; i<n; i++) {
    prec[i] = 1/(mu[i]*(1.0 - mu[i]));
  }
}
*/

void logit_link(double *rmu, double *rans, int n)
{
    int i;

    for (i = 0; i < n; i++)
	rans[i] = log(x_d_omx(rmu[i]));
}


void logit_linkinv(double *reta, double *rans, int n) {

    int i;

    for (i = 0; i < n; i++) {
	double etai = reta[i], tmp;
	tmp = (etai < MTHRESH) ? DBL_EPSILON :
	    ((etai > THRESH) ? INVEPS : exp(etai));
	rans[i] = x_d_opx(tmp);
    }
}


void logit_mu_eta(double *reta, double *rans, int n)
{
    int i;
    for (i = 0; i < n; i++) {
		double etai = reta[i];
		double opexp = 1 + exp(etai);

		rans[i] = (etai > THRESH || etai < MTHRESH) ? DBL_EPSILON :
			exp(etai)/(opexp * opexp);
    }
}

static R_INLINE
double y_log_y(double y, double mu)
{
    return (y) ? (y * log(y/mu)) : 0;
}


void binomial_dev_resids(double *ry, double *rmu, double *rwt, double *rans, int n)
{
  int i;
  double mui, yi;
  	for (i = 0; i < n; i++) {
	    mui = rmu[i];
	    yi = ry[i];
	    rans[i] = 2 * rwt[i] *
		(y_log_y(yi, mui) + y_log_y(1 - yi, 1 - mui));
	}
}


double binomial_dispersion(double *resid,  double *weights, int n, int rank) {
  return(1.0);
}


void binomial_initialize(double *Y, double *mu,  double *weights, int n) {
  int i;
  for (i = 0; i < n; i++) {
    if (weights[i] == 0) Y[i] = 0.0;
    mu[i] = (weights[i] * Y[i] + 0.5)/(weights[i] + 1.0) ;
  }
}


/* Negative binomial with variance mu + mu^2/theta (NB2, as in
   MASS::negative.binomial(theta) and MASS::glm.nb), log link (GitHub issue
   #15).  For fixed theta it is a GLM with dispersion 1.  theta is held in
   a file-level variable that glm_FitModel() sets (negbin_set_theta())
   before each fit, as the family functions take only mu; when theta is
   estimated it changes from one IRLS fit to the next. */
static double negbin_theta = 1.0;

void negbin_set_theta(double theta) {
  negbin_theta = theta;
}

double negbin_get_theta(void) {
  return negbin_theta;
}

void negbin_variance(double *mu, double *var, int n) {
  int i;
  for (i = 0; i < n; i++) var[i] = mu[i] + mu[i] * mu[i] / negbin_theta;
}

/* 2 w [y log(y/mu) - (y + theta) log((y + theta)/(mu + theta))] */
void negbin_dev_resids(double *ry, double *rmu, double *rwt, double *rans, int n) {
  int i;
  double th = negbin_theta, y, mu;

  for (i = 0; i < n; i++) {
    y = ry[i];
    mu = rmu[i];
    rans[i] = -(y + th) * log((y + th) / (mu + th));
    if (y > 0) rans[i] += y * log(y / mu);
    rans[i] *= 2.0 * rwt[i];
  }
}

/* as the aic function of MASS::negative.binomial: prior weights multiply
   the log density */
double negbin_loglik(double *Y, double *mu, double *wts, double devb, int n) {
  int i;
  double ll = 0.0;

  for (i = 0; i < n; i++) {
    ll += wts[i] * dnbinom_mu(Y[i], negbin_theta, mu[i], 1);
  }
  return(ll);
}

/* mu = y + (y == 0)/6, as MASS::negative.binomial */
void negbin_initialize(double *Y, double *mu, double *weights, int n) {
  int i;
  for (i = 0; i < n; i++) {
    if (Y[i] < 0.0) error("negative values not allowed for the negative binomial");
    mu[i] = Y[i] + ((Y[i] == 0.0) ? 1.0 / 6.0 : 0.0);
  }
}

/* expected information for the log link: w mu^2 / V(mu) = w mu theta/(mu + theta) */
void negbin_log_info(double *y, double *mu, double *weights, double *var, int n) {
  int i;
  for (i = 0; i < n; i++) {
    var[i] = weights[i] * mu[i] * negbin_theta / (mu[i] + negbin_theta);
  }
}

/* quasi-Poisson (log link; GitHub issue #15).  The extended
   quasi-likelihood of Nelder and Pregibon (1987),
     -sum_i log(2 pi phi V(y_i) / w_i)/2 - D/(2 phi),
   with V(y) = y + 1/6 in the constant so that it is finite for y = 0 (the
   constant is the same for every model and cancels in Bayes factors), is
   the likelihood; it is also the extended quasi-likelihood of the negative
   binomial model with variance phi mu (NB1). */
double quasipoisson_eql_logconst(double *Y, double *wts, int n) {
  int i;
  double val = 0.0;
  for (i = 0; i < n; i++) {
    val -= M_LN_SQRT_2PI + 0.5 * log((Y[i] + 1.0 / 6.0) / wts[i]);
  }
  return(val);
}

double quasipoisson_loglik_phi(double *Y, double *mu, double *wts, double devb,
                               double phi, int n) {
  return(quasipoisson_eql_logconst(Y, wts, n) - 0.5 * n * log(phi) -
         0.5 * devb / phi);
}

/* at the plug-in dispersion deviance / sum(weights), for the AIC, BIC and
   test-based priors, as for the Gamma family */
double quasipoisson_loglik(double *Y, double *mu, double *wts, double devb, int n) {
  int i;
  double sumw = 0.0;
  for (i = 0; i < n; i++) sumw += wts[i];
  return(quasipoisson_loglik_phi(Y, mu, wts, devb, devb / sumw, n));
}

/* Gaussian (identity link).  The Gaussian family is fit with the GLM
   code only to check the results for families with an unknown dispersion
   against bas.lm(), for which they are exact (GitHub issue #106). */

void gaussian_variance(double *mu, double *var, int n) {
  int i;
  for (i = 0; i < n; i++) var[i] = 1.0;
}

void identity_link(double *rmu, double *rans, int n) {
  int i;
  for (i = 0; i < n; i++) rans[i] = rmu[i];
}

void identity_mu_eta(double *reta, double *rans, int n) {
  int i;
  for (i = 0; i < n; i++) rans[i] = 1.0;
}

void gaussian_dev_resids(double *ry, double *rmu, double *rwt, double *rans, int n) {
  int i;
  for (i = 0; i < n; i++) rans[i] = rwt[i] * (ry[i] - rmu[i]) * (ry[i] - rmu[i]);
}

void gaussian_initialize(double *Y, double *mu, double *weights, int n) {
  int i;
  for (i = 0; i < n; i++) mu[i] = Y[i];
}

void gaussian_info(double *y, double *mu, double *weights, double *var, int n) {
  int i;
  for (i = 0; i < n; i++) var[i] = weights[i];
}

double gaussian_loglik_phi(double *Y, double *mu, double *wts, double devb,
                           double phi, int n) {
  int i;
  double ll = 0.0;
  for (i = 0; i < n; i++) ll += dnorm(Y[i], mu[i], sqrt(phi / wts[i]), 1);
  return(ll);
}

/* log-likelihood at the plug-in dispersion deviance / sum(weights), as for
   the Gamma family; used by the AIC, BIC and test-based Bayes factor
   priors */
double gaussian_loglik(double *Y, double *mu, double *wts, double devb, int n) {
  int i;
  double sumw = 0.0;
  for (i = 0; i < n; i++) sumw += wts[i];
  return(gaussian_loglik_phi(Y, mu, wts, devb, devb / sumw, n));
}

/* sum_i -0.5 log(2 pi / w_i): the saddlepoint form is exact */
double gaussian_eql_logconst(double *Y, double *wts, int n) {
  int i;
  double val = 0.0;
  for (i = 0; i < n; i++) val -= M_LN_SQRT_2PI - 0.5 * log(wts[i]);
  return(val);
}


double Gaussian_dispersion(double *resid,  double *weights, int n, int rank) {
  double dispersion = 0.0;
  int i, nwt=0;

  for (i = 0; i<n; i++) {
    if (weights[i] > 0) nwt += 1;
    dispersion += weights[i]*resid[i]*resid[i];
  }
  
   return(dispersion/(double) (nwt - rank));
}


/* generic functions */


double deviance(double *res, int n) {
  int i;
  double   dev = 0;

  for (i=0; i<n; i++) {
    dev += res[i];
  }
  return dev;
}


double quadform (double *bwork, double *R,  int p) {

  double Q = 0.0;
  int inc = 1;
//  char uplo[] = "U", trans[]="T", diag[]="N";
  //  F77_NAME(dcopy)(&p, &b[0], &inc,  &bwork[0], &inc);
  F77_NAME(dtrsv)("U", "T", "N", &p, &R[0], &p, &bwork[0], &inc FCONE FCONE FCONE);
  Q = F77_NAME(dnrm2)(&p, &bwork[0], &inc);
  Q *=Q;
  return(Q);
}


void chol2se(double *qr, double *se, double *R, double *covwork, int p, int n) {

  int i, j, l;

  for (j=0, l=0; j < p; j++) {

    for (i = 0; i <p; i++, l++) {
      R[l] = 0;
      if (i < (j+1))   R[j*p+i] = qr[j*n + i];
    }
  }

  Lapack_chol2inv(R, p, covwork);

for (j=0; j < p; j++) {
  se[j] = covwork[j*p + j];
}

 return;
}


void QR2cov(double *qr,  double *R, double *covwork, int p,  int n) {

  int i, j, l;

  for (j=0, l=0; j < p; j++) {

    for (i = 0; i <p; i++, l++) {
      R[l] = 0;
      if (i < (j+1))   R[j*p+i] = qr[j*n + i];
    }
  }

  Lapack_chol2inv(R, p, covwork);
  return;
}



void  Lapack_chol2inv(double *A, int sz, double *ans)
{
  int  i, j;
  //	F77_NAME(dcopy)(&sz, &A[0], &inc,  &ans[0], &inc);
	for (j = 0; j < sz; j++) {
	    for (i = 0; i <= j; i++)
		ans[i + j * sz] = A[i + j * sz];
	}

	F77_CALL(dpotri)("U", &sz, &ans[0], &sz, &i FCONE);
	if (i != 0) {
	    if (i > 0)  // # nocov start
		error("element (%d, %d) is zero, so the inverse cannot be computed",
		      i, i);
	    error("argument %d of Lapack routine %s had invalid value",
		  -i, "dpotri");  // # nocov end
	}

	for (j = 0; j < sz; j++) {
	    for (i = j+1; i < sz; i++)
		ans[i + j * sz] = ans[j + i * sz];
	}
}






/* Overdispersion is controlled by the "bas.dispersion" component of the family object,
   set by bas.glm() and the families Gamma_EB() etc., is "FB" (integrate
   it out) or "EB" (GitHub issues #15 and #106).  Returns 1 for "FB" and 2
   for "EB"; 'dflt' if it is missing. */
static int dispersion_method_dflt(SEXP family, int dflt) {
  SEXP method = getListElement(family, "bas.dispersion");

  if (method == R_NilValue || !isString(method)) return dflt;
  if (strcmp(CHAR(STRING_ELT(method, 0)), "EB") == 0) return 2;
  return 1;
}

static int dispersion_method(SEXP family) {
  return dispersion_method_dflt(family, 1);
}

struct glmfamilystruc * make_glmfamily_structure(SEXP family) {

  glmstptr *glmfamily;

  //  Rprintf("Make family\n");

  glmfamily = (struct glmfamilystruc *) R_alloc(1, sizeof(struct glmfamilystruc));
  glmfamily->family = CHAR(STRING_ELT(getListElement(family, "family"),0));
	//	Rprintf("family %s\n", glmfamily->family);

	glmfamily->link = CHAR(STRING_ELT(getListElement(family, "link"),0));
	//	Rprintf("link %s\n", glmfamily->link);

	glmfamily->dispersion_method = 0;
	glmfamily->theta = NA_REAL;
	glmfamily->estimate_theta = 0;
	glmfamily->phi_correction = NULL;
	glmfamily->phi_correction_t = NULL;
	glmfamily->loglik_phi = NULL;
	glmfamily->eql_logconst = NULL;

	if  (strcmp(glmfamily->family, "binomial") == 0) {
		glmfamily->dev_resids = binomial_dev_resids;
		glmfamily->dispersion = binomial_dispersion;
		glmfamily->initialize = binomial_initialize;
		glmfamily->loglik = binomial_loglik;
		if (strcmp(glmfamily->link, "logit") != 0) {
		  warning("no other links implemented yet, using logit\n"); // # nocov: bas.glm() and bayesglm.fit() check the link
		}

		glmfamily->linkfun = logit_link;
		glmfamily->mu_eta = logit_mu_eta;
		glmfamily->variance = logit_variance;
		glmfamily->linkinv =  logit_linkinv;
		glmfamily->info_matrix =  logit_info;
	}
	else if  (strcmp(glmfamily->family, "poisson") == 0) {
	  glmfamily->dev_resids = poisson_dev_resids;
	  glmfamily->dispersion = poisson_dispersion;
	  glmfamily->initialize = poisson_initialize;
	  glmfamily->variance = poisson_variance;
	  glmfamily->loglik =  poisson_loglik;
	  if (strcmp(glmfamily->link, "log") != 0) {
	    warning("no other links implemented yet, using log\n"); // # nocov: bas.glm() and bayesglm.fit() check the link
	  }
	  glmfamily->linkfun = log_link;
	  glmfamily->mu_eta = log_mu_eta;
	  glmfamily->linkinv =  log_linkinv;
	  glmfamily->info_matrix =  poisson_log_info;
	}
	else if  (strcmp(glmfamily->family, "negbin") == 0) {
	  SEXP Rtheta = getListElement(family, "theta");
	  glmfamily->dev_resids = negbin_dev_resids;
	  glmfamily->dispersion = poisson_dispersion;
	  glmfamily->initialize = negbin_initialize;
	  glmfamily->variance = negbin_variance;
	  glmfamily->loglik =  negbin_loglik;
	  if (strcmp(glmfamily->link, "log") != 0) {
	    warning("no other links implemented yet, using log\n"); // # nocov: bas.glm() checks the link
	  }
	  glmfamily->linkfun = log_link;
	  glmfamily->mu_eta = log_mu_eta;
	  glmfamily->linkinv =  log_linkinv;
	  glmfamily->info_matrix =  negbin_log_info;
	  /* theta: fixed if given, otherwise estimated for each model */
	  glmfamily->theta = (Rtheta == R_NilValue || !isReal(Rtheta) ||
	                      !R_FINITE(REAL(Rtheta)[0])) ? NA_REAL : REAL(Rtheta)[0];
	  /* 0: fixed, 1: EB (the default), 2: integrated over (FB) */
	  glmfamily->estimate_theta = ISNA(glmfamily->theta) ?
	    (dispersion_method_dflt(family, 2) == 2 ? 1 : 2) : 0;
	  if (!glmfamily->estimate_theta) negbin_set_theta(glmfamily->theta);
	}
	else if  (strcmp(glmfamily->family, "quasipoisson") == 0) {
	  /* the Poisson fit, with an unknown dispersion: the extended
	     quasi-likelihood is the likelihood (GitHub issue #15) */
	  glmfamily->dev_resids = poisson_dev_resids;
	  glmfamily->dispersion = Gaussian_dispersion;
	  glmfamily->initialize = poisson_initialize;
	  glmfamily->variance = poisson_variance;
	  glmfamily->loglik =  quasipoisson_loglik;
	  if (strcmp(glmfamily->link, "log") != 0) {
	    warning("no other links implemented yet, using log\n"); // # nocov: bas.glm() checks the link
	  }
	  glmfamily->linkfun = log_link;
	  glmfamily->mu_eta = log_mu_eta;
	  glmfamily->linkinv =  log_linkinv;
	  glmfamily->info_matrix =  poisson_log_info;
	  glmfamily->loglik_phi = quasipoisson_loglik_phi;
	  glmfamily->eql_logconst = quasipoisson_eql_logconst;
	  glmfamily->dispersion_method = dispersion_method(family);
	}
	else if  (strcmp(glmfamily->family, "Gamma") == 0) {
	  glmfamily->dev_resids = gamma_dev_resids;
	  glmfamily->dispersion = Gaussian_dispersion;
	  glmfamily->initialize = gamma_initialize;
	  glmfamily->variance = gamma_variance;
	  glmfamily->loglik =  gamma_loglik;
	  if (strcmp(glmfamily->link, "log") != 0) {
	    warning("no other links implemented yet, using log\n"); // # nocov: bas.glm() and bayesglm.fit() check the link
	  }
	  glmfamily->linkfun = log_link;
	  glmfamily->mu_eta = log_mu_eta;
	  glmfamily->linkinv =  log_linkinv;
	  glmfamily->info_matrix =  gamma_log_info;
	  glmfamily->loglik_phi = gamma_loglik_phi;
	  glmfamily->eql_logconst = gamma_eql_logconst;
	  glmfamily->dispersion_method = dispersion_method(family);
	  glmfamily->phi_correction = gamma_phi_correction;
	  glmfamily->phi_correction_t = gamma_phi_correction_t;
	}
	else if  (strcmp(glmfamily->family, "gaussian") == 0) {
	  glmfamily->dev_resids = gaussian_dev_resids;
	  glmfamily->dispersion = Gaussian_dispersion;
	  glmfamily->initialize = gaussian_initialize;
	  glmfamily->variance = gaussian_variance;
	  glmfamily->loglik =  gaussian_loglik;
	  if (strcmp(glmfamily->link, "identity") != 0) {
	    warning("no other links implemented yet, using identity\n"); // # nocov: bas.glm() checks the link
	  }
	  glmfamily->linkfun = identity_link;
	  glmfamily->mu_eta = identity_mu_eta;
	  glmfamily->linkinv =  identity_link;
	  glmfamily->info_matrix =  gaussian_info;
	  glmfamily->loglik_phi = gaussian_loglik_phi;
	  glmfamily->eql_logconst = gaussian_eql_logconst;
	  glmfamily->dispersion_method = dispersion_method(family);
	}

	else {
	  error("only 'binomial() and 'poisson() and 'gamma() families supported now\n"); // # nocov
	  //	  stop(1);
	}
	return(glmfamily);
}
