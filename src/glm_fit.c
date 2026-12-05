// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"


/* Functions for getting MLEs and Bayes Estimates for each model */

static SEXP glm_FitModel_once(SEXP RX, SEXP RY, SEXP Rmodel_m,  //input data
                  SEXP Roffset, SEXP Rweights, glmstptr * glmfamily, SEXP Rcontrol,
                  SEXP Rlaplace,  betapriorptr * betapriorfamily) { //parameters
  
  int nprotected = 0;
  int *model_m = INTEGER(Rmodel_m);
  int pmodel = LENGTH(Rmodel_m);
  //subset the data and call the model fitting function
  int n = INTEGER(getAttrib(RX,R_DimSymbol))[0];
  double *X = REAL(RX);
  
  
  SEXP RXmodel=PROTECT(allocMatrix(REALSXP, n , pmodel)); nprotected++;
  double *Xwork = REAL(RXmodel);
  for (int j=0; j < pmodel; j++) { //subsetting matrix
    int model_m_j = model_m[j];
    memcpy(Xwork + j * n, X + model_m_j*n, sizeof(double)*n);
  }
 
  SEXP glm_MLEs = PROTECT(glm_bas(RXmodel, RY, glmfamily, Roffset, Rweights, Rcontrol));
  nprotected++;
  
  SEXP RXmodel_noIntercept=PROTECT(allocMatrix(REALSXP, n , pmodel-1)); nprotected++;
  
  if (pmodel > 1) {
    double *Xwork_noIntercept = REAL(RXmodel_noIntercept);
    memcpy(Xwork_noIntercept, Xwork + n, sizeof(double)*n*(pmodel-1));
  }
  
  //extract mu and coef and evaluate the function
  SEXP Rmu = PROTECT(duplicate(getListElement(glm_MLEs, "mu"))); nprotected++;
  SEXP Rdeviance = PROTECT(duplicate(getListElement(glm_MLEs, "deviance"))); nprotected++;
  SEXP Rcoef = PROTECT(duplicate(getListElement(glm_MLEs, "coefficients")));nprotected++;
  
  SEXP Rlpy = PROTECT(gglm_lpy(RXmodel_noIntercept, RY, Rcoef, Rmu, Rdeviance, Rweights,
                               glmfamily, betapriorfamily,  Rlaplace));
  nprotected++;
  
  SEXP ANS = PROTECT(allocVector(VECSXP, 2)); nprotected++;
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 2)); nprotected++;
  
  SET_VECTOR_ELT(ANS, 0, glm_MLEs);
  SET_VECTOR_ELT(ANS, 1, Rlpy);
  SET_STRING_ELT(ANS_names, 0, mkChar("fit"));
  SET_STRING_ELT(ANS_names, 1, mkChar("lpy"));
  
  setAttrib(ANS, R_NamesSymbol, ANS_names);
  
  UNPROTECT(nprotected);
  return(ANS);
}

/* Negative binomial (NB2) with theta estimated for each model (GitHub issue
   #15): theta maximizes the marginal likelihood of the model (with g
   integrated out), an empirical Bayes estimate as for the dispersion of the
   Gamma family; for the AIC and BIC priors this is the maximum likelihood
   estimate.  Each evaluation refits the model by IRLS at theta. */
typedef struct theta_info {
  SEXP RX, RY, Rmodel_m, Roffset, Rweights, Rcontrol, Rlaplace;
  glmstptr *glmfamily;
  betapriorptr *betapriorfamily;
} theta_info;

/* log of the half-Cauchy(0, 1) prior density of 1/theta, as a density
   of t = log(theta): 2 exp(-t) / (pi (1 + exp(-2 t))) */
static double log_prior_logtheta(double t)
{
  return M_LN2 - log(M_PI) - t - log1p(exp(-2.0 * t));
}

/* fit at theta = exp(logtheta); returns the log marginal likelihood (plus
   the log prior of log(theta) for the fully Bayes version) and the
   shrinkage */
static double theta_lpy(double logtheta, theta_info *e, double *shrinkage)
{
  double lpY;

  negbin_set_theta(exp(logtheta));
  SEXP fit = PROTECT(glm_FitModel_once(e->RX, e->RY, e->Rmodel_m, e->Roffset,
                                       e->Rweights, e->glmfamily, e->Rcontrol,
                                       e->Rlaplace, e->betapriorfamily));
  lpY = REAL(getListElement(getListElement(fit, "lpy"), "lpY"))[0];
  if (shrinkage != NULL) {
    *shrinkage = REAL(getListElement(getListElement(fit, "lpy"), "shrinkage"))[0];
  }
  UNPROTECT(1);
  if (e->glmfamily->estimate_theta == 2) lpY += log_prior_logtheta(logtheta);
  return lpY;
}

static double theta_neglpy(double logtheta, void *ex)
{
  double lpY = theta_lpy(logtheta, (theta_info *) ex, NULL);
  return R_FINITE(lpY) ? -lpY : DBL_MAX;
}

/* Fully Bayes: integrate over t = log(theta) with the half-Cauchy(0, 1)
   prior on 1/theta, by Gauss-Hermite quadrature centred at the posterior
   mode t0 of t and scaled by the curvature there (from a central
   difference), as for the Gamma dispersion in dispersion.c.  Returns the
   log marginal likelihood and the posterior mean of the shrinkage. */
static double theta_integrate(theta_info *e, double t0, double f0,
                              double *shrinkage)
{
  double h = 0.05, fp, fm, d2, sd, z[GH_NODES], wt[GH_NODES], tj, fj, sj,
    I0 = 0.0, I1 = 0.0;
  int j;

  fp = theta_lpy(t0 + h, e, NULL);
  fm = theta_lpy(t0 - h, e, NULL);
  d2 = (fp - 2.0 * f0 + fm) / (h * h);
  /* a flat or non-concave posterior at the mode: use a wide rule */
  sd = (R_FINITE(d2) && d2 < 0.0) ? sqrt(-1.0 / d2) : 1.0;
  if (!hermite_rule(z, wt)) {
    error("eigen decomposition for the Gauss-Hermite rule failed"); // # nocov
  }
  for (j = 0; j < GH_NODES; j++) {
    tj = t0 + M_SQRT2 * sd * z[j];
    fj = theta_lpy(tj, e, &sj);
    fj = wt[j] * exp(z[j] * z[j] + fj - f0);
    if (!R_FINITE(fj)) fj = 0.0;   // # nocov
    I0 += fj;
    I1 += fj * sj;
  }
  *shrinkage = I1 / I0;
  return log(M_SQRT2 * sd * I0) + f0;
}

SEXP glm_FitModel(SEXP RX, SEXP RY, SEXP Rmodel_m,  //input data
                  SEXP Roffset, SEXP Rweights, glmstptr * glmfamily, SEXP Rcontrol,
                  SEXP Rlaplace,  betapriorptr * betapriorfamily) { //parameters
  double t0 = 0.0, lpY = 0.0, shrinkage = 0.0;
  theta_info e = {RX, RY, Rmodel_m, Roffset, Rweights, Rcontrol, Rlaplace,
                  glmfamily, betapriorfamily};

  if (glmfamily->estimate_theta) {
    /* the mode, for theta between 1e-3 and 1e6; at the upper limit the model
       is essentially Poisson */
    t0 = fmin_brent(log(1e-3), log(1e6), theta_neglpy, &e, 1e-6);
    if (glmfamily->estimate_theta == 2) {
      lpY = theta_integrate(&e, t0, theta_lpy(t0, &e, NULL), &shrinkage);
    }
    negbin_set_theta(exp(t0));
  }
  SEXP ANS = PROTECT(glm_FitModel_once(RX, RY, Rmodel_m, Roffset, Rweights,
                                       glmfamily, Rcontrol, Rlaplace,
                                       betapriorfamily));
  if (strcmp(glmfamily->family, "negbin") == 0) {
    SEXP lpy = getListElement(ANS, "lpy");
    /* report theta (the posterior mode for the fully Bayes version) in
       place of the dispersion */
    REAL(getListElement(lpy, "dispersion"))[0] = negbin_get_theta();
    if (glmfamily->estimate_theta == 2) {
      REAL(getListElement(lpy, "lpY"))[0] = lpY;
      REAL(getListElement(lpy, "shrinkage"))[0] = shrinkage;
    }
  }
  UNPROTECT(1);
  return(ANS);
}


SEXP gglm_lpy(SEXP RX, SEXP RY, SEXP Rcoef, SEXP Rmu, SEXP Rdeviance, SEXP Rwts, 
              glmstptr * glmfamily, betapriorptr * betapriorfamily, SEXP  Rlaplace) {
  int *xdims = INTEGER(getAttrib(RX,R_DimSymbol));
  int n=xdims[0], p = xdims[1];
  int nProtected = 0;
  
  SEXP ANS = PROTECT(allocVector(VECSXP, 6)); ++nProtected;
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 6)); ++nProtected;
  SEXP Rdisp = PROTECT(allocVector(REALSXP, 1)); ++nProtected;
  double disp = NA_REAL;
  
  //input, read only
  double *X=REAL(RX), *Y=REAL(RY), *coef=REAL(Rcoef), *mu=REAL(Rmu), *devb=REAL(Rdeviance), *weights=REAL(Rwts);
  int laplace = INTEGER(Rlaplace)[0];
  
  //working variables (do we really need to make them R variables?)
  SEXP RXc = PROTECT(allocVector(REALSXP,n*p)); ++nProtected;
  SEXP RIeta =  PROTECT(allocVector(REALSXP,n)); ++nProtected;
  SEXP RXIeta=PROTECT(allocVector(REALSXP,p)); ++nProtected;
  SEXP RXcBeta =  PROTECT(allocVector(REALSXP,n)); ++nProtected;
  double *Xc=REAL(RXc), *Ieta = REAL(RIeta), *XcBeta = REAL(RXcBeta), *XIeta = REAL(RXIeta);
  
  //output
  SEXP Rintercept=PROTECT(allocVector(REALSXP,1)); ++nProtected;
  double intercept=NA_REAL;
  
  SEXP RlpY=PROTECT(allocVector(REALSXP,1)); ++nProtected;
  double lpY = NA_REAL;
  
  SEXP RQ=PROTECT(allocVector(REALSXP,1)); ++nProtected;
  double Q = NA_REAL;
  
  SEXP Rshrinkage=PROTECT(allocVector(REALSXP,1)); ++nProtected;
  double shrinkage_m = 1.0;
  
  double loglik_mle = 0.0, temp;
  double sum_Ieta = 0.0, logdet_Iintercept;
  int i, j, l, base;
  
  loglik_mle = glmfamily->loglik(Y, mu, weights, devb[0], n);
  glmfamily->info_matrix(Y, mu, weights, Ieta, n);
  
  for (i = 0; i < n; i++) {
    sum_Ieta += Ieta[i];
  }
  
  logdet_Iintercept = log(sum_Ieta);
  
  
  for (i = 0; i < p; i++) {
    temp = 0.0;
    base = i * n;
    for (j = 0; j < n; j++) {
      temp += X[base + j] * Ieta[j];
    }
    XIeta[i] = temp / sum_Ieta;   // Xbar in i.p. space
  }
  
  //Xc <- X - rep(1,n) %*% t((t(X) %*% Ieta)) / sum.Ieta;
  for (i =0, l =0; i < p; i++) {
    temp = XIeta[i];
    for (j = 0; j < n; j++,l++) {
      Xc[l] = X[l] - temp;
    }
  }
  
  //Q <- sum((Xc %*% beta)^2 * Ieta);
  for (j = 0; j < n; j++) { //double check if this is already zero by default
    XcBeta[j] = 0.0;
  }
  
  for (i = 0, l=0; i < p; i++) {
    double beta = coef[i+1];
    for (int j = 0; j < n; j++,l++) {
      XcBeta[j] += Xc[l] * beta;
    }
  }
  
  Q = 0.0;
  for (j = 0; j < n; j++) {
    Q += XcBeta[j] * XcBeta[j] * Ieta[j];
  }
  
  
  /* families with an unknown dispersion (GitHub issue #106): integrate it
     out or estimate it; the dispersion returned is its posterior scale or
     EB estimate, or NA for the AIC, BIC and test-based priors, which do
     not integrate over the dispersion (dispersion_glm_logmarg()).  The
     standard errors of the MLEs use the moment estimate, as in
     summary.glm() and bas.lm(). */
  lpY = dispersion_glm_logmarg(betapriorfamily, glmfamily, Y, mu, weights, n,
                               p, devb[0], Q, logdet_Iintercept,
                               &shrinkage_m, &disp);
  if (ISNAN(lpY)) {
    lpY = betapriorfamily->logmarglik_fun(betapriorfamily->hyperparams, p, Q,
                                          loglik_mle, logdet_Iintercept, laplace);
    shrinkage_m = betapriorfamily->shrinkage_fun(betapriorfamily->hyperparams, p, Q, laplace);
  }
  
  intercept = coef[0];
  for (i = 0; i < p; i++) {
    intercept += XIeta[i]*coef[i+1]*(1.0 - shrinkage_m);
  }
  REAL(Rintercept)[0] = intercept;
  REAL(RlpY)[0] = lpY;
  REAL(RQ)[0] = Q;
  REAL(Rshrinkage)[0] = shrinkage_m;
  
  
  SET_VECTOR_ELT(ANS, 0, RlpY);
  SET_STRING_ELT(ANS_names, 0, mkChar("lpY"));
  SET_VECTOR_ELT(ANS, 1, RQ);
  SET_STRING_ELT(ANS_names, 1, mkChar("Q"));
  SET_VECTOR_ELT(ANS, 2, RIeta);
  SET_STRING_ELT(ANS_names, 2, mkChar("Ieta"));
  SET_VECTOR_ELT(ANS, 3, Rshrinkage);
  SET_STRING_ELT(ANS_names, 3, mkChar("shrinkage"));
  
  SET_VECTOR_ELT(ANS, 4, Rintercept);
  SET_STRING_ELT(ANS_names, 4, mkChar("intercept"));

  REAL(Rdisp)[0] = disp;
  SET_VECTOR_ELT(ANS, 5, Rdisp);
  SET_STRING_ELT(ANS_names, 5, mkChar("dispersion"));
  
  setAttrib(ANS, R_NamesSymbol, ANS_names);
  
  UNPROTECT(nProtected);
  return(ANS);
  //return(RlpY);
}


/* Starting values for IRLS (GitHub issue on GLM speed): the fitted means of
   the last model fit to the same data.  The samplers fit models that
   differ from the previous one in one or a few variables, so that starting
   from its fitted means typically halves the number of IRLS iterations.
   The data are identified by n, the family and link, and weighted sums of
   the response, weights and offset.  (The deviance of the family's initial
   values, near the saturated model, is not a useful comparison.)  If IRLS
   from this start does not converge, the model is refit from the family's
   initial values. */
static double *irls_start_mu = NULL;
static int irls_start_n = 0;
static double irls_start_key[4];
static const char *irls_start_family = NULL, *irls_start_link = NULL;

static void irls_data_key(double *Y, double *weights, double *offset, int n,
                          double *key)
{
  key[0] = key[1] = key[2] = key[3] = 0.0;
  for (int i = 0; i < n; i++) {
    key[0] += Y[i];
    key[1] += Y[i] * Y[i] * (i + 1.0);
    key[2] += weights[i] * (i + 1.0);
    key[3] += offset[i] * (i + 1.0);
  }
}

static int irls_start_valid(glmstptr *glmfamily, double *key, int n)
{
  return (irls_start_mu != NULL && irls_start_n == n &&
          irls_start_family == glmfamily->family &&
          irls_start_link == glmfamily->link &&
          memcmp(irls_start_key, key, 4 * sizeof(double)) == 0);
}

static void irls_save_start(glmstptr *glmfamily, double *key, double *mu, int n)
{
  if (irls_start_n != n) {
    irls_start_mu = R_Realloc(irls_start_mu, n, double);
    irls_start_n = n;
  }
  memcpy(irls_start_mu, mu, n * sizeof(double));
  memcpy(irls_start_key, key, 4 * sizeof(double));
  irls_start_family = glmfamily->family;
  irls_start_link = glmfamily->link;
}

SEXP glm_bas(SEXP RX, SEXP RY, glmstptr *glmfamily, SEXP Roffset, SEXP Rweights, SEXP Rcontrol) {
	int   *xdims = INTEGER(getAttrib(RX,R_DimSymbol)), n=xdims[0], p = xdims[1];
	int inc = 1, nProtected = 0, it=0;

	SEXP ANS = PROTECT(allocVector(VECSXP, 6)); ++nProtected;
	SEXP ANS_names = PROTECT(allocVector(STRSXP, 6)); ++nProtected;
	SEXP RXwork = PROTECT(allocVector(REALSXP, n*p)); ++nProtected;
	SEXP RYwork = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP RWwork = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP Rvariance = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP Rmu_eta = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP Reta = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP Rmu = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP Rcoef= PROTECT(allocVector(REALSXP,p)); ++nProtected;
	SEXP Rcoefwork= PROTECT(allocVector(REALSXP,p)); ++nProtected;
	SEXP Rrank=PROTECT(allocVector(INTSXP,1)); ++nProtected;
	SEXP Rcov = PROTECT(allocVector(REALSXP, p*p)); ++nProtected;
	SEXP RR = PROTECT(allocVector(REALSXP, p*p)); ++nProtected;
	SEXP Rse= PROTECT(allocVector(REALSXP, p)); ++nProtected;
	SEXP Rresiduals = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP Reffects = PROTECT(allocVector(REALSXP, n)); ++nProtected;
	SEXP Rpivot=PROTECT(allocVector(INTSXP,p)); ++nProtected;
	SEXP Rqrauxmat=PROTECT(allocVector(REALSXP,p)); ++nProtected;
	SEXP Rworkmat=PROTECT(allocVector(REALSXP,2*p)); ++nProtected;
	SEXP Rdeviance=PROTECT(allocVector(REALSXP,1)); ++nProtected;
	SEXP RregSS=PROTECT(allocVector(REALSXP,1)); ++nProtected;

	double *X=REAL(RX), *Y=REAL(RY), *Xwork=REAL(RXwork),
		*w=REAL(RWwork),*Ywork=REAL(RYwork), *effects=REAL(Reffects),
		*coef=REAL(Rcoef),*coefwork=REAL(Rcoefwork), *se=REAL(Rse), *cov = REAL(Rcov), *R = REAL(RR),
		*work=REAL(Rworkmat), *qraux=REAL(Rqrauxmat), *weights=REAL(Rweights),
		*mu=REAL(Rmu), *offset=REAL(Roffset),*eta=REAL(Reta),  *mu_eta=REAL(Rmu_eta),
		*residuals=REAL(Rresiduals), *dev=REAL(Rdeviance), *regSS = REAL(RregSS),
		*variance=REAL(Rvariance);


	double one = 1.0, zero = 0.0, tol, devold, devnew;
	double disp = 1.0;
	/* the weighted least squares problem of each IRLS iteration is solved by
	   the Cholesky decomposition of X'WX (BLAS dsyrk and LAPACK dpotrf),
	   which is several times faster than the LINPACK QR decomposition
	   (dqrls) for n much larger than p.  If X'WX is not positive definite
	   or is ill-conditioned, so that a column of sqrt(W) X is nearly in the
	   span of the preceding columns (1 - R^2_j < CHOL_TOL^2), the QR
	   decomposition, with its rank detection and pivoting, is used for the
	   rest of the fit. */
	const double CHOL_TOL = 1e-5;
	int use_qr = 0, info;
	double dmin;
	SEXP Rxtxdiag = PROTECT(allocVector(REALSXP, p)); ++nProtected;
	double *xtxdiag = REAL(Rxtxdiag);

	
	int   i, j, l, rank=1, *pivot=INTEGER(Rpivot), conv=0;

  // char  trans[]="N";

	//	glmstptr *glmfamily;
	//      glmfamily = make_glmfamily_structure(family);


	double epsilon = REAL(getListElement(Rcontrol, "epsilon"))[0],
	  maxit = REAL(getListElement(Rcontrol, "maxit"))[0];
	int log_link_family = (strcmp(glmfamily->link, "log") == 0);
	tol = fmin(1e-07, epsilon/1000);



	double key[4];
	int warm;
	irls_data_key(Y, weights, offset, n, key);
	warm = irls_start_valid(glmfamily, key, n);

 restart:
	//fit the model
	if (warm) {
		/* start from the fitted means of the last model */
		memcpy(mu, irls_start_mu, n * sizeof(double));
	} else {
		glmfamily->initialize(Y, mu, weights, n);
	}
	glmfamily->linkfun(mu, eta, n);
	glmfamily->linkinv(eta, mu, n);
	glmfamily->dev_resids(Y, mu, weights, residuals, n);
	devold = deviance(residuals, n);
	devnew = devold;
	conv = 0;
	it = 0;
	use_qr = 0;

	while ( conv < 1 && it < maxit) {
		/* for the log link, mu_eta(eta) = exp(eta) = mu */
		if (log_link_family) {
			memcpy(mu_eta, mu, n * sizeof(double));
		} else {
			glmfamily->mu_eta(eta, mu_eta, n);
		}
		glmfamily->variance(mu, variance, n);

		for (i=0, l=0; i<n; i++) {
			w[i] = sqrt(weights[i]*mu_eta[i]*mu_eta[i]/variance[i]);
			Ywork[i] = w[i]*(eta[i] - offset[i] + (Y[i] - mu[i])/mu_eta[i]);
			/* Pearson residuals, for the moment estimate of the dispersion
			   (the same as the working residuals (Y - mu)/mu_eta for the
			   Gamma family with log link and the Gaussian family with
			   identity link; needed for quasipoisson, GitHub issue #15) */
			residuals[i] = (Y[i] - mu[i])/sqrt(variance[i]);
		}
		for (j=0, l=0; j<p; j++) {
			pivot[j] = j+1;
			for (i=0; i<n; i++, l++) {
				Xwork[l] = X[l]*w[i];
			}
		}

		disp = glmfamily->dispersion(residuals, weights, n, rank);
		
		
		if (!use_qr) {
			/* R = upper Cholesky factor of X'WX; coefwork = X'Wz */
			F77_NAME(dsyrk)("U", "T", &p, &n, &one, &Xwork[0], &n, &zero,
			                &R[0], &p FCONE FCONE);
			F77_NAME(dgemv)("T", &n, &p, &one, &Xwork[0], &n, &Ywork[0], &inc,
			                &zero, &coefwork[0], &inc FCONE);
			for (j = 0; j < p; j++) xtxdiag[j] = R[j * p + j];
			F77_NAME(dpotrf)("U", &p, &R[0], &p, &info FCONE);
			for (j = 0; info == 0 && j < p; j++) {
				dmin = (xtxdiag[j] > 0.0) ? R[j * p + j] / sqrt(xtxdiag[j]) : 0.0;
				if (!(dmin > CHOL_TOL)) info = j + 1;
			}
			if (info == 0) {
				F77_NAME(dpotrs)("U", &p, &inc, &R[0], &p, &coefwork[0], &p,
				                 &info FCONE);
			}
			if (info == 0) {
				rank = p;
				for (j = 0; j < p; j++) {
					pivot[j] = j + 1;
					coef[j] = coefwork[j];
				}
			} else {
				use_qr = 1;
			}
		}
		if (use_qr) {
			rank = 1;
			for (j=0; j<p; j++) {
				pivot[j] = j+1;
			}

			F77_NAME(dqrls)(&Xwork[0], &n, &p, &Ywork[0], &inc, &tol,  &coefwork[0],
				&residuals[0], &effects[0], &rank, &pivot[0], &qraux[0], &work[0]);

			//    Rprintf("rank %ld \n", rank);
	    //    should no get here
			if (n < rank) { // # nocov start
				error("X has rank %d but there are only %d observations", rank, n);
				conv = 1;  // # nocov end
			}

			for (j=0; j<p; j++) {
				coef[pivot[j] - 1] = coefwork[j];
			}
		}

		F77_NAME(dcopy)(&n, &offset[0], &inc, &eta[0], &inc);
		F77_NAME(dgemv)("N", &n, &p, &one, &X[0], &n, &coef[0], &inc, &one, &eta[0],&inc 
                    FCONE);

		glmfamily->linkinv(eta, mu, n);
		glmfamily->dev_resids(Y, mu, weights, residuals, n);
		/* mu_eta and the variance are computed at the start of the next
		   iteration */
		devnew = deviance(residuals, n);
		/* The test on the change in the deviance determines the
		   coefficients only to about sqrt(epsilon) for the non-canonical
		   links (Gamma and negative binomial with the log link), for which
		   IRLS converges linearly, so that the coefficients from a warm
		   start agree with those from the family's initial values to about
		   that accuracy. */
		if (fabs(devnew - devold)/(0.1 + fabs(devnew)) < epsilon) {
			conv = 1;
		} else {
			devold = devnew;
		}
		it += 1;

		dev[0] = devnew;
		INTEGER(Rrank)[0] = rank;
	}

	if (warm && !(conv && R_FINITE(devnew))) {
		warm = 0;
		goto restart;
	}
	if (conv && R_FINITE(devnew)) irls_save_start(glmfamily, key, mu, n);

	/* standard errors and RegSS at the last iteration (previously computed
	   at every iteration) */
	memset(se, 0.0, p*sizeof(double));
	if (!use_qr) {
		/* the Cholesky factor of X'WX with the weights at the final fitted
		   values (the weights of the last iteration are those at the
		   previous fitted values, which from a warm start are less accurate
		   than after the longer path from the family's initial values) */
		if (log_link_family) {
			memcpy(mu_eta, mu, n * sizeof(double));
		} else {
			glmfamily->mu_eta(eta, mu_eta, n);
		}
		glmfamily->variance(mu, variance, n);
		for (i = 0, l = 0; i < n; i++) {
			w[i] = sqrt(weights[i]*mu_eta[i]*mu_eta[i]/variance[i]);
		}
		for (j = 0, l = 0; j < p; j++) {
			for (i = 0; i < n; i++, l++) Xwork[l] = X[l] * w[i];
		}
		F77_NAME(dsyrk)("U", "T", &p, &n, &one, &Xwork[0], &n, &zero,
		                &R[0], &p FCONE FCONE);
		F77_NAME(dpotrf)("U", &p, &R[0], &p, &info FCONE);
		if (info == 0) {
			Lapack_chol2inv(R, p, cov);
			for (j = 0; j < p; j++) se[j] = cov[j * p + j];
		} else {
			/* X'WX was positive definite at the last iteration, but not at the
			   fitted values: no standard errors */
			for (j = 0; j < p; j++) se[j] = NA_REAL;   // # nocov
		}
	} else if (rank == p)   {
		chol2se(&Xwork[0], &se[0], &R[0], &cov[0], p, n);
	} else {
		QR2cov(&Xwork[0], &R[0], &cov[0], rank, n);
		for (j=0; j < rank; j++) {
			se[pivot[j]-1] = cov[j*rank + j];
		}
	}
	for (j=0; j < p; j++) {
		se[j] = sqrt(se[j]*disp);
	}
	regSS[0] = ISNA(se[0]) ? NA_REAL : quadform(coefwork, R, rank);

	SET_VECTOR_ELT(ANS, 0, Rcoef);
	SET_VECTOR_ELT(ANS, 1, Rse);
	SET_VECTOR_ELT(ANS, 2, Rmu);
	SET_VECTOR_ELT(ANS, 3, Rdeviance);
	SET_VECTOR_ELT(ANS, 4, Rrank);
	SET_VECTOR_ELT(ANS, 5, RregSS);

	SET_STRING_ELT(ANS_names, 0, mkChar("coefficients"));
	SET_STRING_ELT(ANS_names, 1, mkChar("se"));
	SET_STRING_ELT(ANS_names, 2, mkChar("mu"));
	SET_STRING_ELT(ANS_names, 3, mkChar("deviance"));
	SET_STRING_ELT(ANS_names, 4, mkChar("rank"));
	SET_STRING_ELT(ANS_names, 5, mkChar("RegSS"));

	setAttrib(ANS, R_NamesSymbol, ANS_names);

	UNPROTECT(nProtected);

	return(ANS);
}
