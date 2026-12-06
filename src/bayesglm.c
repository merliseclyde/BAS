// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

/* Version of glm.fit that can be called directly from R or C*/

// [[register]]
SEXP glm_fit(SEXP RX, SEXP RY,SEXP family, SEXP Roffset, SEXP Rweights, SEXP Rpriorcoef, SEXP Rcontrol)
{
  int   *xdims = INTEGER(getAttrib(RX,R_DimSymbol)), n=xdims[0], p = xdims[1];
  int inc = 1,  nmodels=1,  nProtected = 0, it=0;
    // int job = 01, info = 1;


  SEXP ANS = PROTECT(allocVector(VECSXP, 9)); ++nProtected;
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 9)); ++nProtected;
  SEXP RXwork = PROTECT(duplicate(RX)); ++nProtected;
  SEXP RYwork = PROTECT(duplicate(RY)); ++nProtected;
  SEXP RWwork = PROTECT(duplicate(RY)); ++nProtected;
  SEXP Rvariance = PROTECT(duplicate(RY)); ++nProtected;
  SEXP Rmu_eta = PROTECT(duplicate(RY)); ++nProtected;
  SEXP Reta = PROTECT(duplicate(RY)); ++nProtected;
  SEXP Rmu = PROTECT(duplicate(RY)); ++nProtected;
  SEXP Rcoef= PROTECT(allocVector(REALSXP,p)); ++nProtected;
  SEXP Rcoefwork= PROTECT(allocVector(REALSXP,p)); ++nProtected;
  SEXP Rrank=PROTECT(allocVector(INTSXP,1)); ++nProtected;
  SEXP Rcov = PROTECT(allocVector(REALSXP, p*p)); ++nProtected;
  SEXP RR = PROTECT(allocVector(REALSXP, p*p)); ++nProtected;
  SEXP Rse= PROTECT(allocVector(REALSXP, p)); ++nProtected;
  SEXP Rresiduals= PROTECT(duplicate(RY)); ++nProtected;
  SEXP Reffects= PROTECT(duplicate(RY)); ++nProtected;
  SEXP Rpivot=PROTECT(allocVector(INTSXP,p)); ++nProtected;
  SEXP Rqrauxmat=PROTECT(allocVector(REALSXP,p)); ++nProtected;
  SEXP Rworkmat=PROTECT(allocVector(REALSXP,2*p)); ++nProtected;
  SEXP Rlog_marg_lik=PROTECT(allocVector(REALSXP,nmodels)); ++nProtected;
  SEXP Rdeviance=PROTECT(allocVector(REALSXP,nmodels)); ++nProtected;
  SEXP RregSS=PROTECT(allocVector(REALSXP,nmodels)); ++nProtected;
  SEXP Rg = PROTECT(allocVector(REALSXP, nmodels)); ++nProtected;
  SEXP Rshrinkage = PROTECT(allocVector(REALSXP, nmodels)); ++nProtected;


  double *X=REAL(RX), *Y=REAL(RY), *Xwork=REAL(RXwork),
    *w=REAL(RWwork),*Ywork=REAL(RYwork), *effects=REAL(Reffects),
    *coef=REAL(Rcoef),*coefwork=REAL(Rcoefwork), *se=REAL(Rse), *cov = REAL(Rcov), *R = REAL(RR),
    *work=REAL(Rworkmat), *qraux=REAL(Rqrauxmat), *weights=REAL(Rweights),
    *mu=REAL(Rmu), *offset=REAL(Roffset),*eta=REAL(Reta),  *mu_eta=REAL(Rmu_eta),
    *residuals=REAL(Rresiduals), *dev=REAL(Rdeviance), *regSS = REAL(RregSS), *g = REAL(Rg),
    *variance=REAL(Rvariance), *hyper;

  double  one = 1.0,  tol, devold, devnew;
  double disp;

  int   i, j, l, rank=1, *pivot=INTEGER(Rpivot), conv=0;

  glmstptr *glmfamily;
  glmfamily = make_glmfamily_structure(family);
  
  coefdistptr *coefprior;
  betapriorptr *betapriorfamily;
  betapriorfamily = make_betaprior_structure(Rpriorcoef, family);
  
//  char  trans[]="N";

  tol = fmin(1e-07, REAL(getListElement(Rcontrol,"epsilon"))[0]/1000);

  coefprior = (struct coefpriorstruc *) R_alloc(1, sizeof(struct coefpriorstruc));
  coefprior->family = CHAR(STRING_ELT(getListElement(Rpriorcoef, "family"),0));
  //  Rprintf("prior family %s\n", coefprior->family);
  coefprior->class  = CHAR(STRING_ELT(getListElement(Rpriorcoef, "class"),0));
  //  Rprintf("class %s\n", coefprior->class);
  //  if (getListElement(Rpriorcoef, "hyper") != R_NilValue)
  hyper = REAL(getListElement(Rpriorcoef, "hyper"));

  /* only the information criteria (bic.prior(), aic.prior(), IC.prior());
     bayesglm.fit() checks this.  The branch for "gprior" never matched the
     class of g.prior() ("g-prior"), so other priors left these functions
     unset and crashed R */
  if  (strcmp(coefprior->class, "IC") == 0) {
    coefprior->shrinkage = no_shrinkage;
    coefprior->log_marginal_likelihood = log_marginal_likelihood_IC;
    coefprior->g = no_g;
  }
  else error("bayesglm.fit only implements bic.prior(), aic.prior() and IC.prior()"); // # nocov


    glmfamily->initialize(Y, mu, weights, n);
    glmfamily->linkfun(mu, eta, n);
    glmfamily->linkinv(eta, mu, n);
    glmfamily->dev_resids(Y, mu, weights, residuals, n);
    devold = deviance(residuals, n);
    devnew = devold;
    conv = 0.0;
    it = 0;

    
    while ( conv < 1 && it < REAL(getListElement(Rcontrol, "maxit"))[0]) {

    glmfamily->mu_eta(eta, mu_eta, n);
    glmfamily->variance(mu, variance, n);

    for (i=0, l=0; i<n; i++) {
      w[i] = sqrt(weights[i]*mu_eta[i]*mu_eta[i]/variance[i]);
      Ywork[i] = w[i]*(eta[i] - offset[i] + (Y[i] - mu[i])/mu_eta[i]);
      residuals[i] = (Y[i] - mu[i])/mu_eta[i];
    }
    for (j=0, l=0; j<p; j++) {
      pivot[j] = j+1;
      for (i=0; i<n; i++, l++) {
        	Xwork[l] = REAL(RX)[l]*w[i];
      }
    }
    
    disp = glmfamily->dispersion(residuals, weights, n, rank);
    
    

    rank = 1;
    for (j=0; j<p; j++) {
      pivot[j] = j+1;
    }

    F77_NAME(dqrls)(&Xwork[0], &n, &p, &Ywork[0], &inc, &tol,  &coefwork[0],
	                  &residuals[0], &effects[0], &rank, &pivot[0], &qraux[0],
                    &work[0]);

    //    Rprintf("rank %ld \n", rank);

    // the rank cannot exceed the number of observations
    if (n < rank) { // # nocov start
      warning("X has rank %d but there are only %d observations", rank, n);
      conv = 1;
    } // # nocov end

    for (j=0; j<p; j++) {
      coef[pivot[j] - 1] = coefwork[j];
    }


    F77_NAME(dcopy)(&n, &offset[0], &inc, &eta[0], &inc);
    F77_NAME(dgemv)("N", &n, &p, &one, &X[0], &n, &coef[0], &inc, &one, &eta[0],&inc
                      FCONE);

    glmfamily->linkinv(eta, mu, n);
    glmfamily->dev_resids(Y, mu, weights, residuals, n);
    devnew = deviance(residuals, n);
    glmfamily->mu_eta(eta, mu_eta, n);
    glmfamily->variance(mu, variance, n);
    


    devnew = deviance(residuals, n);
    //    Rprintf("old %f new %f conv %d\n", devold,devnew, conv);

    if (fabs(devnew - devold)/(0.1 + fabs(devnew)) < REAL(getListElement(Rcontrol, "epsilon"))[0]) {
     conv = 1;
	  }
    else { devold=devnew;}
    it += 1;


  }
    
  dev[0] = devnew;


  if (rank == p)   chol2se(&Xwork[0], &se[0], &R[0], &cov[0], p, n);
      else	{
	  /* the aliased coefficients are 0 with standard error 0; se was not
	     set for them */
	  memset(se, 0, p * sizeof(double));
	  QR2cov(&Xwork[0], &R[0], &cov[0], rank, n);
  	for (j=0; j < rank; j++)  se[pivot[j]-1] = cov[j*rank + j];
        }

      for (j=0; j < p; j++) {
        se[j] = sqrt(se[j]*disp);
      }
      
      
  regSS[0] = quadform(coefwork, R, rank);
  g[0] = coefprior->g(dev[0],  regSS[0],  n,  p,  rank, hyper);
  REAL(Rshrinkage)[0]  = coefprior->shrinkage(dev[0],  regSS[0],  n,  p, rank, g[0],  hyper);
  REAL(Rlog_marg_lik)[0]  = coefprior->log_marginal_likelihood(dev[0],  regSS[0],  n,  p, rank, g[0],  hyper);

  INTEGER(Rrank)[0] = rank;
  

  SET_VECTOR_ELT(ANS, 0, Rcoef);
  SET_VECTOR_ELT(ANS, 1, Rse);
  SET_VECTOR_ELT(ANS, 2, Rmu);
  SET_VECTOR_ELT(ANS, 3, Rdeviance);
  SET_VECTOR_ELT(ANS, 4, Rrank);
  SET_VECTOR_ELT(ANS, 5, Rg);
  SET_VECTOR_ELT(ANS, 6, Rshrinkage);
  SET_VECTOR_ELT(ANS, 7, RregSS);
  SET_VECTOR_ELT(ANS, 8, Rlog_marg_lik);

  SET_STRING_ELT(ANS_names, 0, mkChar("coefficients"));
  SET_STRING_ELT(ANS_names, 1, mkChar("se"));
  SET_STRING_ELT(ANS_names, 2, mkChar("mu"));
  SET_STRING_ELT(ANS_names, 3, mkChar("deviance"));
  SET_STRING_ELT(ANS_names, 4, mkChar("rank"));
  SET_STRING_ELT(ANS_names, 5, mkChar("g"));
  SET_STRING_ELT(ANS_names, 6, mkChar("shrinkage"));
  SET_STRING_ELT(ANS_names, 7, mkChar("RegSS"));
  SET_STRING_ELT(ANS_names, 8, mkChar("logmarglik"));

  setAttrib(ANS, R_NamesSymbol, ANS_names);

  UNPROTECT(nProtected);

  return(ANS);
  }


