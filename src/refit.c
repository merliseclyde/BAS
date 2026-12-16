// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

/* Storing the coefficients and standard errors of every model takes most
   of the memory used by bas.lm() and bas.glm() for large model spaces
   (GitHub issue #20: about 50 GB to enumerate 26 predictors).  With
   coefficients = FALSE the samplers keep only the summaries of each model
   (log marginal likelihood, shrinkage, R2 or deviance, rank, ...), and the
   coefficients of the models needed by coef(), predict() and the like are
   computed again by the functions below, with the same code as the
   samplers.

   The samplers check bas_store_coef() before storing; R sets it with
   set_store_coef() before calling a sampler and restores it on exit, also
   on an error (on.exit), so it does not need an argument in each sampler. */

static int store_coef = 1;

int bas_store_coef(void)
{
  return store_coef;
}

// [[register]]
SEXP set_store_coef(SEXP Rstore)
{
  int old = store_coef;
  store_coef = asLogical(Rstore) != 0;
  return ScalarLogical(old);
}

/* coefficients and standard errors of the linear models in Rmodels (a list
   of 0-based column indices, as in object$which), from the data passed to
   the samplers: Y and the centered X for the observations with positive
   weights, with Rweights the square roots of the weights */
// [[register]]
SEXP lm_refit(SEXP Y, SEXP X, SEXP Rweights, SEXP Rmodels, SEXP Rpivot,
              SEXP Rtol, SEXP Ralpha, SEXP Rmethod)
{
  /* with the ridge priors, the posterior means and standard deviations
     (lm_fit_marginal()); otherwise the MLEs */
  double alpha = REAL(Ralpha)[0], lm, shr;
  int method = INTEGER(Rmethod)[0];
  SEXP RXwork = PROTECT(duplicate(X)), RYwork = PROTECT(duplicate(Y));
  int nModels = LENGTH(Rmodels), pivot = LOGICAL(Rpivot)[0];
  double tol = REAL(Rtol)[0];
  int nobs = LENGTH(Y), p = INTEGER(getAttrib(X, R_DimSymbol))[1];
  XtXmat *XtX;
  double *XtY, *XtXwork, *XtYwork, yty = 0.0, SSY = 0.0, mse_m;
  int rank_m;

  SEXP beta = PROTECT(allocVector(VECSXP, nModels));
  SEXP se = PROTECT(allocVector(VECSXP, nModels));

  PrecomputeData(REAL(RXwork), REAL(RYwork), REAL(Rweights), &XtXwork,
                 &XtYwork, &XtX, &XtY, &yty, &SSY, p, nobs, 1);

  for (int m = 0; m < nModels; m++) {
    SEXP Rmodel_m = VECTOR_ELT(Rmodels, m);
    int pmodel = LENGTH(Rmodel_m);
    SEXP Rcoef_m = PROTECT(allocVector(REALSXP, pmodel));
    SEXP Rse_m = PROTECT(allocVector(REALSXP, pmodel));
    if (IS_RIDGE(method))
      lm_fit_marginal(Rcoef_m, Rse_m, XtY, XtX, INTEGER(Rmodel_m), XtYwork, XtXwork,
                      yty, SSY, pmodel, p, nobs, m, &mse_m, &rank_m, pivot, tol,
                      alpha, method, 0.0, &lm, &shr);
    else
      FitModel(Rcoef_m, Rse_m, XtY, XtX, INTEGER(Rmodel_m), XtYwork, XtXwork,
               yty, SSY, pmodel, p, nobs, m, &mse_m, &rank_m, pivot, tol);
    SET_VECTOR_ELT(beta, m, Rcoef_m);
    SET_VECTOR_ELT(se, m, Rse_m);
    UNPROTECT(2);
  }

  SEXP ANS = PROTECT(allocVector(VECSXP, 2));
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(ANS, 0, beta);
  SET_STRING_ELT(ANS_names, 0, mkChar("mle"));
  SET_VECTOR_ELT(ANS, 1, se);
  SET_STRING_ELT(ANS_names, 1, mkChar("mle.se"));
  setAttrib(ANS, R_NamesSymbol, ANS_names);
  UNPROTECT(6);
  return ANS;
}

/* coefficients and standard errors of the GLMs in Rmodels, from the data
   passed to the samplers (the observations with positive weights) */
// [[register]]
SEXP glm_refit(SEXP Y, SEXP X, SEXP Roffset, SEXP Rweights, SEXP Rmodels,
               SEXP betaprior, SEXP family, SEXP Rcontrol, SEXP Rlaplace)
{
  int nModels = LENGTH(Rmodels);
  glmstptr *glmfamily = make_glmfamily_structure(family);
  betapriorptr *betapriorfamily = make_betaprior_structure(betaprior, family);

  SEXP beta = PROTECT(allocVector(VECSXP, nModels));
  SEXP se = PROTECT(allocVector(VECSXP, nModels));

  for (int m = 0; m < nModels; m++) {
    SEXP glm_fit = PROTECT(glm_FitModel(X, Y, VECTOR_ELT(Rmodels, m),
                                        Roffset, Rweights, glmfamily,
                                        Rcontrol, Rlaplace,
                                        betapriorfamily));
    SEXP fit = getListElement(glm_fit, "fit");
    SET_VECTOR_ELT(beta, m, getListElement(fit, "coefficients"));
    SET_VECTOR_ELT(se, m, getListElement(fit, "se"));
    UNPROTECT(1);
  }

  SEXP ANS = PROTECT(allocVector(VECSXP, 2));
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(ANS, 0, beta);
  SET_STRING_ELT(ANS_names, 0, mkChar("mle"));
  SET_VECTOR_ELT(ANS, 1, se);
  SET_STRING_ELT(ANS_names, 1, mkChar("mle.se"));
  setAttrib(ANS, R_NamesSymbol, ANS_names);
  UNPROTECT(4);
  return ANS;
}
