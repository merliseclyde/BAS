// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"


// [[register]]
SEXP glm_mcmc_grow(SEXP Y, SEXP X, SEXP Roffset, SEXP Rweights,
	      SEXP Rprobinit, SEXP RnModels,
	      SEXP modelprior,  SEXP betaprior, SEXP Rbestmodel,  SEXP plocal,
	      SEXP BURNIN_Iterations, SEXP MCMC_Iterations, SEXP Rthin, 
	      SEXP family, SEXP Rcontrol, SEXP Rlaplace, SEXP Rparents, SEXP Rexpand, SEXP RnModelsMax,
	      SEXP RcacheMB
			  )
{

	int nModels0 = INTEGER(RnModels)[0];  // initial guess on number of models to return
	int nModels = initial_nModels(nModels0);
  int nModelsMax = INTEGER(RnModelsMax)[0];  // maximum number of unique models to store
	
//	Rprintf("MCMC GROW nModels is %d\n", nModels);
	
	int nProtected = 0;
	int *counts;
	
	double expand = REAL(Rexpand)[0]; // increase to grow vectors  
//  Rprintf("expand is %f\n", expand);
  
	SEXP ANS = PROTECT(allocVector(VECSXP, 17)); ++nProtected;
	SEXP ANS_names = PROTECT(allocVector(STRSXP, 17)); ++nProtected;
	
	SEXP Rprobs = duplicate(Rprobinit); 
	SET_VECTOR_ELT(ANS, 0, Rprobs);
	SET_STRING_ELT(ANS_names, 0, mkChar("probne0"));
	
	SEXP modelspace = allocVector(VECSXP, nModels); 
	SET_VECTOR_ELT(ANS, 1, modelspace);
	SET_STRING_ELT(ANS_names, 1, mkChar("which"));
	
	SEXP logmarg = allocVector(REALSXP, nModels); 
	memset(REAL(logmarg), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 2, logmarg);
	SET_STRING_ELT(ANS_names, 2, mkChar("logmarg"));
	
	SEXP modelprobs = allocVector(REALSXP, nModels);  
	memset(REAL(modelprobs), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 3, modelprobs);
	SET_STRING_ELT(ANS_names, 3, mkChar("postprobs"));
	
	SEXP priorprobs = allocVector(REALSXP, nModels); 
	for (int i_ = 0; i_ < nModels; i_++) REAL(priorprobs)[i_] = R_NegInf;  /* log prior: -Inf (probability 0) for slots not filled */
	SET_VECTOR_ELT(ANS, 4, priorprobs);
	SET_STRING_ELT(ANS_names, 4, mkChar("priorprobs"));
	
	SEXP sampleprobs = allocVector(REALSXP, nModels); 
	memset(REAL(sampleprobs), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 5, sampleprobs);
	SET_STRING_ELT(ANS_names, 5, mkChar("sampleprobs"));
	
	SEXP deviance = allocVector(REALSXP, nModels); 
	memset(REAL(deviance), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 6, deviance);
	SET_STRING_ELT(ANS_names, 6, mkChar("deviance"));
	
	SEXP beta = allocVector(VECSXP, nModels); 
	SET_VECTOR_ELT(ANS, 7, beta);
	SET_STRING_ELT(ANS_names, 7, mkChar("mle"));
	
	SEXP se = allocVector(VECSXP, nModels);
	SET_VECTOR_ELT(ANS, 8, se);
	SET_STRING_ELT(ANS_names, 8, mkChar("mle.se"));
	
	SEXP shrinkage = allocVector(REALSXP, nModels); 
	memset(REAL(shrinkage), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 9, shrinkage);
	SET_STRING_ELT(ANS_names, 9, mkChar("shrinkage"));
	
	SEXP modeldim =  allocVector(INTSXP, nModels); 
	memset(INTEGER(modeldim), 0, nModels * sizeof(int));
	SET_VECTOR_ELT(ANS, 10, modeldim);
	SET_STRING_ELT(ANS_names, 10, mkChar("size"));
	
	SEXP R2 = allocVector(REALSXP, nModels); 
	memset(REAL(R2), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 11, R2);
	SET_STRING_ELT(ANS_names, 11, mkChar("R2"));
	
	SEXP Rcounts =  allocVector(INTSXP, nModels); 
	counts = INTEGER(Rcounts);
	memset(counts, 0, nModels * sizeof(int));
	SET_VECTOR_ELT(ANS, 12, Rcounts);
	SET_STRING_ELT(ANS_names, 12, mkChar("freq"));
	
	SEXP MCMCprobs= duplicate(Rprobinit);
	SET_VECTOR_ELT(ANS, 13, MCMCprobs);
	SET_STRING_ELT(ANS_names, 13, mkChar("probne0.MCMC"));
		
	SEXP NumUnique = allocVector(INTSXP, 1); 
	SET_VECTOR_ELT(ANS, 14, NumUnique);
	SET_STRING_ELT(ANS_names, 14, mkChar("n.Unique"));
	
	SEXP Q = allocVector(REALSXP, nModels); 
	memset(REAL(Q), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 15, Q);
	SET_STRING_ELT(ANS_names, 15, mkChar("Q"));
	
	SEXP Rintercept = allocVector(REALSXP, nModels); 
	memset(REAL(Rintercept), 0, nModels * sizeof(double));
	SET_VECTOR_ELT(ANS, 16, Rintercept);
	SET_STRING_ELT(ANS_names, 16, mkChar("intercept"));
	
	
	
	setAttrib(ANS, R_NamesSymbol, ANS_names);
	
	
	double *probs, MH=0.0, logprior_m = 0.0, shrinkage_m, logmarg_m, postold, postnew;
	int i, m, n, pmodel_old, *bestmodel;
	int mcurrent, n_sure;

	glmstptr *glmfamily;
	glmfamily = make_glmfamily_structure(family);

	betapriorptr *betapriorfamily;
	betapriorfamily = make_betaprior_structure(betaprior, family);


	//get dimensions of all variables
	int p = INTEGER(getAttrib(X,R_DimSymbol))[1];
	
	int thin = INTEGER(Rthin)[0];

	struct Var *vars = (struct Var *) R_alloc(p, sizeof(struct Var)); // Info about the model variables.
	
	probs =  REAL(Rprobs);
	n = sortvars(vars, probs, p);
	for (i =n; i <p; i++) REAL(MCMCprobs)[vars[i].index] = probs[vars[i].index];
	for (i =0; i <n; i++) REAL(MCMCprobs)[vars[i].index] = 0.0;
	int noInclusionIs1 = no_prior_inclusion_is_1(p, probs);

	// fill in the sure things
	int *model = ivecalloc(p);
	for (i = n, n_sure = 0; i < p; i++)  {
		model[vars[i].index] = (int) vars[i].prob;
		if (model[vars[i].index] == 1) ++n_sure;
	}

	GetRNGstate();

	m = 0;
	bestmodel = INTEGER(Rbestmodel);
	INTEGER(modeldim)[m] = n_sure;
	for (i = 0; i < n; i++) {
	  model[vars[i].index] = bestmodel[vars[i].index];
	  INTEGER(modeldim)[m] += bestmodel[vars[i].index];
	}
	int pmodel = INTEGER(modeldim)[m];
	SEXP Rmodel_m =	PROTECT(allocVector(INTSXP,pmodel));
	GetModel_m(Rmodel_m, model, p);
	//evaluate logmarg_m and shrinkage
	SEXP glm_fit = PROTECT(glm_FitModel(X, Y, Rmodel_m, Roffset, Rweights,
					    glmfamily, Rcontrol, Rlaplace,
					    betapriorfamily));
	logprior_m  = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);

	logmarg_m = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
	shrinkage_m = REAL(getListElement(getListElement(glm_fit, "lpy"),"shrinkage"))[0];
//	SetModel2(logmarg_m, shrinkage_m, logprior_m, sampleprobs, logmarg, shrinkage, priorprobs, m);
//	SetModel1(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,Rintercept, m);
  	SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q, Rintercept,
             logprior_m, sampleprobs, logmarg, shrinkage, priorprobs, m);
	/* SetModel_glm unprotects Rmodel_m and glm_fit */

	int nUnique=0, newmodel=0;
	double *real_model = vecalloc(n);
	int *modelold = ivecalloc(p);
	int old_loc = 0;
	int new_loc;
	pmodel_old = pmodel;
	nUnique=1;
	INTEGER(Rcounts)[0] = 0;  /* counted when the chain is at it on a kept iteration */
	int burnin = INTEGER(BURNIN_Iterations)[0], nsamples = 0;
	postold =  REAL(logmarg)[m] + REAL(priorprobs)[m];
	memcpy(modelold, model, sizeof(int)*p);
	m = 0;
	int *varin= ivecalloc(p);
	int *varout= ivecalloc(p);
	double problocal = REAL(plocal)[0];
	/* the models visited: where the stored models are, and the log
	   marginal likelihoods of models fit but not stored, so that they are
	   not refit when proposed again (model_cache.c; this replaces the
	   tree, which took up to n nodes per model) */
	model_cache *cache = model_cache_create(n, REAL(RcacheMB)[0]);
	model_cache_store(cache, model, vars, 0, REAL(logmarg)[0]);
	int fitted, stored, found, cwhere;
	
	while (m < (INTEGER(MCMC_Iterations)[0] + INTEGER(BURNIN_Iterations)[0]))
	  {
		memcpy(model, modelold, sizeof(int)*p);
		pmodel =  n_sure;

		MH = GetNextModelCandidate(pmodel_old, n, n_sure, model, vars, problocal,
                             varin, varout, Rparents);

		for (i = 0; i< n; i++) pmodel += model[vars[i].index];
		/* found: stored (cwhere >= 0) or fit but not stored (cwhere < 0) */
		found = model_cache_lookup(cache, model, vars, &logmarg_m, &cwhere);
		newmodel = !(found && cwhere >= 0);

		if (!has_heredity(Rparents) && (pmodel == n_sure || pmodel == n + n_sure)) {
			MH = 1.0/(1.0 - problocal);
		}
		fitted = 0; stored = 0;
		if (newmodel == 1) {
		  new_loc = nUnique;
		  logprior_m = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
		  if (!found) {
		    PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
		    GetModel_m(Rmodel_m, model, p);
		    glm_fit = PROTECT(glm_FitModel(X, Y, Rmodel_m, Roffset, Rweights,
		                                   glmfamily, Rcontrol, Rlaplace,
		                                   betapriorfamily));
		    fitted = 1;
		    logmarg_m = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
		    shrinkage_m = REAL(getListElement(getListElement(glm_fit, "lpy"),
		                                      "shrinkage"))[0];
		  }
		  postnew = logmarg_m + logprior_m;
		} else {
		  new_loc = cwhere;
		  postnew =  REAL(logmarg)[new_loc] + REAL(priorprobs)[new_loc];
		}

		MH *= exp(postnew - postold);
		//    Rprintf("MH new %lf old %lf\n", postnew, postold);
		if (unif_rand() < MH) {
		 if (newmodel == 1)  {
			if ((m % thin) == 0 )  {
			  if (!fitted) {
			    /* from the cache: refit for the coefficients etc. */
			    PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
			    GetModel_m(Rmodel_m, model, p);
			    glm_fit = PROTECT(glm_FitModel(X, Y, Rmodel_m, Roffset, Rweights,
			                                   glmfamily, Rcontrol, Rlaplace,
			                                   betapriorfamily));
			    fitted = 1;
			    logmarg_m = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
			    shrinkage_m = REAL(getListElement(getListElement(glm_fit, "lpy"),
			                                      "shrinkage"))[0];
			  }
			  new_loc = nUnique;
			  INTEGER(Rcounts)[new_loc] = 0; 
			  model_cache_store(cache, model, vars, nUnique, logmarg_m);
			  INTEGER(modeldim)[nUnique] = pmodel;
    	  SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q, Rintercept,
                     logprior_m, sampleprobs, logmarg, shrinkage, priorprobs, nUnique);
			  stored = 1;
			  ++nUnique;
			} else {
			  /* accepted but not stored (thinning): stored if the chain is
			     still at it when it is counted (below) */
			  model_cache_insert(cache, model, vars, logmarg_m);
			  new_loc = -1;
			}
		 }
			old_loc = new_loc;
			postold = postnew;
			pmodel_old = pmodel;
			memcpy(modelold, model, sizeof(int)*p);
		 } else  {
		   if (newmodel == 1 && fitted) {
		     model_cache_insert(cache, model, vars, logmarg_m);
		   }
		}
		/* SetModel_glm unprotects a stored fit; release any other */
		if (fitted && !stored) UNPROTECT(2);
		/* count the model the chain is at after burnin, every thin
		   iterations (all iterations were counted, with the burnin) */
		if (m >= burnin && (m % thin) == 0) {
		  if (old_loc < 0) {
		    /* the chain is at a model accepted on an iteration that was thinned
		       out: store it now, so that its count is not lost */
		    SEXP Rmodel_lazy = PROTECT(allocVector(INTSXP, pmodel_old));
		    GetModel_m(Rmodel_lazy, modelold, p);
		    SEXP fit_lazy = PROTECT(glm_FitModel(X, Y, Rmodel_lazy, Roffset, Rweights,
		                                         glmfamily, Rcontrol, Rlaplace,
		                                         betapriorfamily));
		    double logmarg_lazy = REAL(getListElement(getListElement(fit_lazy, "lpy"), "lpY"))[0];
		    double prior_lazy = compute_prior_probs(modelold, pmodel_old, p, modelprior,
		                                            noInclusionIs1);
		    model_cache_store(cache, modelold, vars, nUnique, logmarg_lazy);
		    INTEGER(modeldim)[nUnique] = pmodel_old;
		    INTEGER(Rcounts)[nUnique] = 0;
		    SetModel_glm(fit_lazy, Rmodel_lazy, beta, se, modelspace, deviance, R2, Q,
		                 Rintercept, prior_lazy, sampleprobs, logmarg, shrinkage,
		                 priorprobs, nUnique);
		    (void) logmarg_lazy;
		    old_loc = nUnique;
		    ++nUnique;
		  }
		  INTEGER(Rcounts)[old_loc] += 1;
		  for (i = 0; i < n; i++) {
		    // store in opposite order so nth variable is first
		    real_model[n-1-i] = (double) modelold[vars[i].index];
		    REAL(MCMCprobs)[vars[i].index] += (double) modelold[vars[i].index];
		  }
		  nsamples++;
		}
		if (nUnique >= nModels && m < (INTEGER(MCMC_Iterations)[0] + INTEGER(BURNIN_Iterations)[0])){
		  // expand nModels and grow result vectors
		  nModels = grow_nModels(nModels, expand, nModelsMax, nUnique,
		                        INTEGER(MCMC_Iterations)[0] + INTEGER(BURNIN_Iterations)[0] - m - 1);
		  
//		  Rprintf("Grow vectors:  Number of unique models %d; nModels is now %d\n", nUnique, nModels); // Need to use growable vector here
		  
		  modelspace = resizeVector(modelspace, nModels);
		  SET_VECTOR_ELT(ANS, 1, modelspace);
		  
		  logmarg = resizeVector(logmarg, nModels);
		  SET_VECTOR_ELT(ANS, 2, logmarg);
		  
		  modelprobs = resizeVector(modelprobs, nModels);
		  SET_VECTOR_ELT(ANS, 3, modelprobs);
		  
		  priorprobs = 	resizeVector(priorprobs, nModels);
		  SET_VECTOR_ELT(ANS, 4, priorprobs);
		  
		  sampleprobs = resizeVector(sampleprobs, nModels);
		  SET_VECTOR_ELT(ANS, 5, sampleprobs);
		  
		  deviance = resizeVector(deviance, nModels);
		  SET_VECTOR_ELT(ANS, 6, deviance);
		  
		  beta = resizeVector(beta, nModels);
		  SET_VECTOR_ELT(ANS, 7, beta);
		  
		  se = resizeVector(se, nModels);
		  SET_VECTOR_ELT(ANS, 8, se);
		  
		  shrinkage = resizeVector(shrinkage, nModels);
		  SET_VECTOR_ELT(ANS, 9, shrinkage);
		  
		  modeldim = resizeVector(modeldim, nModels);
		  SET_VECTOR_ELT(ANS, 10, modeldim);
		  
		  R2 = resizeVector(R2, nModels);
		  SET_VECTOR_ELT(ANS, 11, R2);
		  
		  Rcounts = resizeVector(Rcounts, nModels);
		  SET_VECTOR_ELT(ANS, 12, Rcounts);
		  
		  Q = resizeVector(Q, nModels);
		  SET_VECTOR_ELT(ANS, 15, Q);
		  
		  Rintercept = resizeVector(Rintercept, nModels);
		  SET_VECTOR_ELT(ANS, 16, Rintercept);
		}
		
	m++;
	}

//	Rprintf("Compute MCMC Probabilities\n");
	for (i = 0; i < n; i++) {
		if (nsamples > 0) REAL(MCMCprobs)[vars[i].index] /= (double) nsamples;
	}



	// Compute marginal probabilities
	mcurrent = nUnique;
//		Rprintf("NumUnique Models Accepted %d \n", nUnique);
	compute_modelprobs(modelprobs, logmarg, priorprobs,mcurrent);
	compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);

	INTEGER(NumUnique)[0] = nUnique;
	SET_VECTOR_ELT(ANS, 0, Rprobs);
	SET_VECTOR_ELT(ANS, 13, MCMCprobs);
	
//	Rprintf("Decreasing nModels %d to number of unique models accepted %d \n", nModels, nUnique);
	if (nUnique < nModels) {
	  SET_VECTOR_ELT(ANS, 1, resizeVector(modelspace, nUnique));
	  SET_VECTOR_ELT(ANS, 2, resizeVector(logmarg, nUnique));
	  SET_VECTOR_ELT(ANS, 3, resizeVector(modelprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 4, resizeVector(priorprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 5, resizeVector(sampleprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 6, resizeVector(deviance, nUnique));
	  SET_VECTOR_ELT(ANS, 7, resizeVector(beta, nUnique));
	  SET_VECTOR_ELT(ANS, 8, resizeVector(se, nUnique));
	  SET_VECTOR_ELT(ANS, 9, resizeVector(shrinkage, nUnique));
	  SET_VECTOR_ELT(ANS, 10, resizeVector(modeldim, nUnique));
	  SET_VECTOR_ELT(ANS, 11, resizeVector(R2, nUnique));
	  SET_VECTOR_ELT(ANS, 12, resizeVector(Rcounts, nUnique));
	  SET_VECTOR_ELT(ANS, 15, resizeVector(Q, nUnique));
	  SET_VECTOR_ELT(ANS, 16, resizeVector(Rintercept, nUnique));
	}	  

	PutRNGstate();
	UNPROTECT(nProtected);
	return(ANS);
}

