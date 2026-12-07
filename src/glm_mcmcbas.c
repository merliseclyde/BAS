// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

// [[register]]
SEXP glm_mcmcbas(SEXP Y, SEXP X, SEXP Roffset, SEXP Rweights,
		             SEXP Rprobinit, SEXP Rmodeldim,
		             SEXP modelprior, SEXP betaprior, SEXP Rbestmodel, SEXP plocal,
		             SEXP BURNIN_Iterations, SEXP MCMC_Iterations,
		             SEXP family, SEXP Rcontrol,
		             SEXP Rupdate, SEXP Rlaplace, SEXP Rparents, SEXP RcacheMB)
{
  
 // Rprintf("Starting MCMC +BAS\n");
	int nProtected = 0;
	int nModels=LENGTH(Rmodeldim);

	SEXP ANS = PROTECT(allocVector(VECSXP, 17)); ++nProtected;
	SEXP ANS_names = PROTECT(allocVector(STRSXP, 17)); ++nProtected;
	
	SEXP Rprobs = PROTECT(duplicate(Rprobinit)); ++nProtected;
	SEXP MCMCprobs= PROTECT(duplicate(Rprobinit)); ++nProtected;
	
	SEXP R2 = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP shrinkage = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP modelspace = PROTECT(allocVector(VECSXP, nModels)); ++nProtected;
	SEXP modeldim =  PROTECT(duplicate(Rmodeldim)); ++nProtected;
	SEXP counts =  PROTECT(duplicate(Rmodeldim)); ++nProtected;
	SEXP beta = PROTECT(allocVector(VECSXP, nModels)); ++nProtected;
	SEXP se = PROTECT(allocVector(VECSXP, nModels)); ++nProtected;
	SEXP deviance = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP modelprobs = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP priorprobs = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP logmarg = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP sampleprobs = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP Q = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	SEXP Rintercept = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;

	SEXP NumUnique = PROTECT(allocVector(INTSXP, 1)); ++nProtected;

	/* initialize variables */
	
	memset(REAL(modelprobs), 0.0, sizeof(double) *nModels);
	for (int i_ = 0; i_ < nModels; i_++) REAL(priorprobs)[i_] = R_NegInf;  /* log prior: -Inf (probability 0) for slots not filled */
	memset(REAL(shrinkage), 0.0, sizeof(double) *nModels);
	memset(REAL(logmarg), 0.0, sizeof(double) *nModels);
	memset(REAL(sampleprobs), 0.0, sizeof(double) *nModels);
	memset(REAL(R2), 0.0, sizeof(double) *nModels);
	

	double *probs, MH=0.0, logprior_m = 0.0,shrinkage_m, logmargy, postold, postnew;
	int i, m, n, pmodel_old, *bestmodel;
	int mcurrent, n_sure;

	glmstptr *glmfamily;
	glmfamily = make_glmfamily_structure(family);

	betapriorptr *betapriorfamily;
	betapriorfamily = make_betaprior_structure(betaprior, family);


	//get dimsensions of all variables
	int p = INTEGER(getAttrib(X,R_DimSymbol))[1];
	int update = INTEGER(Rupdate)[0];
	double eps = DBL_EPSILON;

	struct Var *vars = (struct Var *) R_alloc(p, sizeof(struct Var)); // Info about the model variables.
	probs =  REAL(Rprobs);
	n = sortvars(vars, probs, p);
	/* parents before the terms that require them (force.heredity) */
	order_for_heredity(vars, n, Rparents);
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

	NODEPTR tree, branch;
	tree = make_node(-1.0);
	//  ("For m=0, Initialize Tree with initial Model\n");

	m = 0;
	bestmodel = INTEGER(Rbestmodel);
	INTEGER(modeldim)[m] = n_sure;

	// ("Create Tree\n");
	branch = tree;
	CreateTree(branch, vars, bestmodel, model, n, m, modeldim, Rparents);
	int pmodel = INTEGER(modeldim)[m];
	SEXP Rmodel_m =	PROTECT(allocVector(INTSXP,pmodel));
	GetModel_m(Rmodel_m, model, p);
	//evaluate logmargy and shrinkage
	SEXP glm_fit = PROTECT(glm_FitModel(X, Y, Rmodel_m, Roffset, Rweights,
					    glmfamily, Rcontrol, Rlaplace,
					    betapriorfamily));
	logprior_m  = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);

//	logmargy = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
//	shrinkage_m = REAL(getListElement(getListElement(glm_fit, "lpy"),  "shrinkage"))[0];
//	SetModel2(logmargy, shrinkage_m, logprior_m, sampleprobs, logmarg, shrinkage, priorprobs, m);
//	SetModel1(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q, Rintercept, m);
	SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,Rintercept, 
              logprior_m, sampleprobs, logmarg, shrinkage, priorprobs,m);
	/* SetModel_glm unprotects Rmodel_m and glm_fit */

	int nUnique=0, newmodel=0;
	double *real_model = vecalloc(n);
	int *modelold = ivecalloc(p);
	int old_loc = 0;
	int new_loc;
	pmodel_old = pmodel;
	nUnique=1;
	INTEGER(counts)[0] = 0;  /* counted when the chain is at it, as the others */
	postold =  REAL(logmarg)[m] + REAL(priorprobs)[m];
	memcpy(modelold, model, sizeof(int)*p);
	m = 0;
	int *varin= ivecalloc(p);
	int *varout= ivecalloc(p);
	double problocal = REAL(plocal)[0];
	/* models fit but not stored in the MCMC phase, so that they are not
	   refit when proposed again (model_cache.c) */
	model_cache *cache = model_cache_create(n, REAL(RcacheMB)[0]);
	int fitted, stored, cwhere;


 	while (nUnique <  nModels && m < INTEGER(BURNIN_Iterations)[0]) {
		memcpy(model, modelold, sizeof(int)*p);
		pmodel =  n_sure;

		MH = GetNextModelCandidate(pmodel_old, n, n_sure, model, vars, problocal,
                             varin, varout, Rparents);

		branch = tree;
		newmodel= 0;
		for (i = 0; i< n; i++) {
			int bit =  model[vars[i].index];
			if (bit == 1) {
				if (branch->one != NULL) branch = branch->one;
				else newmodel = 1;
			} else {
				if (branch->zero != NULL)  branch = branch->zero;
				else newmodel = 1;
			}
			pmodel  += bit;
		}

		if (!has_heredity(Rparents) && (pmodel == n_sure || pmodel == n + n_sure)) {
			MH = 1.0/(1.0 - problocal);
		}
		fitted = 0; stored = 0;
		if (newmodel == 1) {
		  new_loc = nUnique;
		  logprior_m = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
		  if (!model_cache_lookup(cache, model, vars, &logmargy, &cwhere)) {
		    PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
		    GetModel_m(Rmodel_m, model, p);
		    glm_fit = PROTECT(glm_FitModel(X, Y, Rmodel_m, Roffset, Rweights,
		                                   glmfamily, Rcontrol, Rlaplace,
		                                   betapriorfamily));
		    fitted = 1;
		    logmargy = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
		    shrinkage_m = REAL(getListElement(getListElement(glm_fit, "lpy"),
		                                      "shrinkage"))[0];
		  }
		  postnew = logmargy + logprior_m;
		}
		else {
		  new_loc = branch->where;
		  postnew =  REAL(logmarg)[new_loc] + REAL(priorprobs)[new_loc];
		}

		MH *= exp(postnew - postold);
		if (unif_rand() < MH) {
		  if (newmodel == 1)  {
		    if (!fitted) {
		      /* from the cache: refit for the coefficients etc. */
		      PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
		      GetModel_m(Rmodel_m, model, p);
		      glm_fit = PROTECT(glm_FitModel(X, Y, Rmodel_m, Roffset, Rweights,
		                                     glmfamily, Rcontrol, Rlaplace,
		                                     betapriorfamily));
		      fitted = 1;
		      logmargy = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
		      shrinkage_m = REAL(getListElement(getListElement(glm_fit, "lpy"),
		                                        "shrinkage"))[0];
		    }
		    new_loc = nUnique;
		    insert_model_tree(tree, vars, n, model, nUnique);
		    INTEGER(modeldim)[nUnique] = pmodel;
		    SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,Rintercept, 
                   logprior_m, sampleprobs, logmarg, shrinkage, priorprobs, nUnique);
		    stored = 1;
		    ++nUnique;
		  }
		  old_loc = new_loc;
		  postold = postnew;
		  pmodel_old = pmodel;
		  memcpy(modelold, model, sizeof(int)*p);
		} else  {
		  if (newmodel == 1 && fitted) {
		    model_cache_insert(cache, model, vars, logmargy);
		  }
		}
		/* SetModel_glm unprotects a stored fit; release any other */
		if (fitted && !stored) UNPROTECT(2);
		INTEGER(counts)[old_loc] += 1;
		for (i = 0; i < n; i++) {
		  // store in opposite order so nth variable is first
		  real_model[n-1-i] = (double) modelold[vars[i].index];
		  REAL(MCMCprobs)[vars[i].index] += (double) modelold[vars[i].index];
		}
		m++;
	}

	for (i = 0; i < n; i++) {
		REAL(MCMCprobs)[vars[i].index] /= (double) m;
	}

	// Compute marginal probabilities
	mcurrent = nUnique;
//	Rprintf("NumUnique Models Accepted %d \n", nUnique);

	compute_modelprobs(modelprobs, logmarg, priorprobs,mcurrent);
	compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);


	INTEGER(NumUnique)[0] = nUnique;

	if (nUnique < nModels) {
		int *modelwork= ivecalloc(p);
		double *pigamma = vecalloc(p);
		memset(pigamma, 0.0, p*sizeof(double));

		update_probs(probs, vars, mcurrent, nModels, p);
		/* update_tree() takes the index of the last model (as in
		   lm_mcmcbas.c), not the number of models; with mcurrent it read
		   the empty slot after the last model as the null model, and
		   crashed when the tree had no path to it (a non-null bestmodel) */
		update_tree(modelspace, tree, modeldim, vars, nModels,p,n,mcurrent - 1, modelwork, Rparents);

 // now sample

		for (m = nUnique;  (m < nModels) && (pigamma[0] < 1.0); m++) {
			for (i = n; i < p; i++)  {
				INTEGER(modeldim)[m]  +=  model[vars[i].index];
			}

			branch = tree;
			GetNextModel_swop(branch, vars, model, n, m, pigamma, problocal, modeldim,
                     bestmodel, Rparents);

			/* Now subtract off the visited probability mass. */
    	branch=tree;
	    Substract_visited_probability_mass(branch, vars, model, n, m, pigamma,eps);

			/* Now get model specific calculations */
    	pmodel = INTEGER(modeldim)[m];
	    PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
	    GetModel_m(Rmodel_m, model, p);

	    glm_fit = PROTECT(glm_FitModel(X, Y, Rmodel_m, Roffset, Rweights,
				       glmfamily, Rcontrol, Rlaplace,
				       betapriorfamily));
	    logprior_m = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
	    logmargy = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
	    shrinkage_m = REAL(getListElement(getListElement(glm_fit, "lpy"),
			    			  "shrinkage"))[0];
//	    SetModel2(logmargy, shrinkage_m, logprior_m, sampleprobs, logmarg, shrinkage, priorprobs, m);
//	    SetModel1(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q, Rintercept, m);
	    SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,Rintercept, 
                   logprior_m, sampleprobs, logmarg, shrinkage, priorprobs,m);
	    /* SetModel_glm unprotects Rmodel_m and glm_fit */

    	REAL(sampleprobs)[m] = pigamma[0];


			//update marginal inclusion probs
	    if (m > 1) {
	      double mod;
	      double rem = modf((double) m/(double) update, &mod);
	      if (rem  == 0.0) {
	        mcurrent = m;
	        compute_modelprobs(modelprobs, logmarg, priorprobs,mcurrent);
	        compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);
	        if (update_probs(probs, vars, mcurrent, nModels, p) == 1) {
	      // ("Updating Model Tree %d \n", m);
	            update_tree(modelspace, tree, modeldim, vars, nModels,p,n,mcurrent, modelwork, Rparents);
	        }
	      }
	    }
		}

	if (m < nModels) {
		  mcurrent = m;  // #nocov 
		  }
	else {mcurrent = nModels;}
	}
	
	// truncate vectors; legacy code from MCMC should not get to following but 
	// keep in case other prior choices create  models with zero probabilities that 
	// need to be dropped and mcurrent < k;  
	// # nocov start
 	if (mcurrent < nModels) {  // legacy code from MCMC should not get here
     error("BAS finished sampling at %d models but expected to reach %d models.\n  Please report an issue on Github\n", 
           mcurrent, nModels) ; 
	}
// # nocov end

	compute_modelprobs(modelprobs, logmarg, priorprobs, mcurrent);
	compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);

	INTEGER(NumUnique)[0] = mcurrent;
	SET_VECTOR_ELT(ANS, 0, Rprobs);
	SET_STRING_ELT(ANS_names, 0, mkChar("probne0"));

	SET_VECTOR_ELT(ANS, 1, modelspace);
	SET_STRING_ELT(ANS_names, 1, mkChar("which"));

	SET_VECTOR_ELT(ANS, 2, logmarg);
	SET_STRING_ELT(ANS_names, 2, mkChar("logmarg"));

	SET_VECTOR_ELT(ANS, 3, modelprobs);
	SET_STRING_ELT(ANS_names, 3, mkChar("postprobs"));

	SET_VECTOR_ELT(ANS, 4, priorprobs);
	SET_STRING_ELT(ANS_names, 4, mkChar("priorprobs"));

	SET_VECTOR_ELT(ANS, 5, sampleprobs);
	SET_STRING_ELT(ANS_names, 5, mkChar("sampleprobs"));

	SET_VECTOR_ELT(ANS, 6, deviance);
	SET_STRING_ELT(ANS_names, 6, mkChar("deviance"));

	SET_VECTOR_ELT(ANS, 7, beta);
	SET_STRING_ELT(ANS_names, 7, mkChar("mle"));

	SET_VECTOR_ELT(ANS, 8, se);
	SET_STRING_ELT(ANS_names, 8, mkChar("mle.se"));

	SET_VECTOR_ELT(ANS, 9, shrinkage);
	SET_STRING_ELT(ANS_names, 9, mkChar("shrinkage"));

	SET_VECTOR_ELT(ANS, 10, modeldim);
	SET_STRING_ELT(ANS_names, 10, mkChar("size"));

	SET_VECTOR_ELT(ANS, 11, R2);
	SET_STRING_ELT(ANS_names, 11, mkChar("R2"));

	SET_VECTOR_ELT(ANS, 12, counts);
	SET_STRING_ELT(ANS_names, 12, mkChar("freq"));

	SET_VECTOR_ELT(ANS, 13, MCMCprobs);
	SET_STRING_ELT(ANS_names, 13, mkChar("probs.MCMC"));

	SET_VECTOR_ELT(ANS, 14, NumUnique);
	SET_STRING_ELT(ANS_names, 14, mkChar("n.Unique"));

	SET_VECTOR_ELT(ANS, 15, Q);
	SET_STRING_ELT(ANS_names, 15, mkChar("Q"));

	SET_VECTOR_ELT(ANS, 16, Rintercept);
	SET_STRING_ELT(ANS_names, 16, mkChar("intercept"));


	setAttrib(ANS, R_NamesSymbol, ANS_names);

	PutRNGstate();
	UNPROTECT(nProtected);
	return(ANS);
}

