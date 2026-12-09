// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"


// [[register]]
SEXP amcmc_grow(SEXP Y, SEXP X, SEXP Rweights, SEXP Rprobinit, SEXP RnModels,
              SEXP incint, SEXP Ralpha, SEXP method, SEXP modelprior, SEXP Rupdate,
              SEXP Rbestmodel, SEXP plocal, SEXP BURNIN_Iterations,
              SEXP MCMC_Iterations, SEXP LAMBDA, SEXP DELTA,
              SEXP Rthin, SEXP Rparents, SEXP Rpivot, SEXP Rtol, SEXP RIS, SEXP Rexpand, SEXP RnModelsMax,
              SEXP TRAIN_Iterations, SEXP Rdrop)
{
  /* the local MCMC: a burnin, whose models are kept but not counted, then
     the training iterations, which estimate the proposal; then the
     MCMC_Iterations of AMCMC */
  int burn = INTEGER(BURNIN_Iterations)[0], ntrain = INTEGER(TRAIN_Iterations)[0];
  int Bt = burn + ntrain;

  int nModels0 = INTEGER(RnModels)[0];  // initial guess on number of models to return
  int nModels = initial_nModels(nModels0);
  int nModelsMax = INTEGER(RnModelsMax)[0];  // maximum number of unique models to store
  int *counts;
  
  double expand = REAL(Rexpand)[0]; // increase to grow vectors 
  
 // Rprintf("running AMCMC_GROWABLE with %d\n", nModels0);
  
  // allocate return objects
  int nProtected = 0;
  
  SEXP ANS = PROTECT(allocVector(VECSXP, 20)); ++nProtected;
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 20)); ++nProtected;
  
  SEXP Rprobs = duplicate(Rprobinit); 
  SET_VECTOR_ELT(ANS, 0, Rprobs);
  SET_STRING_ELT(ANS_names, 0, mkChar("probne0"));
  
  SEXP modelspace = allocVector(VECSXP, nModels); 
  SET_VECTOR_ELT(ANS, 1, modelspace);
  SET_STRING_ELT(ANS_names, 1, mkChar("which"));
  
  SEXP Rlogmarg = allocVector(REALSXP, nModels); 
  memset(REAL(Rlogmarg), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 2, Rlogmarg);
  SET_STRING_ELT(ANS_names, 2, mkChar("logmarg"));
  
  SEXP modelprobs = allocVector(REALSXP, nModels);  
  memset(REAL(modelprobs), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 3, modelprobs);
  SET_STRING_ELT(ANS_names, 3, mkChar("postprobs"));
  
  SEXP priorprobs = allocVector(REALSXP, nModels); 
  for (int i_ = 0; i_ < nModels; i_++) REAL(priorprobs)[i_] = R_NegInf;  /* log prior: -Inf (probability 0) for slots not filled */
  SET_VECTOR_ELT(ANS, 4, priorprobs);
  SET_STRING_ELT(ANS_names, 4, mkChar("priorprobs"));
  
  SEXP sampleprobs = allocVector(REALSXP, nModels); 
  memset(REAL(sampleprobs), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 5, sampleprobs);
  SET_STRING_ELT(ANS_names, 5, mkChar("sampleprobs"));
  
  SEXP mse = allocVector(REALSXP, nModels); 
  memset(REAL(mse), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 6, mse);
  SET_STRING_ELT(ANS_names, 6, mkChar("mse"));
  
  SEXP beta = allocVector(VECSXP, nModels); 
  SET_VECTOR_ELT(ANS, 7, beta);
  SET_STRING_ELT(ANS_names, 7, mkChar("mle"));
  
  SEXP se = allocVector(VECSXP, nModels);
  SET_VECTOR_ELT(ANS, 8, se);
  SET_STRING_ELT(ANS_names, 8, mkChar("mle.se"));
  
  SEXP shrinkage = allocVector(REALSXP, nModels); 
  memset(REAL(shrinkage), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 9, shrinkage);
  SET_STRING_ELT(ANS_names, 9, mkChar("shrinkage"));
  
  SEXP modeldim =  allocVector(INTSXP, nModels); 
  memset(INTEGER(modeldim), 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 10, modeldim);
  SET_STRING_ELT(ANS_names, 10, mkChar("size"));
  
  SEXP R2 = allocVector(REALSXP, nModels); 
  memset(REAL(R2), 0.0, sizeof(double) *nModels);
  SET_VECTOR_ELT(ANS, 11, R2);
  SET_STRING_ELT(ANS_names, 11, mkChar("R2"));
  
  SEXP rank = allocVector(INTSXP, nModels); 
  memset(INTEGER(rank), 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 12, rank);
  SET_STRING_ELT(ANS_names, 12, mkChar("rank"));
  
  SEXP Rcounts =  allocVector(INTSXP, nModels); 
  counts = INTEGER(Rcounts);
  memset(counts, 0, nModels * sizeof(int));
  SET_VECTOR_ELT(ANS, 13, Rcounts);
  SET_STRING_ELT(ANS_names, 13, mkChar("freq"));
  
  SEXP MCMCprobs= duplicate(Rprobinit);
  SET_VECTOR_ELT(ANS, 14, MCMCprobs);
  SET_STRING_ELT(ANS_names, 14, mkChar("probne0.MCMC"));
  
  SEXP NumUnique = allocVector(INTSXP, 1); 
  SET_VECTOR_ELT(ANS, 15, NumUnique);
  SET_STRING_ELT(ANS_names, 15, mkChar("n.Unique"));
  /* set at the end: the estimators of importance sampling (see
     compute_FPS_estimates()) */
  SET_STRING_ELT(ANS_names, 16, mkChar("postprobs.bma"));
  SET_STRING_ELT(ANS_names, 17, mkChar("logC"));
  SET_STRING_ELT(ANS_names, 18, mkChar("missing.mass"));
  SET_STRING_ELT(ANS_names, 19, mkChar("Pq"));

  
  setAttrib(ANS, R_NamesSymbol, ANS_names);
  
 // Rprintf("Done Allocating Space for %d Models AMCMC\n", nModels) ;
  
  int pivot = LOGICAL(Rpivot)[0];
  double tol = REAL(Rtol)[0];
  
	SEXP RXwork = PROTECT(duplicate(X)); nProtected++;
	SEXP RYwork = PROTECT(duplicate(Y)); nProtected++;
	
	// Rprintf("Allocating Space for %d Models AMCMC\n", nModels) ;
	double *Xwork, *Ywork,*wts, *probs, shrinkage_m,
		mse_m, MH=0.0, logprior_m = 0.0,
		R2_m, RSquareFull, logmarg_m, postold, postnew;

	double *SSgam, *Cov, *priorCov, *marg_probs, one=1.0, wt = 1.0;
	int i,j, m, n, pmodel_old, *model_m, *bestmodel, rank_m;
	int mcurrent, n_sure, inc=1;
	int print = 1;
  /* 0 for the independent Metropolis-Hastings sampler; otherwise importance
     sampling with the estimator 1 HT, 2 HH, 4 - 7 BFPS (see
     compute_FPS_estimates()) */
  int estimator = INTEGER(RIS)[0];
  bool IS = estimator > 0;
  /* sums over the draws after burnin of the conditional probabilities of
     the proposal, whose means estimate its marginals P_q(gamma_j = 1);
     allocated before the sampling after burnin */
  double *Pq = NULL;
  
//	Rprintf("AMCMC\n") ;
	
	//get dimsensions of all variables
	int nobs = LENGTH(Y);
	int p = INTEGER(getAttrib(X,R_DimSymbol))[1];
	double lambda=REAL(LAMBDA)[0];
	double delta = REAL(DELTA)[0];
	double alpha = REAL(Ralpha)[0];
	int thin = INTEGER(Rthin)[0];

  
  
	Ywork = REAL(RYwork);
	Xwork = REAL(RXwork);
	wts = REAL(Rweights);


	double *XtXwork, *XtYwork,*XtX, *XtY, yty,SSY;
	PrecomputeData(Xwork, Ywork, wts, &XtXwork, &XtYwork, &XtX, &XtY, &yty, &SSY, p, nobs);


	struct Var *vars = (struct Var *) R_alloc(p, sizeof(struct Var)); // Info about the model variables.
	probs =  REAL(Rprobs);
	n = sortvars(vars, probs, p);
	
	for (i =n; i <p; i++) REAL(MCMCprobs)[vars[i].index] = probs[vars[i].index];
	for (i =0; i <n; i++) REAL(MCMCprobs)[vars[i].index] = 0.0;
	
	int noInclusionIs1 = no_prior_inclusion_is_1(p, probs);

	if (lambda == 0.0) {
	  lambda = (double) n + 2.0; // default vague df see Hoff page 110 
	}

	//  allocate working model and fill in the sure things
	int *model = ivecalloc(p);
	memset(model, 0, p * sizeof(int));

	for (i = n, n_sure = 0; i < p; i++)  {
		model[vars[i].index] = (int) vars[i].prob;
		if (model[vars[i].index] == 1) ++n_sure;
	}

	SEXP Rse_m = NULL, Rcoef_m = NULL, Rmodel_m=NULL;
	RSquareFull = CalculateRSquareFull(XtY, XtX, XtXwork, XtYwork, Rcoef_m, Rse_m, p, nobs, yty, SSY);

	
	/* create gamma gamma' matrix */
	SSgam  = (double *) R_alloc(n * n, sizeof(double));
	Cov  = (double *) R_alloc(n * n, sizeof(double));
	priorCov  = (double *) R_alloc(n * n, sizeof(double));
	marg_probs = (double *) R_alloc(n, sizeof(double));
	
	memset(SSgam, 0.0, n*n*sizeof(double));
	memset(Cov, 0.0, n*n*sizeof(double));
	memset(priorCov, 0.0, n*n*sizeof(double));
	memset(marg_probs, 0.0, n*sizeof(double));
	
	for (j=0; j < n; j++) {
	  for (i = 0; i < n; i++) {
	    // set SS_0 = .5 * .5 * (lambda - n - 1) as prior SS under Wishart
	    // vague lambda = n + 2. Hoff p. 110
	    if (j == i)  priorCov[j*n + i] = 0.25*(lambda - (double) n - 1.0);   
	  }
	}
	
	GetRNGstate();

	NODEPTR tree, branch;
	tree = make_node(-1.0);
	//  Rprintf("For m=0, Initialize Tree with initial Model\n");

	m = 0;
	bestmodel = INTEGER(Rbestmodel);
	INTEGER(modeldim)[m] = n_sure;

	// Rprintf("Create Tree\n");
	branch = tree;
	CreateTree(branch, vars, bestmodel, model, n, m, modeldim, Rparents);

	int pmodel = INTEGER(modeldim)[m];
	PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
	memset(INTEGER(Rmodel_m), 0, pmodel * sizeof(int));
	PROTECT(Rcoef_m = NEW_NUMERIC(pmodel));
	PROTECT(Rse_m = NEW_NUMERIC(pmodel));

	model_m = GetModel_m(Rmodel_m, model, p);
	//evaluate logmarg_m and shrinkage

	R2_m = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pmodel,
                 p, nobs, m, &mse_m, &rank_m, pivot, tol);
	INTEGER(rank)[0] = rank_m;

	gexpectations(p, rank_m, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY, &logmarg_m,
               &shrinkage_m);


	logprior_m  = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
	if (logprior_m == R_NegInf)  error("initial model has 0 prior probabilty\n");
	SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
              Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,	beta, se, modelspace, mse, R2, m);

	int nUnique=0, newmodel=0, nsamples=0;
	double *real_model = vecalloc(n);
	int *modelold = ivecalloc(p);
	int old_loc = 0;
	int new_loc;
	pmodel_old = pmodel;
	nUnique=1;
	INTEGER(Rcounts)[0] = 0;  /* counted when the chain is at it on a kept iteration */
	postold =  REAL(Rlogmarg)[m] + REAL(priorprobs)[m];
	memcpy(modelold, model, sizeof(int)*p);
	m = 0;
	int *varin= ivecalloc(p);
	int *varout= ivecalloc(p);
	double problocal = REAL(plocal)[0];
	
//	Rprintf("using MCMC sampling - initialize\n");
	
	while (m < Bt) {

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

		if (newmodel == 1) {
		  logprior_m = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
		  if (logprior_m == R_NegInf) {
		    MH *= 0.0;
		  }
		  else {
		    new_loc = nUnique;
		    PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
		    PROTECT(Rcoef_m = NEW_NUMERIC(pmodel));
		    PROTECT(Rse_m = NEW_NUMERIC(pmodel));
		    model_m = GetModel_m(Rmodel_m, model, p);

		    R2_m = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pmodel, p, nobs, m, &mse_m,
                      &rank_m, pivot, tol);
		    gexpectations(p, rank_m, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY, &logmarg_m, &shrinkage_m);

		    postnew = logmarg_m + logprior_m;
		    MH *= exp(postnew - postold);
		  }}
		else {
		  new_loc = branch->where;
		  postnew =  REAL(Rlogmarg)[new_loc] +
		             REAL(priorprobs)[new_loc];
		  MH *=  exp(postnew - postold);
		}

		//    Rprintf("MH new %lf old %lf\n", postnew, postold);
		if (unif_rand() < MH) {
		  if (newmodel == 1) {
		    if (m < burn || ((m - burn) % thin) == 0 )  {

		    new_loc = nUnique;
		    insert_model_tree(tree, vars, n, model, nUnique);
		    INTEGER(modeldim)[nUnique] = pmodel;
		    INTEGER(rank)[nUnique] = rank_m;
		    INTEGER(Rcounts)[nUnique] = 0;
        
		    //record model data
//		    SetModel2(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs, nUnique);
		    SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                    Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,	beta, se, modelspace, mse, R2,nUnique);

		    ++nUnique;
		    }
		    else {
          /* thinned out: stored if the chain is still at it when it is
             counted (below) */
          UNPROTECT(3);
          new_loc = -1;
        }
		  }

		  old_loc = new_loc;
		  postold = postnew;
		  pmodel_old = pmodel;
		  memcpy(modelold, model, sizeof(int)*p);

		} else  {
		  if (newmodel == 1 && R_FINITE(logprior_m)) UNPROTECT(3);
		}

		if ( m >= burn && ((m - burn) % thin) == 0) {

		  if (old_loc < 0) {
		    /* the chain is at a model accepted on an iteration that was thinned
		       out: store it now, so that its count is not lost */
		    PROTECT(Rmodel_m = allocVector(INTSXP, pmodel_old));
		    PROTECT(Rcoef_m = NEW_NUMERIC(pmodel_old));
		    PROTECT(Rse_m = NEW_NUMERIC(pmodel_old));
		    model_m = GetModel_m(Rmodel_m, modelold, p);
		    R2_m = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY,
		                    pmodel_old, p, nobs, m, &mse_m, &rank_m, pivot, tol);
		    gexpectations(p, rank_m, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY,
		                  &logmarg_m, &shrinkage_m);
		    logprior_m = compute_prior_probs(modelold, pmodel_old, p, modelprior, noInclusionIs1);
		    insert_model_tree(tree, vars, n, modelold, nUnique);
		    INTEGER(modeldim)[nUnique] = pmodel_old;
		    INTEGER(rank)[nUnique] = rank_m;
		    INTEGER(Rcounts)[nUnique] = 0;
		    SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
		                Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m, beta, se, modelspace, mse, R2, nUnique);
		    old_loc = nUnique;
		    ++nUnique;
		  }
		  INTEGER(Rcounts)[old_loc] += 1;

		  for (i = 0; i < n; i++) {
		    // store in tree order //
        real_model[i] = (double) modelold[vars[i].index];
		    REAL(MCMCprobs)[vars[i].index] += (double) modelold[vars[i].index];
		  }
		  
		  // Update SSgam = gamma gamma^T + SSgam 
		  // use Upper Triangular
		  F77_NAME(dsyr)("U", &n,  &one, &real_model[0], &inc,  &SSgam[0], &n FCONE);
		  nsamples++;
		}
		if (nUnique >= nModels && m < Bt + 1){
		  // expand nModels and grow result vectors
		  nModels = grow_nModels(nModels, expand, nModelsMax, nUnique,
		                        INTEGER(MCMC_Iterations)[0] + Bt - m - 1);
		  
		  // Rprintf("Grow vectors:  Number of unique models %d; nModels is now %d\n", nUnique, nModels); // Need to use growable vector here
		  
		  modelspace = resizeVector(modelspace, nModels);
		  SET_VECTOR_ELT(ANS, 1, modelspace);
		  
		  Rlogmarg = resizeVector(Rlogmarg, nModels);
		  SET_VECTOR_ELT(ANS, 2, Rlogmarg);
		  
		  modelprobs = resizeVector(modelprobs, nModels);
		  SET_VECTOR_ELT(ANS, 3, modelprobs);
		  
		  priorprobs = 	resizeVector(priorprobs, nModels);
		  SET_VECTOR_ELT(ANS, 4, priorprobs);
		  
		  sampleprobs = resizeVector(sampleprobs, nModels);
		  SET_VECTOR_ELT(ANS, 5, sampleprobs);
		  
		  mse = resizeVector(mse, nModels);
		  SET_VECTOR_ELT(ANS, 6, mse);
		  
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
		  
		  rank = resizeVector(rank, nModels);
		  SET_VECTOR_ELT(ANS, 12, rank);
		  
		  Rcounts = resizeVector(Rcounts, nModels);
		  SET_VECTOR_ELT(ANS, 13, Rcounts);
		}
		
		m++;
	}
	
	// Compute marginal probabilities  
	mcurrent = nUnique;
	compute_modelprobs(modelprobs, Rlogmarg, priorprobs,mcurrent);
	compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);        
	for (i = 0; i < n; i++) {
	  marg_probs[i] = wt*(REAL(MCMCprobs)[vars[i].index]/ (double) nsamples) + 
	    (1.0 - wt)* probs[vars[i].index];
	}	
	print=0;
	update_Cov(Cov, priorCov, SSgam, marg_probs, lambda, n, nsamples, print);

	/* the local MCMC (burnin and training) is not counted in the frequencies of the models or of the variables */
	for (i = 0; i < n; i++) REAL(MCMCprobs)[vars[i].index] = 0.0;
	for (i = 0; i < nUnique; i++) INTEGER(Rcounts)[i] = 0;
	nsamples = 0;
	
	// Global-Proposal
	// Initialize post old proposal
	double pigammaold = 0.0, pigammanew= 0.0;
	for (i = 0; i < n; i++) {
	  if (modelold[vars[i].index] == 1 ){	
	    real_model[i] = 1.0;
	    pigammaold += log(cond_prob(real_model,i, n, marg_probs,Cov, delta));
	  }
	  else {
	    real_model[i] = 0.0;
	    pigammaold += log1p(-cond_prob(real_model,i, n, marg_probs,Cov, delta));
	  }
	}
	/* pigammaold and pigammanew are log q, as q underflows for large p */
	
	/* update_tree_AMC(modelspace, tree, modeldim, vars, k,p,n,mcurrent, model, real_model, 
	                marg_probs, Cov, delta, NULL);
	*/
  // now use AMCMC
  
  // Rprintf("Now start AMCMC with %d nUnique models out of %d at it %d\n", nUnique, nModels, m);
  Pq = (double *) R_alloc(p, sizeof(double));
  memset(Pq, 0, p * sizeof(double));
  if (IS) thin = 1; // no need to thin
  
  while (m < (Bt + INTEGER(MCMC_Iterations)[0])) {
    
    memcpy(model, modelold, sizeof(int)*p);
    pmodel =  n_sure;
    branch = tree;
    
    pigammanew = GetNextModel_AMC(vars, model, n, m, modeldim, Rparents, 
                     real_model, marg_probs, Cov, delta, Pq);
    if (print == 1) Rprintf("pigammanew %lf\n", pigammanew);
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
    
    MH = 1.0;   // if using IS set MH to 1 to alwas accept
    if (newmodel == 1) {
      logprior_m = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
      if (logprior_m == R_NegInf || !R_FINITE(pigammanew)) {
        MH = 0.0;
      }
      else {
        new_loc = nUnique;
        PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
        PROTECT(Rcoef_m = NEW_NUMERIC(pmodel));
        PROTECT(Rse_m = NEW_NUMERIC(pmodel));
        model_m = GetModel_m(Rmodel_m, model, p);
        
        R2_m = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pmodel, p, nobs, m, &mse_m,
                        &rank_m, pivot, tol);
        gexpectations(p, rank_m, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY, &logmarg_m, &shrinkage_m);
        
        postnew = logmarg_m + logprior_m;
        if (!IS) MH = exp(postnew - postold + pigammaold - pigammanew);
      }}
    else {
      new_loc = branch->where;
      postnew =  REAL(Rlogmarg)[new_loc] +
        REAL(priorprobs)[new_loc];
      if (!IS) MH =  exp(postnew - postold + pigammaold - pigammanew);
    }
    
    if (print == 1) Rprintf("MH new %lf old %lf\n", postnew, postold);
    if (unif_rand() < MH) {
      if (newmodel == 1) {
        if ((m % thin) == 0 )  {
          
          new_loc = nUnique;
          insert_model_tree(tree, vars, n, model, nUnique);
          INTEGER(modeldim)[nUnique] = pmodel;
          INTEGER(rank)[nUnique] = rank_m;
          INTEGER(Rcounts)[nUnique] = 0;
          
          SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                      Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,	beta, se, modelspace, mse, R2,nUnique);
          
          ++nUnique;
        }
        else {
          /* thinned out: stored if the chain is still at it when it is
             counted (below) */
          UNPROTECT(3);
          new_loc = -1;
        }
      }
      
      old_loc = new_loc;
      postold = postnew;
      pigammaold = pigammanew;
      pmodel_old = pmodel;
      memcpy(modelold, model, sizeof(int)*p);
      
    } else  {
      if (newmodel == 1 && R_FINITE(logprior_m) && R_FINITE(pigammanew)) UNPROTECT(3);
    }
    
    if ( (m % thin) == 0) {
      
      if (old_loc < 0) {
        /* the chain is at a model accepted on an iteration that was thinned
           out: store it now, so that its count is not lost */
        PROTECT(Rmodel_m = allocVector(INTSXP, pmodel_old));
        PROTECT(Rcoef_m = NEW_NUMERIC(pmodel_old));
        PROTECT(Rse_m = NEW_NUMERIC(pmodel_old));
        model_m = GetModel_m(Rmodel_m, modelold, p);
        R2_m = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY,
                        pmodel_old, p, nobs, m, &mse_m, &rank_m, pivot, tol);
        gexpectations(p, rank_m, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY,
                      &logmarg_m, &shrinkage_m);
        logprior_m = compute_prior_probs(modelold, pmodel_old, p, modelprior, noInclusionIs1);
        insert_model_tree(tree, vars, n, modelold, nUnique);
        INTEGER(modeldim)[nUnique] = pmodel_old;
        INTEGER(rank)[nUnique] = rank_m;
        INTEGER(Rcounts)[nUnique] = 0;
        SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                    Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m, beta, se, modelspace, mse, R2, nUnique);
        old_loc = nUnique;
        ++nUnique;
      }
      INTEGER(Rcounts)[old_loc] += 1;
      REAL(sampleprobs)[old_loc] = pigammaold;
      for (i = 0; i < n; i++) {
        real_model[i] = (double) modelold[vars[i].index];
        REAL(MCMCprobs)[vars[i].index] += (double) modelold[vars[i].index];
      }
      nsamples++;
    }
    
    if (nUnique >= nModels && m < (INTEGER(MCMC_Iterations)[0] + Bt + 1)){
      // expand nModels and grow result vectors
      nModels = grow_nModels(nModels, expand, nModelsMax, nUnique,
                             INTEGER(MCMC_Iterations)[0] + Bt - m - 1);
      
      // Rprintf("Grow vectors:  Number of unique models %d; nModels is now %d\n", nUnique, nModels); // Need to use growable vector here
      
      modelspace = resizeVector(modelspace, nModels);
      SET_VECTOR_ELT(ANS, 1, modelspace);
      
      Rlogmarg = resizeVector(Rlogmarg, nModels);
      SET_VECTOR_ELT(ANS, 2, Rlogmarg);
      
      modelprobs = resizeVector(modelprobs, nModels);
      SET_VECTOR_ELT(ANS, 3, modelprobs);
      
      priorprobs = 	resizeVector(priorprobs, nModels);
      SET_VECTOR_ELT(ANS, 4, priorprobs);
      
      sampleprobs = resizeVector(sampleprobs, nModels);
      SET_VECTOR_ELT(ANS, 5, sampleprobs);
      
      mse = resizeVector(mse, nModels);
      SET_VECTOR_ELT(ANS, 6, mse);
      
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
      
      rank = resizeVector(rank, nModels);
      SET_VECTOR_ELT(ANS, 12, rank);
      
      Rcounts = resizeVector(Rcounts, nModels);
      SET_VECTOR_ELT(ANS, 13, Rcounts);
    }
    
    m++;
  }
	// Now wrap up

	// Compute MCMC inclusion probabilities
	for (i = 0; i < n; i++) {
		if (nsamples > 0) REAL(MCMCprobs)[vars[i].index] /= (double) nsamples;
	}

	/* sampleprobs holds log q for the models counted after burnin (all of
	   the models drawn with importance sampling); the others were not drawn
	   from the proposal */
	for (i = 0; i < nUnique; i++) {
	  if (INTEGER(Rcounts)[i] == 0) REAL(sampleprobs)[i] = R_NegInf;
	}
	/* keep.first.stage = FALSE: the models visited only in the local MCMC
	   (burnin and training; their counts are 0) are left out of the
	   estimates (probability 0) and dropped in bas.lm(); a model of the
	   local MCMC visited again by AMCMC is kept */
	if (INTEGER(Rdrop)[0]) {
	  for (i = 0; i < nUnique; i++) {
	    if (INTEGER(Rcounts)[i] == 0) REAL(priorprobs)[i] = R_NegInf;
	  }
	}
	// Compute marginal probabilities
	mcurrent = nUnique;
  SEXP Rbma = R_NilValue, RlogC = R_NilValue, Rmissing = R_NilValue,
    RPq = R_NilValue;
  if (IS && (INTEGER(MCMC_Iterations)[0] > 0)) {
    double T = (double) INTEGER(MCMC_Iterations)[0];
    RPq = PROTECT(allocVector(REALSXP, p)); ++nProtected;
    for (i = 0; i < n; i++) REAL(RPq)[vars[i].index] = Pq[vars[i].index] / T;
    /* the variables not sampled are always in or always out */
    for (i = n; i < p; i++) REAL(RPq)[vars[i].index] = (double) model[vars[i].index];
    RlogC = PROTECT(allocVector(REALSXP, 1)); ++nProtected;
    Rmissing = PROTECT(allocVector(REALSXP, 1)); ++nProtected;
    double *bmaw = NULL;
    if (estimator >= 4) {
      Rbma = PROTECT(allocVector(REALSXP, nUnique)); ++nProtected;
      bmaw = REAL(Rbma);
    }
    compute_FPS_estimates(estimator, modelspace, modeldim, Rlogmarg, priorprobs,
                          REAL(sampleprobs), INTEGER(Rcounts), mcurrent, p, T,
                          REAL(RPq), REAL(modelprobs), bmaw, probs,
                          REAL(RlogC), REAL(Rmissing));
  } else {
    compute_modelprobs(modelprobs, Rlogmarg, priorprobs,mcurrent);
    compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);
  }
  SET_VECTOR_ELT(ANS, 16, Rbma);
  SET_VECTOR_ELT(ANS, 17, RlogC);
  SET_VECTOR_ELT(ANS, 18, Rmissing);
  SET_VECTOR_ELT(ANS, 19, RPq);
	/* returned as probabilities (0 for models not drawn, or q < 1e-308) */
	for (i = 0; i < nUnique; i++) REAL(sampleprobs)[i] = exp(REAL(sampleprobs)[i]);

	INTEGER(NumUnique)[0] = nUnique;
	SET_VECTOR_ELT(ANS, 0, Rprobs);
	
//	Rprintf("Decreasing nModels %d to number of unique models accepted %d \n", nModels, nUnique);
	if (nUnique < nModels) {
	  SET_VECTOR_ELT(ANS, 1, resizeVector(modelspace, nUnique));
	  SET_VECTOR_ELT(ANS, 2, resizeVector(Rlogmarg, nUnique));
	  SET_VECTOR_ELT(ANS, 3, resizeVector(modelprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 4, resizeVector(priorprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 5, resizeVector(sampleprobs, nUnique));
	  SET_VECTOR_ELT(ANS, 6, resizeVector(mse, nUnique));
	  SET_VECTOR_ELT(ANS, 7, resizeVector(beta, nUnique));
	  SET_VECTOR_ELT(ANS, 8, resizeVector(se, nUnique));
	  SET_VECTOR_ELT(ANS, 9, resizeVector(shrinkage, nUnique));
	  SET_VECTOR_ELT(ANS, 10, resizeVector(modeldim, nUnique));
	  SET_VECTOR_ELT(ANS, 11, resizeVector(R2, nUnique));
	  SET_VECTOR_ELT(ANS, 12, resizeVector(rank, nUnique));
	  SET_VECTOR_ELT(ANS, 13, resizeVector(Rcounts, nUnique));
	}	 


	PutRNGstate();
    UNPROTECT(nProtected);
    //	Rprintf("Return\n");
	return(ANS);
}

