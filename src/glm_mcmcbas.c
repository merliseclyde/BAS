// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

/* MCMC+BAS for GLMs: an MCMC stage (a burnin, then train.iterations that
   estimate the sampling probabilities), then sampling without replacement
   from a tree with independent Bernoulli probabilities or, with
   tree.prob = "dependent", the dependent proposal of AMCMC; the estimators
   ("renormalized" or "BFPS") as in lm_mcmcbas.c */

/* fit a model and return the fit, PROTECTed with its model vector (2) */
static SEXP fit_glm_model(SEXP X, SEXP Y, int *model, int pmodel, int p,
                          SEXP Roffset, SEXP Rweights, glmstptr *glmfamily,
                          SEXP Rcontrol, SEXP Rlaplace,
                          betapriorptr *betapriorfamily, SEXP *Rmodel_m)
{
  *Rmodel_m = PROTECT(allocVector(INTSXP, pmodel));
  GetModel_m(*Rmodel_m, model, p);
  SEXP glm_fit = PROTECT(glm_FitModel(X, Y, *Rmodel_m, Roffset, Rweights,
                                      glmfamily, Rcontrol, Rlaplace,
                                      betapriorfamily));
  return glm_fit;
}

static double fit_logmarg(SEXP glm_fit)
{
  return REAL(getListElement(getListElement(glm_fit, "lpy"), "lpY"))[0];
}

// [[register]]
SEXP glm_mcmcbas(SEXP Y, SEXP X, SEXP Roffset, SEXP Rweights,
		             SEXP Rprobinit, SEXP Rmodeldim,
		             SEXP modelprior, SEXP betaprior, SEXP Rbestmodel, SEXP plocal,
		             SEXP BURNIN_Iterations, SEXP TRAIN_Iterations,
		             SEXP family, SEXP Rcontrol,
		             SEXP Rupdate, SEXP Rlaplace, SEXP Rparents, SEXP RcacheMB,
		             SEXP Rthin, SEXP LAMBDA, SEXP DELTA, SEXP RFPS,
		             SEXP Rtreeprob, SEXP Rdrop, SEXP RnStage2)
{
	int nProtected = 0;
	int nModels=LENGTH(Rmodeldim);
	/* keep.first.stage = FALSE (drop): the models of the MCMC stage are not
	   used for the estimates, the MCMC stage keeps at most nModels - nStage2
	   models, and the BAS stage samples nStage2 (n.models) models from a new
	   tree, so that it may draw the models of the MCMC stage again.
	   Otherwise nStage2 = nModels: the BAS stage fills the nModels slots
	   left by the MCMC stage, from the tree without the models visited (as
	   lm_mcmcbas.c) */
	int drop = INTEGER(Rdrop)[0], nStage2 = INTEGER(RnStage2)[0];
	int nCap1 = drop ? nModels - nStage2 : nModels;

	SEXP ANS = PROTECT(allocVector(VECSXP, 21)); ++nProtected;
	SEXP ANS_names = PROTECT(allocVector(STRSXP, 21)); ++nProtected;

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
	memset(INTEGER(modeldim), 0, sizeof(int) *nModels);
	memset(INTEGER(counts), 0, sizeof(int) *nModels);

	double *probs, MH=0.0, logprior_m = 0.0, logmargy = 0.0, postold, postnew;
	int i, m, n, pmodel_old, *bestmodel;
	int mcurrent, n_sure;
	double mod, rem;

	glmstptr *glmfamily;
	glmfamily = make_glmfamily_structure(family);

	betapriorptr *betapriorfamily;
	betapriorfamily = make_betaprior_structure(betaprior, family);


	//get dimsensions of all variables
	int p = INTEGER(getAttrib(X,R_DimSymbol))[1];
	int update = INTEGER(Rupdate)[0];
	int thin = INTEGER(Rthin)[0];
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

	/* tree.prob = "dependent": the probabilities of the tree are those of the
	   dependent proposal of AMCMC, the regressions of each indicator on those
	   before it, estimated from the training iterations of the MCMC stage
	   (as in lm_mcmcbas.c) */
	int dependent = INTEGER(Rtreeprob)[0];
	double lambda = REAL(LAMBDA)[0], delta = REAL(DELTA)[0], one = 1.0;
	int inc = 1;
	double *SSgam = NULL, *SSpool = NULL, *Cov = NULL, *priorCov = NULL,
	  *marg_probs = NULL, *real_model = NULL;
	if (dependent) {
	  if (lambda == 0.0) lambda = (double) n + 2.0;
	  SSgam = (double *) R_alloc(n * n + 1, sizeof(double));
	  SSpool = (double *) R_alloc(n * n + 1, sizeof(double));
	  Cov = (double *) R_alloc(n * n + 1, sizeof(double));
	  priorCov = (double *) R_alloc(n * n + 1, sizeof(double));
	  marg_probs = (double *) R_alloc(n + 1, sizeof(double));
	  real_model = (double *) R_alloc(n + 1, sizeof(double));
	  memset(SSgam, 0, (n * n + 1) * sizeof(double));
	  memset(Cov, 0, (n * n + 1) * sizeof(double));
	  memset(priorCov, 0, (n * n + 1) * sizeof(double));
	  for (i = 0; i < n; i++) priorCov[i * n + i] = 0.25 * (lambda - (double) n - 1.0);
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
	SEXP Rmodel_m;
	SEXP glm_fit = fit_glm_model(X, Y, model, pmodel, p, Roffset, Rweights,
	                             glmfamily, Rcontrol, Rlaplace,
	                             betapriorfamily, &Rmodel_m);
	logprior_m  = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
	/* SetModel_glm stores the log marginal likelihood and shrinkage of the
	   fit, and unprotects Rmodel_m and glm_fit */
	SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,Rintercept,
              logprior_m, sampleprobs, logmarg, shrinkage, priorprobs,m);

	int nUnique=0, newmodel=0;
	int *modelold = ivecalloc(p);
	int *modelwork= ivecalloc(p);
	int old_loc = 0;
	int new_loc;
	pmodel_old = pmodel;
	nUnique=1;
	INTEGER(counts)[0] = 0;  /* counted when the chain is at it on a counted iteration */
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

	/* the MCMC stage: a burnin, whose models are kept but not counted, then
	   the training iterations (train.iterations), counted every thin
	   iterations for the estimates of the inclusion probabilities (and the
	   covariance of the indicators for the dependent tree) from which the
	   BAS stage samples (as in lm_mcmcbas.c) */
	int burn = INTEGER(BURNIN_Iterations)[0], ntrain = INTEGER(TRAIN_Iterations)[0];
	int nsamples = 0;

	/* m - burn: burn + ntrain may overflow */
	while (nUnique <  nCap1 && (m < burn || m - burn < ntrain)) {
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
		    glm_fit = fit_glm_model(X, Y, model, pmodel, p, Roffset, Rweights,
		                            glmfamily, Rcontrol, Rlaplace,
		                            betapriorfamily, &Rmodel_m);
		    fitted = 1;
		    logmargy = fit_logmarg(glm_fit);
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
		    if (m < burn || ((m - burn) % thin) == 0) {
		      if (!fitted) {
		        /* from the cache: refit for the coefficients etc. */
		        glm_fit = fit_glm_model(X, Y, model, pmodel, p, Roffset, Rweights,
		                                glmfamily, Rcontrol, Rlaplace,
		                                betapriorfamily, &Rmodel_m);
		        fitted = 1;
		      }
		      new_loc = nUnique;
		      insert_model_tree(tree, vars, n, model, nUnique);
		      INTEGER(modeldim)[nUnique] = pmodel;
		      SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,Rintercept,
                     logprior_m, sampleprobs, logmarg, shrinkage, priorprobs, nUnique);
		      stored = 1;
		      ++nUnique;
		    } else {
		      /* accepted on an iteration that is thinned out: stored if
		         the chain is still at it when it is counted (below) */
		      if (fitted) model_cache_insert(cache, model, vars, logmargy);
		      new_loc = -1;
		    }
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

		if (m >= burn && ((m - burn) % thin) == 0) {
		  if (old_loc < 0) {
		    /* the chain is at a model accepted on an iteration that was
		       thinned out: store it now, so that its count is not lost
		       (there is room: nothing was stored on this iteration) */
		    glm_fit = fit_glm_model(X, Y, modelold, pmodel_old, p, Roffset,
		                            Rweights, glmfamily, Rcontrol, Rlaplace,
		                            betapriorfamily, &Rmodel_m);
		    logprior_m = compute_prior_probs(modelold, pmodel_old, p, modelprior,
		                                     noInclusionIs1);
		    insert_model_tree(tree, vars, n, modelold, nUnique);
		    INTEGER(modeldim)[nUnique] = pmodel_old;
		    SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,
		                 Rintercept, logprior_m, sampleprobs, logmarg, shrinkage,
		                 priorprobs, nUnique);
		    old_loc = nUnique;
		    ++nUnique;
		  }
		  INTEGER(counts)[old_loc] += 1;
		  for (i = 0; i < n; i++) {
		    REAL(MCMCprobs)[vars[i].index] += (double) modelold[vars[i].index];
		  }
		  if (dependent) {
		    /* SSgam += gamma gamma^T (the indicators in the order of vars) */
		    for (i = 0; i < n; i++) real_model[i] = (double) modelold[vars[i].index];
		    F77_NAME(dsyr)("U", &n, &one, &real_model[0], &inc, &SSgam[0], &n FCONE);
		  }
		  nsamples++;
		}
		m++;
	}

	/* the inclusion probabilities from the training iterations (left at 0
	   when there are none) */
	if (nsamples > 0) {
	  for (i = 0; i < n; i++) {
	    REAL(MCMCprobs)[vars[i].index] /= (double) nsamples;
	  }
	}

	/* the number of models from the MCMC stage: the certainty stratum of
	   BFPS */
	INTEGER(NumUnique)[0] = nUnique;

	compute_modelprobs(modelprobs, logmarg, priorprobs, nUnique);
	compute_margprobs(modelspace, modeldim, modelprobs, probs, nUnique, p);
	mcurrent = nUnique - 1;

	double *pigamma = vecalloc(p);
	memset(pigamma, 0.0, p*sizeof(double));

	if (dependent) {
	  /* the means and covariance of the indicators from the MCMC stage, with
	     the inverse-Wishart shrinkage of AMCMC (update_Cov() leaves Cov with
	     the inverse of its Cholesky factor, for cond_prob()); also needed for
	     q when the MCMC stage fills all of the models */
	  for (i = 0; i < n; i++) marg_probs[i] = REAL(MCMCprobs)[vars[i].index];
	  update_Cov(Cov, priorCov, SSgam, marg_probs, lambda, n, nsamples, 0);
	}
	/* the first model of the BAS stage whose probability update_tree()
	   removes from the tree (0: also those of the MCMC stage) */
	int first2 = 0;
	if (drop) {
	  /* a new tree with the sampling probabilities learned in the MCMC
	     stage, without removing the probability of its models; nodes are
	     added with these probabilities as the BAS stage reaches them */
	  if (!dependent) update_probs(probs, vars, nUnique, nModels, p);
	  first2 = nUnique;
	  tree = make_node(dependent ?
	                   node_prob_AMC(model, real_model, 0, vars, n, Rparents,
	                                 marg_probs, Cov, delta) :
	                   got_parents(model, Rparents, 0, vars, n));
	} else if (nUnique < nModels) {
	  if (dependent) {
	    update_tree_AMC(modelspace, tree, modeldim, vars, nModels, p, n, 0, mcurrent,
	                    modelwork, real_model, marg_probs, Cov, delta, Rparents);
	  } else {
	    update_probs(probs, vars, nUnique, nModels, p);
	    /* update_tree() takes the index of the last model */
	    update_tree(modelspace, tree, modeldim, vars, nModels, p, n, mcurrent,
	                modelwork, Rparents);
	  }
	}

	// now sample without replacement
	for (m = nUnique;  m < nModels && m - nUnique < nStage2 &&
	       lessThanOne(pigamma[0]); m++) {
	  INTEGER(modeldim)[m] = n_sure;

	  branch = tree;
	  if (dependent) {
	    GetNextModel_swop_AMC(branch, vars, model, n, m, pigamma, modeldim,
	                          Rparents, real_model, marg_probs, Cov, delta);
	  } else {
	    GetNextModel_swop(branch, vars, model, n, m, pigamma, problocal, modeldim,
	                      bestmodel, Rparents);
	  }

	  /* Now subtract off the visited probability mass. */
	  branch=tree;
	  Substract_visited_probability_mass(branch, vars, model, n, m, pigamma,eps);

	  /* Now get model specific calculations */
	  pmodel = INTEGER(modeldim)[m];
	  glm_fit = fit_glm_model(X, Y, model, pmodel, p, Roffset, Rweights,
	                          glmfamily, Rcontrol, Rlaplace,
	                          betapriorfamily, &Rmodel_m);
	  logprior_m = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
	  SetModel_glm(glm_fit, Rmodel_m, beta, se, modelspace, deviance, R2, Q,Rintercept,
	               logprior_m, sampleprobs, logmarg, shrinkage, priorprobs,m);

	  /* the dependent tree: every 'update' models, the means and covariance
	     of the indicators are those of the MCMC stage pooled, with equal
	     weight, with those under the renormalized posterior probabilities of
	     the models sampled so far, and the tree is recomputed (removing the
	     probability of all of the models sampled) */
	  if (dependent && m > 1 && update < nModels) {
	    rem = modf((double) m/(double) update, &mod);
	    if (rem == 0.0) {
	      mcurrent = m;
	      compute_modelprobs(modelprobs, logmarg, priorprobs, mcurrent + 1);
	      double nw = (nsamples > 0) ? (double) nsamples : (double) (mcurrent + 1);
	      double ntot = (double) nsamples + nw, wi;
	      memcpy(SSpool, SSgam, n * n * sizeof(double));
	      for (i = 0; i < n; i++)
	        marg_probs[i] = (double) nsamples * REAL(MCMCprobs)[vars[i].index];
	      for (int k = 0; k <= mcurrent; k++) {
	        wi = nw * REAL(modelprobs)[k];
	        if (wi <= 0.0) continue;
	        SEXP model_k = VECTOR_ELT(modelspace, k);
	        memset(modelwork, 0, p * sizeof(int));
	        for (i = 0; i < INTEGER(modeldim)[k]; i++) modelwork[INTEGER(model_k)[i]] = 1;
	        for (i = 0; i < n; i++) {
	          real_model[i] = (double) modelwork[vars[i].index];
	          marg_probs[i] += wi * real_model[i];
	        }
	        F77_NAME(dsyr)("U", &n, &wi, &real_model[0], &inc, &SSpool[0], &n FCONE);
	      }
	      for (i = 0; i < n; i++) marg_probs[i] /= ntot;
	      update_Cov(Cov, priorCov, SSpool, marg_probs, lambda, n, (int) ntot, 0);
	      update_tree_AMC(modelspace, tree, modeldim, vars, nModels, p, n, first2, mcurrent,
	                      modelwork, real_model, marg_probs, Cov, delta, Rparents);
	    }
	  }
	  //update marginal inclusion probs
	  if (m > 1 && !dependent) {
	    rem = modf((double) m/(double) update, &mod);
	    if (rem  == 0.0) {
	      mcurrent = m;
	      compute_modelprobs(modelprobs, logmarg, priorprobs,mcurrent);
	      compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);
	      if (update_probs(probs, vars, mcurrent, nModels, p) == 1) {
	        update_tree_range(modelspace, tree, modeldim, vars, nModels, p, n, first2,
	                          mcurrent, modelwork, Rparents);
	      }
	    }
	  }
	}

	/* the models stored (the BAS stage stops when it has visited all of the
	   probability, with fewer than nModels models; the slots not filled have
	   log prior -Inf and are dropped in bas.glm()) */
	int kfilled = (m < nModels) ? m : nModels;
	SEXP Rbma = R_NilValue, RlogC = R_NilValue, Rmissing = R_NilValue,
	  RPq = R_NilValue;
	double logZ = 0.0;
	/* log q under the sampling probabilities at the end of the BAS stage */
	if (dependent) {
	  compute_sampleprobs_modelspace_AMC(modelspace, modeldim, sampleprobs,
	                                     vars, n, p, kfilled, modelwork,
	                                     real_model, marg_probs, Cov, delta,
	                                     Rparents);
	} else {
	  /* the probabilities of the independent tree (with the heredity
	     constraints), not Rprobs */
	  compute_sampleprobs_modelspace_tree(modelspace, modeldim, sampleprobs,
	                                      vars, n, p, kfilled, modelwork,
	                                      Rparents);
	}
	if (drop) {
	  /* the models of the MCMC stage were not drawn from q: they are left
	     out of the estimates (probability 0) and dropped in bas.glm() */
	  for (i = 0; i < nUnique && i < kfilled; i++) {
	    REAL(priorprobs)[i] = R_NegInf;
	    REAL(sampleprobs)[i] = R_NegInf;
	  }
	}
	if (INTEGER(RFPS)[0] == 1) {
	  /* BFPS: Basu's super-population estimator with q, whose marginals are
	     the probabilities of the independent tree, without constraints; with
	     constraints, or for the dependent proposal, they are estimated by
	     simulating from it; the models from the MCMC stage are a certainty
	     stratum */
	  if (dependent) {
	    RPq = PROTECT(allocVector(REALSXP, p)); ++nProtected;
	    int nsim = 10000;
	    double work = (double) n * (double) n * (double) nsim;
	    if (work > 1e9) nsim = (int) fmax(1000.0, 1e9 / ((double) n * (double) n));
	    SEXP simdim = PROTECT(allocVector(INTSXP, 1)); ++nProtected;
	    simulate_AMC_marginals(vars, n, p, Rparents, marg_probs, Cov, delta,
	                           nsim, model, real_model, simdim, REAL(RPq), &logZ);
	    for (i = 0; i < kfilled; i++) REAL(sampleprobs)[i] -= logZ;
	  } else if (has_heredity(Rparents)) {
	    /* the marginals of q under the constraints, by simulation; the
	       cost of a draw is about n * p (got_parents()) */
	    RPq = PROTECT(allocVector(REALSXP, p)); ++nProtected;
	    int nsim = 10000;
	    double work = (double) n * (double) p * (double) nsim;
	    if (work > 1e9) nsim = (int) fmax(1000.0, 1e9 / ((double) n * (double) p));
	    simulate_heredity_marginals(vars, n, p, Rparents, nsim, modelwork,
	                                REAL(RPq));
	    bound_marginals_by_sample(modelspace, modeldim, REAL(sampleprobs),
	                              kfilled, p, REAL(RPq));
	  } else {
	    /* the marginals of the independent tree: its probabilities */
	    RPq = PROTECT(allocVector(REALSXP, p)); ++nProtected;
	    for (i = 0; i < n; i++) REAL(RPq)[vars[i].index] = vars[i].prob;
	    for (i = n; i < p; i++) REAL(RPq)[vars[i].index] = (double) modelwork[vars[i].index];
	  }
	  RlogC = PROTECT(allocVector(REALSXP, 1)); ++nProtected;
	  Rmissing = PROTECT(allocVector(REALSXP, 1)); ++nProtected;
	  Rbma = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
	  memset(REAL(Rbma), 0, nModels * sizeof(double));
	  compute_FPS_estimates(4, modelspace, modeldim, logmarg, priorprobs,
	                        REAL(sampleprobs), INTEGER(counts), kfilled, p, 1.0,
	                        REAL(RPq), REAL(modelprobs), REAL(Rbma), probs,
	                        REAL(RlogC), REAL(Rmissing));
	} else {
	  compute_modelprobs(modelprobs, logmarg, priorprobs, kfilled);
	  compute_margprobs(modelspace, modeldim, modelprobs, probs, kfilled, p);
	}
	/* returned as probabilities */
	for (int i_ = 0; i_ < kfilled; i_++)
	  REAL(sampleprobs)[i_] = exp(REAL(sampleprobs)[i_]);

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

	SET_VECTOR_ELT(ANS, 17, Rbma);
	SET_STRING_ELT(ANS_names, 17, mkChar("postprobs.bma"));

	SET_VECTOR_ELT(ANS, 18, RlogC);
	SET_STRING_ELT(ANS_names, 18, mkChar("logC"));

	SET_VECTOR_ELT(ANS, 19, Rmissing);
	SET_STRING_ELT(ANS_names, 19, mkChar("missing.mass"));

	SET_VECTOR_ELT(ANS, 20, RPq);
	SET_STRING_ELT(ANS_names, 20, mkChar("Pq"));

	setAttrib(ANS, R_NamesSymbol, ANS_names);

	PutRNGstate();
	UNPROTECT(nProtected);
	return(ANS);
}
