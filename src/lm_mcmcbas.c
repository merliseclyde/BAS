// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
// Copyright Merlise Clyde and Michael Littman //

/* Includes. */
#include "bas.h"

void   update_MCMC_freq(double *MCMC_probs, int *model, int p, int m);



void insert_model_tree(struct Node *tree, struct Var *vars,  int n, int *model, int num_models);

// [[register]]
SEXP mcmcbas(SEXP Y, SEXP X, SEXP Rweights, SEXP Rprobinit, SEXP Rmodeldim, 
             SEXP incint, SEXP Ralpha,SEXP method, SEXP modelprior, SEXP Rupdate, 
             SEXP Rbestmodel,  SEXP plocal,
             SEXP BURNIN_Iterations, SEXP MCMC_Iterations, SEXP LAMBDA, SEXP DELTA,
             SEXP Rthin, SEXP Rparents, SEXP Rpivot, SEXP Rtol, SEXP RFPS,
             SEXP Rtreeprob, SEXP Rdrop, SEXP RnStage2)
{

  int nProtected = 0;
  SEXP RXwork = PROTECT(duplicate(X)); nProtected++; 
  SEXP RYwork = PROTECT(duplicate(Y));  nProtected++; 
  int nModels = LENGTH(Rmodeldim);
  /* keep.first.stage = FALSE (drop): the models of the MCMC stage are not
     used for the estimates, the MCMC stage keeps at most nModels - nStage2
     models, and the BAS stage samples nStage2 (n.models) models from a new
     tree, so that it may draw the models of the MCMC stage again.
     Otherwise nStage2 = nModels: the BAS stage fills the nModels slots
     left by the MCMC stage, from the tree without the models visited. */
  int drop = INTEGER(Rdrop)[0], nStage2 = INTEGER(RnStage2)[0];
  int nCap1 = drop ? nModels - nStage2 : nModels;
  int pivot = LOGICAL(Rpivot)[0];
  double tol = REAL(Rtol)[0];
  int nUnique=0;
  
  //  Rprintf("Allocating Space for %d Models\n", nModels) ;
  SEXP ANS = PROTECT(allocVector(VECSXP, 20)); ++nProtected;
  SEXP ANS_names = PROTECT(allocVector(STRSXP, 20)); ++nProtected;
  SEXP Rprobs = PROTECT(duplicate(Rprobinit)); ++nProtected;
  SEXP MCMCprobs= PROTECT(duplicate(Rprobinit)); ++nProtected;
  SEXP R2 = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
  SEXP shrinkage = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
  SEXP modelspace = PROTECT(allocVector(VECSXP, nModels)); ++nProtected;
  SEXP rank = PROTECT(allocVector(INTSXP, nModels)); ++nProtected;
  SEXP modeldim =  PROTECT(duplicate(Rmodeldim)); ++nProtected;
  SEXP counts =  PROTECT(duplicate(Rmodeldim)); ++nProtected;
  SEXP beta = PROTECT(allocVector(VECSXP, nModels)); ++nProtected;
  SEXP se = PROTECT(allocVector(VECSXP, nModels)); ++nProtected;
  SEXP mse = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
  SEXP modelprobs = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
  SEXP priorprobs = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
  SEXP Rlogmarg = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
  SEXP sampleprobs = PROTECT(allocVector(REALSXP, nModels)); ++nProtected;
  SEXP NumUnique = PROTECT(allocVector(INTSXP, 1)); ++nProtected;
  

  double *Xwork, *Ywork, *wts, *probs, shrinkage_m, mse_m, R2_m, RSquareFull,
          Rbestmarg, logmarg_m,  MH=0.0, postold, postnew;
  int  i, *model_m, *bestmodel, rank_m, pmodel_old;
  int mcurrent, n_sure;
  double  mod, rem;
    //  char uplo[] = "U", trans[]="T";
 
 /* initialize variables */
 
  memset(REAL(modelprobs), 0.0, sizeof(double) *nModels);
  for (int i_ = 0; i_ < nModels; i_++) REAL(priorprobs)[i_] = R_NegInf;  /* log prior: -Inf (probability 0) for slots not filled */
  memset(REAL(shrinkage), 0.0, sizeof(double) *nModels);
  memset(REAL(Rlogmarg), 0.0, sizeof(double) *nModels);
  memset(REAL(sampleprobs), 0.0, sizeof(double) *nModels);
  memset(REAL(R2), 0.0, sizeof(double) *nModels);
  memset(INTEGER(modeldim), 0, sizeof(int) *nModels);
  memset(INTEGER(counts), 0, sizeof(int) *nModels);
  memset(REAL(mse), 0.0, sizeof(double) *nModels);
  memset(INTEGER(rank), 0, sizeof(int) *nModels);
  
  /* get dimsensions of all variables */
  int nobs = LENGTH(Y);
  int p = INTEGER(getAttrib(X,R_DimSymbol))[1];

  double alpha = REAL(Ralpha)[0];
  int thin = INTEGER(Rthin)[0];
  SEXP Rbestmodel_new = PROTECT(duplicate(Rbestmodel)); nProtected++;
  
  
  int update = INTEGER(Rupdate)[0];
  double eps = DBL_EPSILON;
  
  
 // hyper_parameters = REAL(getListElement(modelprior,"hyper.parameters"));

  
  Ywork = REAL(RYwork);
  Xwork = REAL(RXwork);
  wts = REAL(Rweights);


  double *XtX, *XtY, *XtXwork, *XtYwork, yty= 0.0, SSY=0.0;
  PrecomputeData(Xwork, Ywork, wts, &XtXwork, &XtYwork, &XtX, &XtY, &yty, &SSY, p, nobs);

  struct Var *vars = (struct Var *) R_alloc(p, sizeof(struct Var)); // Info about the model variables.
  probs =  REAL(Rprobs);
  int n = sortvars(vars, probs, p);
	/* parents before the terms that require them (force.heredity) */
	order_for_heredity(vars, n, Rparents);
  int noInclusionIs1 = no_prior_inclusion_is_1(p, probs);

  for (i =n; i <p; i++) REAL(MCMCprobs)[vars[i].index] = probs[vars[i].index];
  for (i =0; i <n; i++) REAL(MCMCprobs)[vars[i].index] = 0.0;
  
  SEXP Rse_m = NULL, Rcoef_m = NULL, Rmodel_m=NULL;
  RSquareFull = CalculateRSquareFull(XtY, XtX, XtXwork, XtYwork, Rcoef_m, Rse_m, p, nobs, yty, SSY);
   
   //  allocate working model and fill in the sure things
   int *model = ivecalloc(p);
   memset(model, 0, p * sizeof(int));
   
   int   *modelwork = ivecalloc(p);
   memset(modelwork, 0, p * sizeof(int));
   
   
   /* fill in the sure things */
   for (i = n, n_sure = 0; i < p; i++)  {
     model[vars[i].index] = (int) vars[i].prob;
     if (model[vars[i].index] == 1) ++n_sure;
   }
   
  
  /* tree.prob = "dependent": the probabilities of the tree are those of the
     dependent proposal of AMCMC, the regressions of each indicator on those
     before it, estimated from the MCMC stage (as in the burnin of AMCMC),
     rather than the product of independent Bernoulli probabilities */
  int dependent = INTEGER(Rtreeprob)[0];
  double lambda = REAL(LAMBDA)[0], delta = REAL(DELTA)[0], one = 1.0;
  int inc = 1;
  double *SSgam = NULL, *SSpool = NULL, *Cov = NULL, *priorCov = NULL, *marg_probs = NULL,
    *real_model = NULL;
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
  tree = make_node(vars[0].prob);
  

  /*  Rprintf("For m=0, Initialize Tree with initial Model\n");  */

  int m = 0;
  bestmodel = INTEGER(Rbestmodel_new);
  REAL(Rlogmarg)[m] = 0.0;
  INTEGER(modeldim)[m] = 0;
  
  for (i = n; i < p; i++)  {
    model[vars[i].index] = bestmodel[vars[i].index];
    INTEGER(modeldim)[m]  +=  bestmodel[vars[i].index];
  }

  /* Rprintf("Create Tree\n"); */
  
   double *pigamma = vecalloc(p);
   memcpy(probs, pigamma, sizeof(double)*p);
   branch = tree;
   CreateTree_with_pigamma(branch, vars, bestmodel, model, n, m,
                           modeldim, pigamma, Rparents);
   
   // Rprintf("initialized tree\n");
   
   branch=tree;
   Substract_visited_probability_mass(branch, vars, model, n, m, pigamma,eps);
   
   // Rprintf("updated prob tree\n");
   
  //  Rprintf("Now get model specific calculations \n"); 

    int pmodel = INTEGER(modeldim)[m];
    PROTECT(Rmodel_m = allocVector(INTSXP,pmodel)); 
    memset(INTEGER(Rmodel_m), 0, pmodel * sizeof(int));
    PROTECT(Rcoef_m = NEW_NUMERIC(pmodel)); 
    PROTECT(Rse_m = NEW_NUMERIC(pmodel)); 
    
    model_m = GetModel_m(Rmodel_m, model, p);
    
    R2_m = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY, pmodel,
                    p, nobs, m, &mse_m, &rank_m, pivot, tol);
    INTEGER(rank)[0] = rank_m;
    
    gexpectations(p, rank_m, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY, &logmarg_m,
                  &shrinkage_m);
    
    
    double logprior_m  = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
    if (logprior_m == R_NegInf)  error("initial model has 0 prior probabilty\n");
  
//    SetModel2(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs, m);
    SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,	beta, se, modelspace, mse, R2, m);

   
//    UNPROTECT(3);
    Rbestmarg = REAL(Rlogmarg)[m];
    
    nUnique=1;
    int newmodel=0, nsamples=0;
  //  double *real_model = vecalloc(n);
    int *modelold = ivecalloc(p);
    memcpy(modelold, model, sizeof(int)*p);
    
    int old_loc = 0;
    int new_loc;
    pmodel_old = pmodel;
  
    /* counted when the chain is at it on a kept iteration (every thin) */
    INTEGER(counts)[0] = 0;
    postold =  REAL(Rlogmarg)[m] + REAL(priorprobs)[m];
    

    int *varin= ivecalloc(p);
    int *varout= ivecalloc(p);
    double problocal = REAL(plocal)[0];
    
 

  // Rprintf("Now Sample Models with MCMC  \n");  


  m = 0;
  /* the MCMC stage: a burnin, whose models are kept but not counted, then
     the training iterations (MCMC_Iterations, from train.iterations), which
     are counted for the estimates of the inclusion probabilities (and the
     covariance of the indicators for the dependent tree) from which the BAS
     stage samples */
  int burn = INTEGER(BURNIN_Iterations)[0], ntrain = INTEGER(MCMC_Iterations)[0];
  while ( m < burn + ntrain && nUnique < nCap1) {
    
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
        memset(INTEGER(Rmodel_m), 0, pmodel * sizeof(int));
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
        if (m < burn || ((m - burn) % thin) == 0)  {
          
          new_loc = nUnique;
          insert_model_tree(tree, vars, n, model, nUnique);
          INTEGER(modeldim)[nUnique] = pmodel;
          INTEGER(rank)[nUnique] = rank_m;
          
          
          //record model data
//          SetModel2(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs, nUnique);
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
      
    } 
    else{
      if (newmodel == 1 && R_FINITE(logprior_m)) UNPROTECT(3);
    }
    
    if (m >= burn && ((m - burn) % thin) == 0) {
      if (old_loc < 0) {
        /* the chain is at a model accepted on an iteration that was
           thinned out: store it now, so that its count is not lost */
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
        SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                    Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m, beta, se, modelspace, mse, R2, nUnique);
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
  
  
  // Compute MCMC inclusion probabilities

  for (i = 0; i < n; i++) {
     if (nsamples > 0) REAL(MCMCprobs)[vars[i].index] /= (double) nsamples;
  }
  // Rprintf("\n Num Unique models %d  in %d MCMC iterations \n", nUnique, m);


// Compute marginal probabilities
  /* the probabilities of all nUnique models from the MCMC stage
     (compute_modelprobs() was given nUnique - 1, which left out the last
     one); update_tree() below takes the index of the last model */
  compute_modelprobs(modelprobs, Rlogmarg, priorprobs, nUnique);
  mcurrent = nUnique - 1;
  compute_margprobs(modelspace, modeldim, modelprobs, probs, nUnique, p);

//  Now sample W/O Replacement
// Rprintf("Sample w/out Replacement Now \n", nUnique);
 
 INTEGER(NumUnique)[0] = nUnique;

 m = mcurrent; 
 
 //    Rprintf("updating tree for SWOR\n");
  if (dependent) {
    /* the means and covariance of the indicators from the MCMC stage, with
       the inverse-Wishart shrinkage of AMCMC (update_Cov() leaves Cov with
       the inverse of its Cholesky factor, for cond_prob()) */
    for (i = 0; i < n; i++) marg_probs[i] = REAL(MCMCprobs)[vars[i].index];
    update_Cov(Cov, priorCov, SSgam, marg_probs, lambda, n, nsamples, 0);
  }
  /* the first model of the BAS stage whose probability update_tree()
     removes from the tree (0: also those of the MCMC stage) */
  int first2 = 0;
  if (drop) {
    /* a new tree with the sampling probabilities learned in the MCMC stage,
       without removing the probability of its models; nodes are added
       with these probabilities as the BAS stage reaches them */
    if (!dependent) update_probs(probs, vars, mcurrent, nModels, p);
    first2 = nUnique;
    memset(pigamma, 0, p * sizeof(double));
    tree = make_node(dependent ?
                     node_prob_AMC(model, real_model, 0, vars, n, Rparents,
                                   marg_probs, Cov, delta) :
                     got_parents(model, Rparents, 0, vars, n));
  } else if (m < nModels ) {
    /* the tree is updated whether or not the probabilities changed, as it
       is update_tree() that removes the probability of the models visited
       in the MCMC stage; when update_probs() made no change (the
       probabilities moved by less than 0.025), the BAS stage could sample
       those models again, and store them twice (as glm_mcmcbas.c does) */
    if (dependent) {
      update_tree_AMC(modelspace, tree, modeldim, vars, nModels, p, n, 0, mcurrent,
                      modelwork, real_model, marg_probs, Cov, delta, Rparents);
    } else {
      update_probs(probs, vars, mcurrent, nModels, p);
      update_tree(modelspace, tree, modeldim, vars, nModels, p, n, mcurrent, modelwork, Rparents);
    }
  }
 
  for (m = nUnique;  m < nModels && m - nUnique < nStage2 &&
         lessThanOne(pigamma[0]); m++) {
    INTEGER(modeldim)[m] = n_sure;

    branch = tree;

    if (dependent) {
      GetNextModel_swop_AMC(branch, vars, model, n, m, pigamma, modeldim,
                            Rparents, real_model, marg_probs, Cov, delta);
    } else {
      GetNextModel_swop(branch, vars, model, n, m, pigamma, problocal,
                        modeldim, bestmodel, Rparents);
    }
    
    /* Now subtract off the visited probability mass. */
    branch=tree;
    Substract_visited_probability_mass(branch, vars, model, n, m, pigamma,eps);
    
    /* Now get model specific calculations */
    pmodel = INTEGER(modeldim)[m];
    PROTECT(Rmodel_m = allocVector(INTSXP,pmodel));
    memset(INTEGER(Rmodel_m), 0, pmodel * sizeof(int));
    PROTECT(Rcoef_m = NEW_NUMERIC(pmodel));
    PROTECT(Rse_m = NEW_NUMERIC(pmodel));
    model_m = GetModel_m(Rmodel_m, model, p);
    
    R2_m = FitModel(Rcoef_m, Rse_m, XtY, XtX, model_m, XtYwork, XtXwork, yty, SSY,
                    pmodel, p, nobs, m, &mse_m, &rank_m, pivot, tol);
    INTEGER(rank)[m] = rank_m;
    // initialize
    logmarg_m= 0.0;
    shrinkage_m = 1.0;
    gexpectations(p, rank_m, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY, &logmarg_m, &shrinkage_m);
    //    Rprintf("rank %d dim %d\n", rank_m, pmodel);
    //		gexpectations(p, pmodel, nobs, R2_m, alpha, INTEGER(method)[0], RSquareFull, SSY, &logmarg_m, &shrinkage_m);
    
    logprior_m = compute_prior_probs(model,pmodel,p, modelprior, noInclusionIs1);
//    SetModel2(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs, m);
    SetModel_lm(logmarg_m, shrinkage_m, logprior_m, sampleprobs, Rlogmarg, shrinkage, priorprobs,
                Rcoef_m, Rse_m, Rmodel_m, mse_m, R2_m,	beta, se, modelspace, mse, R2,m);

    
    if (REAL(Rlogmarg)[m] > Rbestmarg) {
      for (i=0; i < p; i++) {
        bestmodel[i] = model[i];
      }
      Rbestmarg = REAL(Rlogmarg)[m];
    }

    /* the dependent tree: every 'update' models, the means and covariance
       of the indicators are those of the MCMC stage pooled, with equal
       weight, with those under the renormalized posterior probabilities of
       the models sampled so far, and the tree is recomputed (removing the
       probability of all of the models sampled) */
    if (dependent && m > 1 && update < nModels) {
      rem = modf((double) m/(double) update, &mod);
      if (rem == 0.0) {
        mcurrent = m;
        compute_modelprobs(modelprobs, Rlogmarg, priorprobs, mcurrent + 1);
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
        update_tree_AMC(modelspace, tree, modeldim, vars, nModels, p, n, first2,
                        mcurrent, modelwork, real_model, marg_probs, Cov, delta,
                        Rparents);
      }
    }
    if (m > 1 && !dependent) {
      rem = modf((double) m/(double) update, &mod);
      if (rem  == 0.0) {
      	mcurrent = m;
	      compute_modelprobs(modelprobs, Rlogmarg, priorprobs,mcurrent);
	      compute_margprobs(modelspace, modeldim, modelprobs, probs, mcurrent, p);
	      if (update_probs(probs, vars, mcurrent,nModels, p) == 1) {
        	  // Rprintf("Updating Model Tree %d \n", m);
	           update_tree_range(modelspace, tree, modeldim, vars, nModels, p, n,
                             first2, mcurrent, modelwork, Rparents);
	          // Rprintf("Done with update\n");
	        }
        }
      }
 

  // end SWOR  
  }
 
 
 /*. for when add heredity will need to use resizevector() as with Growable MCMC
 if (m < nModels) {  
  nModels  = m;

 }
*/  

  /* the models stored (the BAS stage stops when it has visited all of the
     probability, with fewer than nModels models) */
  int kfilled = (m < nModels) ? m : nModels;
  SEXP Rbma = R_NilValue, RlogC = R_NilValue, Rmissing = R_NilValue,
    RPq = R_NilValue;
  /* log q under the independent Bernoulli sampling probabilities at the
     end of the BAS stage */
  double logZ = 0.0;
  if (dependent) {
    /* log q under the dependent proposal of the tree (with constraints, the
       probability at a node with a missing parent is 0, so that q is a
       distribution over the models that satisfy them) */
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
    /* the models of the MCMC stage were not drawn from q: they are left out
       of the estimates (probability 0) and dropped in bas.lm() */
    for (i = 0; i < nUnique && i < kfilled; i++) {
      REAL(priorprobs)[i] = R_NegInf;
      REAL(sampleprobs)[i] = R_NegInf;
    }
  }
  if (INTEGER(RFPS)[0] >= 4) {
    /* BFPS (the code 4 - 7 of compute_FPS_estimates()) with q, whose
       marginals are P_q(gamma_j = 1) = the probabilities of the independent
       tree, without constraints; with constraints, or for the dependent
       proposal, they are estimated by simulating from it */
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
    compute_FPS_estimates(INTEGER(RFPS)[0], modelspace, modeldim, Rlogmarg, priorprobs,
                          REAL(sampleprobs), INTEGER(counts), kfilled, p, 1.0,
                          REAL(RPq), REAL(modelprobs), REAL(Rbma), probs,
                          REAL(RlogC), REAL(Rmissing));
  } else {
    compute_modelprobs(modelprobs, Rlogmarg, priorprobs, kfilled);
    compute_margprobs(modelspace, modeldim, modelprobs, probs, kfilled, p);
  }
  /* returned as probabilities */
  for (int i_ = 0; i_ < kfilled; i_++)
    REAL(sampleprobs)[i_] = exp(REAL(sampleprobs)[i_]);

  SET_VECTOR_ELT(ANS, 16, Rbma);
  SET_STRING_ELT(ANS_names, 16, mkChar("postprobs.bma"));
  SET_VECTOR_ELT(ANS, 17, RlogC);
  SET_STRING_ELT(ANS_names, 17, mkChar("logC"));
  SET_VECTOR_ELT(ANS, 18, Rmissing);
  SET_STRING_ELT(ANS_names, 18, mkChar("missing.mass"));
  SET_VECTOR_ELT(ANS, 19, RPq);
  SET_STRING_ELT(ANS_names, 19, mkChar("Pq"));

  SET_VECTOR_ELT(ANS, 0, Rprobs);
  SET_STRING_ELT(ANS_names, 0, mkChar("probne0"));

  SET_VECTOR_ELT(ANS, 1, modelspace);
  SET_STRING_ELT(ANS_names, 1, mkChar("which"));

  SET_VECTOR_ELT(ANS, 2, Rlogmarg);
  SET_STRING_ELT(ANS_names, 2, mkChar("logmarg"));

  SET_VECTOR_ELT(ANS, 3, modelprobs);
  SET_STRING_ELT(ANS_names, 3, mkChar("postprobs"));

  SET_VECTOR_ELT(ANS, 4, priorprobs);
  SET_STRING_ELT(ANS_names, 4, mkChar("priorprobs"));

  SET_VECTOR_ELT(ANS, 5,sampleprobs);
  SET_STRING_ELT(ANS_names, 5, mkChar("sampleprobs"));

  SET_VECTOR_ELT(ANS, 6, mse);
  SET_STRING_ELT(ANS_names, 6, mkChar("mse"));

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
  
  SET_VECTOR_ELT(ANS, 12, rank);
  SET_STRING_ELT(ANS_names, 12, mkChar("rank"));

  SET_VECTOR_ELT(ANS, 13, counts);
  SET_STRING_ELT(ANS_names, 13, mkChar("freq"));

  SET_VECTOR_ELT(ANS, 14, MCMCprobs);
  SET_STRING_ELT(ANS_names, 14, mkChar("probs.MCMC"));

  SET_VECTOR_ELT(ANS, 15, NumUnique);
  SET_STRING_ELT(ANS_names, 15, mkChar("n.Unique"));

  setAttrib(ANS, R_NamesSymbol, ANS_names);
 
  // Rprintf("reset seed\n");
  PutRNGstate();
  
  // Rprintf("free protected\n");
  UNPROTECT(nProtected);
  
  // Rprintf("Return\n");
  return(ANS);
}




