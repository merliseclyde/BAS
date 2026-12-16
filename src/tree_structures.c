// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

NODEPTR make_node(double pr) {
  NODEPTR newnode;
  newnode = (struct Node *) R_alloc(1, sizeof(struct Node));
  newnode->prob = pr;
  newnode->base = pr;
  newnode->done = 0;
  newnode->counts_1=0;
  newnode->counts_0=0;
  /* not yet updated: update_tree() resets the nodes whose stamp differs
     from the index of the last model, which is 0 when only one model has
     been sampled (MCMC+BAS staying at its initial model); with 0 here the
     nodes kept the placeholder probability -1 of CreateTree() */
  newnode->update = -1;
  newnode->logmarg = 0.0;
  newnode->where = -1;
  newnode->one = NULL;
  newnode->zero = NULL;
  return(newnode);
}

/* After the model in 'model' has been sampled (and its mass removed from
   the tree): mark its leaf as done, and going up its path, set the
   probability of a branch whose models have all been sampled to exactly 0,
   and mark a node done when its other branch is done too, or holds no
   model (a base probability of 0, heredity).  The mass of an exhausted
   branch was left by the subtraction at rounding level (about 1e-16)
   rather than 0; renormalizing as the other branches were exhausted scaled
   it up, until near the end of sampling without replacement, when the
   models left have q below that level, a draw went down such a branch and
   sampled a model again (MCMC+BAS with the dependent tree on UScrime,
   n.models = 2^15: 5 of 20 runs repeated 1 to 9 models). */
static int mark_sampled_path(NODEPTR node, struct Var *vars, int *model,
                             int i, int n)
{
  /* node is on the path of a sampled model, which the tree holds */
  if (i == n) {
    node->done = 1;
    return 1;
  }
  int bit = model[vars[i].index];
  NODEPTR other = (bit == 1) ? node->zero : node->one;
  if (!mark_sampled_path((bit == 1) ? node->one : node->zero, vars, model,
                         i + 1, n)) return 0;
  double other_base = (bit == 1) ? 1.0 - node->base : node->base;
  int other_done = (other != NULL) ? other->done : (other_base <= 0.0);
  node->prob = (bit == 1) ? 0.0 : 1.0;
  node->done = other_done;
  return other_done;
}

void mark_sampled_model(NODEPTR tree, struct Var *vars, int *model, int n)
{
  mark_sampled_path(tree, vars, model, 0, n);
}

/* After the probabilities of the tree were reset and the mass of models
   first, ..., kt removed (update_tree_range(), update_tree_AMC()): set the
   exhausted branches back to 0.  Only once every model has been removed:
   setting a branch to 0 while models below it were still to be removed
   gave them a mass of 0 on their path, so that their mass was left in the
   nodes above. */
void mark_sampled_models(SEXP modelspace, SEXP modeldim, NODEPTR tree,
                         struct Var *vars, int p, int n, int first, int kt,
                         int *model)
{
  for (int m = first; m <= kt; m++) {
    int *model_m = INTEGER(VECTOR_ELT(modelspace, m));
    memset(model, 0, p * sizeof(int));
    for (int i = 0; i < INTEGER(modeldim)[m]; i++) model[model_m[i]] = 1;
    mark_sampled_path(tree, vars, model, 0, n);
  }
}

// not used now
// # nocov start
void deallocate_tree(struct Node *tree);

void deallocate_tree(struct Node *tree) {
  if (!tree) return;
  deallocate_tree(tree->one);
  deallocate_tree(tree->zero);
  R_Free(tree);
}
// # nocov end


void insert_model_tree(struct Node *tree, struct Var *vars,  int n, int *model, 
                       int num_models) {
  int i, bit;
  NODEPTR branch;

  branch = tree;

  // added bit to add counts //
  for (i = 0; i< n; i++) {
      bit =  model[vars[i].index];

      if (bit == 1) {
        branch->counts_1 += 1;
      	if (i < n-1 && branch->one == NULL)
	        branch->one = make_node(vars[i+1].prob);
      	if (i == n-1 && branch->one == NULL) {
	        branch->one = make_node(0.0);
      	}
      	branch = branch->one;
      }
      else {
        branch->counts_0 += 1;
	      if (i < n-1 && branch->zero == NULL)
	      branch->zero = make_node(vars[i+1].prob);
	      if (i == n-1 && branch->zero == NULL){
	      branch->zero = make_node(0.0);
	      }
	      branch = branch->zero;
      }
  }
  branch->where = num_models;
}

typedef int (*compfn)( const void* , const void*);

int sortvars(struct Var *vars, double *prob, int p)
{
	int i, n;

	/* Fill in variable information. */
	for (i = 0; i < p; i++) {
		vars[i].prob = prob[i];
		vars[i].index = i;
	}

	/* Make "list" from "probs".  Involves sorting and flipping and such. */
	n = 0;
	for (i = 0; i < p; i++) {
		if (vars[i].prob < 0.0) {
//			REprintf("Warning: Probability %d (%lf) less than zero, setting to zero.\n",
//				i, vars[i].prob);  
// # nocov start
			vars[i].leaveout = TRUE;
			vars[i].prob = 0.0;
// # nocov end			
		}
		else if (vars[i].prob == 0.0)
			vars[i].leaveout = TRUE;	/* Must be out. */
		/* a variable with probability 0.5 starts out of the model, so that the
		   first model from the deterministic sampler includes the variables
		   with probability greater than 0.5 (GitHub issue #42); the logit is
		   0 either way, so this only changes the order of tied models */
		else if (vars[i].prob <= .5) {
			vars[i].leaveout = FALSE;
			vars[i].logit = log((1.0-vars[i].prob)/(vars[i].prob));
			vars[i].flip = TRUE;
			n++;
		}
		else if (vars[i].prob < 1.0) {
			vars[i].leaveout = FALSE;
			vars[i].logit = log((vars[i].prob)/(1.0-vars[i].prob));
			vars[i].flip = FALSE;
			n++;
		}
		else if (vars[i].prob == 1.0)
			vars[i].leaveout = TRUE;	/* Must be in. */
		else {
/*			REprintf("Warning: Probability %d (%lf) more than one, setting to one.\n",
				i, vars[i].prob); */
// # nocov start
			vars[i].leaveout = TRUE;
			vars[i].prob = 1.0;
// # nocov end			
		}
	}

/*	if (n == 0) {
		REprintf("Warning: prior inclusion probabilities are all 0 or 1 - Only 1 model!\n");
	}
 */
	/* Ok, vars is set up.  Need to sort to get "list". */
	qsort((char *) vars, p, sizeof(struct Var),(compfn) compare);


	return(n);
}


/* the variables that are sampled first, by decreasing |logit| of their
   probabilities, then those that are always in or out; ties in the order of
   the columns, so that the order is the same on every platform (qsort() is
   not stable, and returned 1 for any two variables left out, which is not
   a consistent order) */
int compare(struct Var *i, struct Var *j)
{
  if (i->leaveout != j->leaveout) return (i->leaveout ? 1 : -1);
  if (!i->leaveout) {
    if (i->logit > j->logit) return (-1);
    if (i->logit < j->logit) return (1);
  }
  return ((i->index > j->index) - (i->index < j->index));
}

/* With heredity constraints (Rparents with more than one row), reorder the
   sampled variables vars[0..n-1] so that each comes after the variables
   that it requires, keeping the order from sortvars() otherwise.
   got_parents() checks only the variables earlier in the order, so an
   interaction sorted before one of its main effects (more extreme |logit|,
   or a tie broken differently by qsort() on another platform) could be
   sampled without it, and models violating the constraint were returned.
   Rparents[i + p j] is 1 when column i requires column j; the columns of a
   term (levels of a factor) require each other and are not ordered. */
void order_for_heredity(struct Var *vars, int n, SEXP Rparents)
{
  int *dims = INTEGER(getAttrib(Rparents, R_DimSymbol));
  int p = dims[0];
  if (p == 1 || n < 2) return;
  double *parents = REAL(Rparents);
  const void *vmax = vmaxget();
  struct Var *ordered = (struct Var *) R_alloc(n, sizeof(struct Var));
  int *used = (int *) R_alloc(n, sizeof(int));
  memset(used, 0, n * sizeof(int));

  for (int k = 0; k < n; k++) {
    int pick = -1;
    for (int i = 0; i < n && pick < 0; i++) {
      if (used[i]) continue;
      int a = vars[i].index, ready = 1;
      for (int t = 0; t < n && ready; t++) {
        if (used[t] || t == i) continue;
        int b = vars[t].index;
        /* a requires b, and b is not a column of the same term */
        if (parents[a + p * b] == 1.0 && parents[b + p * a] != 1.0) ready = 0;
      }
      if (ready) pick = i;
    }
    if (pick < 0) error("the heredity constraints have a cycle"); // # nocov
    ordered[k] = vars[pick];
    used[pick] = 1;
  }
  memcpy(vars, ordered, n * sizeof(struct Var));
  vmaxset(vmax);
}


int update_probs(double *probs, struct Var *vars, int m, int k, int p) {
	int i, update;
	double wt, newprob, diff;
	wt = (double) m / (double) k;
	update = 0;
	for (i=0, diff=0.0; i <p; i++){
		diff += (probs[vars[i].index] - vars[i].prob)*(probs[vars[i].index] - vars[i].prob);
	}
	if (sqrt(diff/ (double) p) >  .025) {
		update = 1;
		for (i = 0;   i < p; i++) {
			if (m < p) {
				newprob = probs[vars[i].index]* wt + vars[i].prob * (1 - wt);
			} else  newprob = probs[vars[i].index];
			if (newprob > .975) newprob = .975;
			if (newprob < .025) newprob = .025;
			vars[i].prob = newprob;
		}
	}
	return(update);
}



/* With heredity constraints (Rparents with more than one row) a node keeps
   the probability allowed by the constraint given the variables above it
   (got_parents(): 0 without a parent, 1 with a sibling level of a factor);
   resetting it to vars[i].prob let the BAS phase of MCMC+BAS, and BAS with
   updates, sample models that violate the constraint. */
void update_tree(SEXP modelspace, struct Node *tree, SEXP modeldim, 
                 struct Var *vars, int k, int p, int n, int kt, int *model,
                 SEXP Rparents)
{
  update_tree_range(modelspace, tree, modeldim, vars, k, p, n, 0, kt, model,
                    Rparents);
}

/* update_tree() for models first, ..., kt: the BAS stage of MCMC+BAS
   samples from a new tree when the first-stage models are not kept, and
   removes the probability of its own models only */
void update_tree_range(SEXP modelspace, struct Node *tree, SEXP modeldim,
                       struct Var *vars, int k, int p, int n, int first,
                       int kt, int *model, SEXP Rparents)
{
  int i,m, bit;
  double prone, pigamma, przero;
  SEXP model_m;
  struct Node *branch;

  for (m = first;  m <= kt; m++) {
    branch = tree;
    PROTECT(model_m = VECTOR_ELT(modelspace, m));
    for (i = 0; i < p; i++)  model[i] = 0;
    for (i = 0; i < INTEGER(modeldim)[m]; i++)
      model[INTEGER(model_m)[i]] = 1;

    pigamma = 0.0;
    for (i = 0; i < n; i++) {
     if (branch->update != kt) {
        branch->prob = got_parents(model, Rparents, i, vars, n);
        branch->base = branch->prob;
        branch->update = kt;
      }
      bit = model[vars[i].index];
      if (bit ==  1)  {
        pigamma += log(branch->prob);
        branch = branch->one;
      } else {
        pigamma += log(1.0 - branch->prob);
        branch = branch->zero;
      }
    }

    branch = tree;
    for (i = 0; i < n; i++) {
      bit = model[vars[i].index];
      if (bit == 1) {
        prone = (branch->prob - exp(pigamma));
        przero = 1.0 - branch->prob;
        pigamma -= log(branch->prob);
      } else {
        prone = branch->prob;
        przero = 1.0 - branch->prob  - exp(pigamma);
        pigamma -= log(1.0 - branch->prob);
      }
      if  (prone <= 0.0 )  prone = 0.;
      if  (przero <= 0.0 )  przero = 0.;
      branch->prob  = prone/(prone + przero);
      if (prone <= 0.0) branch->prob = 0.;

      if (bit == 1) branch = branch->one;
      else branch = branch->zero;
    }
    UNPROTECT(1);
  }
  mark_sampled_models(modelspace, modeldim, tree, vars, p, n, first, kt, model);
}

/* the probability of including variable vars[level] at a node of the tree
   under the dependent ("AMC") proposal: the conditional probability given
   the path to the node (the variables before it in vars, in real_model),
   from the regression of the indicators on those before them (cond_prob(),
   in [delta, 1 - delta]), 0 if a parent is missing and 1 if a column of
   the same term (a level of the same factor) is included (force.heredity;
   got_parents() returns 1 only then, as the probabilities of the variables
   sampled are in (0, 1)).  Without the 1, the levels of a factor were
   included separately: on crabs (poisson, color * spine * width + weight)
   21 of the 38 models of MCMC+BAS with the dependent tree violated the
   constraints. */
double node_prob_AMC(int *model, double *real_model, int level,
                            struct Var *vars, int n, SEXP Rparents,
                            double *marg_probs, double *Cov, double delta)
{
  if (has_heredity(Rparents)) {
    double pr = got_parents(model, Rparents, level, vars, n);
    if (pr <= 0.0) return 0.0;
    if (pr >= 1.0) return 1.0;
  }
  return cond_prob(real_model, level, n, marg_probs, Cov, delta);
}

/* reset the probabilities of the nodes of the tree on the paths of models
   0, ..., kt to the conditional probabilities of the dependent proposal,
   and remove the probability of those models (as update_tree() does with
   the independent probabilities); the indicators of each model are reset
   (they were set once for all models, so that each model's path included
   the variables of the models before it) */
void update_tree_AMC(SEXP modelspace, struct Node *tree, SEXP modeldim,
                     struct Var *vars, int k, int p, int n, int first, int kt,
                     int *model, double *real_model, double *marg_probs,
                     double *Cov, double delta, SEXP Rparents)
{
  int i, m, bit;
  double prone, pigamma, przero;
  SEXP model_m;
  struct Node *branch;

  for (m = first;  m <= kt; m++) {
    branch = tree;
    model_m = VECTOR_ELT(modelspace, m);
    memset(model, 0, p * sizeof(int));
    for (i = 0; i < INTEGER(modeldim)[m]; i++)
      model[INTEGER(model_m)[i]] = 1;
    for (i = 0; i < n; i++) real_model[i] = (double) model[vars[i].index];

    pigamma = 0.0;
    for (i = 0; i < n; i++) {
      if (branch->update != kt) {
        branch->prob = node_prob_AMC(model, real_model, i, vars, n, Rparents,
                                     marg_probs, Cov, delta);
        branch->base = branch->prob;
        branch->update = kt;
      }
      bit = model[vars[i].index];
      if (bit ==  1)  {
        pigamma += log(branch->prob);
        branch = branch->one;
      } else {
        pigamma += log(1.0 - branch->prob);
        branch = branch->zero;
      }
    }

    branch = tree;
    for (i = 0; i < n; i++) {
      bit = model[vars[i].index];
      if (bit == 1) {
        prone = (branch->prob - exp(pigamma));
        przero = 1.0 - branch->prob;
        pigamma -= log(branch->prob);
      } else {
        prone = branch->prob;
        przero = 1.0 - branch->prob  - exp(pigamma);
        pigamma -= log(1.0 - branch->prob);
      }
      if  (prone <= 0.0 )  prone = 0.;
      if  (przero <= 0.0 )  przero = 0.;
      branch->prob  = prone/(prone + przero);
      if (prone <= 0.0) branch->prob = 0.;

      if (bit == 1) branch = branch->one;
      else branch = branch->zero;
    }
  }
  mark_sampled_models(modelspace, modeldim, tree, vars, p, n, first, kt, model);
  (void) k;
}

/* GetNextModel_swop() with the dependent proposal: a node created on the
   way down has the conditional probability given its path, rather than
   the independent probability of its variable */
void GetNextModel_swop_AMC(NODEPTR branch, struct Var *vars, int *model,
                           int n, int m, double *pigamma, SEXP modeldim,
                           SEXP Rparents, double *real_model,
                           double *marg_probs, double *Cov, double delta)
{
  for (int i = 0; i < n; i++) {
    pigamma[i] = 1.0;
    int bit = withprob(branch->prob);
    model[vars[i].index] = bit;
    real_model[i] = (double) bit;
    INTEGER(modeldim)[m] += bit;
    if (bit == 1) {
      for (int j = 0; j <= i; j++) pigamma[j] *= branch->prob;
      if (i < n-1 && branch->one == NULL)
        branch->one = make_node(node_prob_AMC(model, real_model, i+1, vars, n,
                                              Rparents, marg_probs, Cov, delta));
      if (i == n-1 && branch->one == NULL) branch->one = make_node(0.0);
      branch = branch->one;
    } else {
      for (int j = 0; j <= i; j++) pigamma[j] *= (1.0 - branch->prob);
      if (i < n-1 && branch->zero == NULL)
        branch->zero = make_node(node_prob_AMC(model, real_model, i+1, vars, n,
                                               Rparents, marg_probs, Cov, delta));
      if (i == n-1 && branch->zero == NULL) branch->zero = make_node(0.0);
      branch = branch->zero;
    }
  }
}

/* log q of each of models 0, ..., k - 1 under the dependent proposal: the
   sum over the variables of the log conditional probabilities (on the log
   scale, as the product underflows for large p) */
void compute_sampleprobs_modelspace_AMC(SEXP modelspace, SEXP modeldim,
                                        SEXP Rlogq, struct Var *vars, int n,
                                        int p, int k, int *model,
                                        double *real_model, double *marg_probs,
                                        double *Cov, double delta,
                                        SEXP Rparents)
{
  for (int m = 0; m < k; m++) {
    SEXP model_m = VECTOR_ELT(modelspace, m);
    memset(model, 0, p * sizeof(int));
    for (int i = 0; i < INTEGER(modeldim)[m]; i++) model[INTEGER(model_m)[i]] = 1;
    for (int i = 0; i < n; i++) real_model[i] = (double) model[vars[i].index];
    double logq = 0.0;
    for (int i = 0; i < n; i++) {
      double pr = node_prob_AMC(model, real_model, i, vars, n, Rparents,
                                marg_probs, Cov, delta);
      logq += (model[vars[i].index] == 1) ? log(pr) : log1p(-pr);
    }
    REAL(Rlogq)[m] = logq;
  }
}

/* q under the independent tree of MCMC+BAS: the probability of including
   vars[level] at a node is the one update_tree() gives the node,
   got_parents(): the sampling probability vars[level].prob of the tree, or
   with heredity constraints (force.heredity) 0 if a parent is missing and 1
   if a level of the same factor is included, so that q is a distribution
   over the models that satisfy the constraints.  q was the product of the
   Bernoulli probabilities Rprobs, the marginal inclusion probabilities of
   the models sampled, which are not those of the tree (they are 0 for a
   variable not visited, where the tree has at least 0.025) and which
   ignored the constraints: the models of the BAS stage that included such
   a variable had q = 0 and were left out of BFPS, and with constraints q
   summed to much less than 1 over the models allowed, so that BFPS
   estimated a missing mass of about 1. */
void compute_sampleprobs_modelspace_tree(SEXP modelspace, SEXP modeldim,
                                         SEXP Rlogq, struct Var *vars,
                                         int n, int p, int k, int *model,
                                         SEXP Rparents)
{
  for (int m = 0; m < k; m++) {
    SEXP model_m = VECTOR_ELT(modelspace, m);
    memset(model, 0, p * sizeof(int));
    for (int i = 0; i < INTEGER(modeldim)[m]; i++) model[INTEGER(model_m)[i]] = 1;
    double logq = 0.0;
    for (int i = 0; i < n; i++) {
      double pr = got_parents(model, Rparents, i, vars, n);
      logq += (model[vars[i].index] == 1) ? log(pr) : log1p(-pr);
    }
    REAL(Rlogq)[m] = logq;
  }
}

/* the mass of the nodes of the tree (the paths of the sampled models)
   that include their variable: node->prob is the probability of including
   vars[i] given the path to the node and that the model was not sampled,
   and w the probability of that path given that the model was not
   sampled */
static void tree_explored_marginals(NODEPTR node, int i, double w,
                                    struct Var *vars, int n, double *U)
{
  if (node == NULL || i >= n || w <= 0.0) return;
  double pr = node->prob;
  U[vars[i].index] += w * pr;
  tree_explored_marginals(node->one, i + 1, w * pr, vars, n, U);
  tree_explored_marginals(node->zero, i + 1, w * (1.0 - pr), vars, n, U);
}

/* The marginals P_q(gamma_j = 1) of q (Pq of BFPS) for the BAS stage of
   MCMC+BAS, from its tree.  Sampling without replacement leaves on each
   node the probability of including its variable given the path to the
   node and that the model was not sampled: the tree holds q restricted to
   the models not sampled, divided by R = 1 - sum_S q.  Then

     P_q(gamma_j = 1) = sum_S q_i gamma_ij + R U_j,
     U_j = P_q(gamma_j = 1 | not sampled),

   and U_j is the sum over the nodes of the tree at the level of j of their
   mass times their probability (exact), plus the mass of the branches that
   no sampled model took above that level, where q is the proposal given
   the path: estimated by nsim draws that descend the tree and continue
   from where they leave it with the probabilities of the proposal
   (node_prob_AMC() for the dependent tree, got_parents() for the
   independent tree with heredity), averaging those probabilities
   (Rao-Blackwellized).  The Monte Carlo error is a fraction of R, where
   simulating P_q from the root had an error of order 1/sqrt(nsim)
   whatever R, often larger than R itself; Pq is exact when every model is
   sampled.  The tree must have been updated for every sampled model (as
   the BAS stage does), with the probabilities that give logq.  'model'
   holds the variables that are not sampled (j >= n in vars). */
void tree_marginals_unsampled(NODEPTR tree, SEXP modelspace, SEXP modeldim,
                              double *logq, int k, struct Var *vars, int n,
                              int p, SEXP Rparents, int dependent,
                              double *marg_probs, double *Cov, double delta,
                              int nsim, int *model, double *Pq)
{
  double *real_model = (double *) R_alloc(n + 1, sizeof(double));
  double *sqg = (double *) R_alloc(p, sizeof(double));
  double *U = (double *) R_alloc(p, sizeof(double));
  double sumq = 0.0;
  memset(sqg, 0, p * sizeof(double));
  memset(U, 0, p * sizeof(double));
  for (int m = 0; m < k; m++) {
    double q = exp(logq[m]);
    if (q <= 0.0) continue;
    int *model_m = INTEGER(VECTOR_ELT(modelspace, m));
    sumq += q;
    for (int i = 0; i < INTEGER(modeldim)[m]; i++) sqg[model_m[i]] += q;
  }
  double R = fmax(0.0, 1.0 - sumq);
  if (R > 0.0) {
    tree_explored_marginals(tree, 0, 1.0, vars, n, U);
    double *sumprob = (double *) R_alloc(p, sizeof(double));
    memset(sumprob, 0, p * sizeof(double));
    for (int s = 0; s < nsim; s++) {
      NODEPTR node = tree;
      int i = 0, bit;
      for (; i < n && node != NULL; i++) {
        bit = withprob(node->prob);
        model[vars[i].index] = bit;
        real_model[i] = (double) bit;
        node = (bit == 1) ? node->one : node->zero;
      }
      for (; i < n; i++) {
        double pr = dependent ?
          node_prob_AMC(model, real_model, i, vars, n, Rparents, marg_probs,
                        Cov, delta) :
          got_parents(model, Rparents, i, vars, n);
        sumprob[vars[i].index] += pr;
        bit = withprob(pr);
        model[vars[i].index] = bit;
        real_model[i] = (double) bit;
      }
    }
    for (int i = 0; i < n; i++)
      U[vars[i].index] += sumprob[vars[i].index] / (double) nsim;
  }
  for (int i = 0; i < n; i++) {
    int j = vars[i].index;
    Pq[j] = sqg[j] + R * fmin(1.0, U[j]);
  }
  for (int i = n; i < p; i++) Pq[vars[i].index] = (double) model[vars[i].index];
}

void CreateTree_with_pigamma(NODEPTR branch, struct Var *vars,
                             int *bestmodel, int *model, int n,
                             int m, SEXP modeldim, double *pigamma,
                             SEXP Rparents) {
  double prob_parents;
  for (int i = 0; i< n; i++) {
    pigamma[i] = 1.0;
    int bit =  bestmodel[vars[i].index];
    model[vars[i].index] = bit;
    INTEGER(modeldim)[m]  += bit;
    if (bit == 1) {
      for (int j=0; j<=i; j++)  pigamma[j] *= branch->prob;
      if (i < n-1 && branch->one == NULL) {
        prob_parents = got_parents(bestmodel, Rparents, i+1, vars, n);
        branch->one = make_node(prob_parents);
      }
      if (i == n-1 && branch->one == NULL) {
        branch->one = make_node(0.0);
      }
      branch = branch->one;
    }
    else {
      for (int j=0; j<=i; j++)  pigamma[j] *= (1.0 - branch->prob);
      if (i < n-1 && branch->zero == NULL) {
        prob_parents = got_parents(bestmodel, Rparents, i+1, vars,n);
        branch->zero = make_node(prob_parents);
      }
      if (i == n-1 && branch->zero == NULL)
        branch->zero = make_node(0.0);
      branch = branch->zero;
    }
  }
  /* the leaf of the initial model records where it is stored, as in
     insert_model_tree(); it was left at -1 (make_node()), so that when the
     MCMC stage of "MCMC+BAS" proposed the initial model again it read
     logmarg[-1] and priorprobs[-1], whose prior probability of 0 meant the
     chain never returned to its initial model */
  branch->where = m;
}

void Substract_visited_probability_mass(NODEPTR branch, struct Var *vars, int *model, int n, int m,  double *pigamma, double eps) {
  NODEPTR tree = branch;
  for (int i = 0; i < n; i++) {
    int bit = model[vars[i].index];
    double prone = branch->prob;
    if (bit == 1) prone -= pigamma[i];
    double denom = 1.0 - pigamma[i];
    if (denom <= 0.0) {
/*      
      // # nocov start
      // should not be feasible
      if (denom < 0.0) {
        Rprintf("neg denominator %le %le %le !!!\n", pigamma, denom, prone);
        if (branch->prob < 0.0 && branch->prob < 1.0) {
          Rprintf("non extreme %le\n", branch->prob);
        }
        // # nocov end
      }
 */
      denom = 0.0;
    }
    else {
      if  (prone <= 0)  prone = 0.0;
      if  (prone > denom)  {
        if (prone <= eps) prone = 0.0;
        else prone = 1.0;
        /* Rprintf("prone > 1 %le %le %le %le !!!\n", pigamma, denom, prone, eps);*/
      }
      else prone = prone/denom;
    }
    // # nocov start
    // should not get here
    if (prone > 1.0 || prone < 0.0) {
      error("line 289: in tree-strutures.c sampling probability greater than 1\n");
    //  Rprintf("%d %d Probability > 1!!! %le %le  %le %le \n",
    //           m, i, prone, branch->prob, denom, pigamma);
    }
    // # nocov end
    branch->prob  = prone;
    if (bit == 1) branch = branch->one;
    else  branch = branch->zero;
  }
  mark_sampled_model(tree, vars, model, n);
}

/* draw a model from the adaptive proposal q, the product of the
   conditional Bernoulli probabilities in the order of vars, and return
   log q (-Inf if the model violates the heredity constraints); on the log
   scale, as q underflows for large p */
double GetNextModel_AMC(struct Var *vars,
                        int *model, int n, int m, SEXP modeldim,
                        SEXP Rparents, double *real_model, double*marg_probs, 
                        double *Cov, double delta, double *sumprob) {
  double logq = 0.0, prob = 0;
  int bit, missing_parent = 0, heredity = has_heredity(Rparents);
  
  for (int i = 0; i< n; i++) {
    
    prob = cond_prob(real_model,i, n, marg_probs,Cov, delta);
    /* the conditional probabilities used, whose averages over the draws
       estimate the marginal P_q(gamma_j = 1) of the proposal
       (Rao-Blackwellized; within [delta, 1 - delta]) */
    if (sumprob != NULL) sumprob[vars[i].index] += prob;
    bit = withprob(prob);
    model[vars[i].index] = bit;
    real_model[i] = (double) model[vars[i].index];
    
    logq += (bit == 1) ? log(prob) : log1p(-prob);
    /* a variable without one of its parents (got_parents() is 0); without
       constraints got_parents() is the variable's initial probability, and
       the product of those, used here before, underflowed to 0 for large p
       (about 1000 variables), which rejected every model proposed */
    if (heredity && i < n-1 &&
        got_parents(model, Rparents, i+1, vars, n) <= 0.0) missing_parent = 1;
  }
  if (missing_parent) logq = R_NegInf;
  return(logq);
}

void GetNextModel_swop(NODEPTR branch, struct Var *vars,
                       int *model, int n, int m,  double *pigamma,
                       double problocal, SEXP modeldim, int *bestmodel,
                       SEXP Rparents) {
  double prob_parents = 1.0;
  for (int i = 0; i< n; i++) {
    pigamma[i] = 1.0;
    int bit =  withprob(branch->prob);
    
    model[vars[i].index] = bit;
    INTEGER(modeldim)[m]  += bit;
    
    if (bit == 1) {
      for (int j=0; j<=i; j++) {
        pigamma[j] *= branch->prob; } // calculate probabilty of model
      if (i < n-1 && branch->one == NULL) {
        //  add new branch
        //  check if parents
        prob_parents =  got_parents(model, Rparents, i+1, vars,n);
        branch->one = make_node(prob_parents);
      }
      if (i == n-1 && branch->one == NULL) branch->one = make_node(0.0);
      branch = branch->one;
    } else {
      for (int j=0; j<=i; j++)  pigamma[j] *= (1.0 - branch->prob);
      if (i < n-1 && branch->zero == NULL)
      {
        //  add new branch
        //  check if parents
        prob_parents =  got_parents(model, Rparents, i+1, vars, n);
        branch->zero = make_node(prob_parents);
      }
      if (i == n-1 && branch->zero == NULL) branch->zero = make_node(0.0);
      branch = branch->zero;
    }
  }
}

double got_parents(int *model, SEXP Rparents, int level, struct Var *var, int nsure)
{ double prob=1.0, *parents;
  int j=0, p, nsibs=0;
  
  int *dims = INTEGER(getAttrib(Rparents,R_DimSymbol));
  p = dims[0];
  if (p  == 1) {
    prob = var[level].prob;
  }
  else {
    parents = REAL(Rparents);
    // Rprintf("level %d\n", level);
    //
    // Check the variables that are always included first
    
    for (j = nsure, nsibs= 0, prob=1.0; j < p;  j++) {
      if ((parents[var[level].index + p*var[j].index]) == 1.0) {
        if (model[var[j].index] == 0) {
          // missing parent so probability of model is 0
          prob *= 0.0;  // # nocov
          }
        if (model[var[j].index] == 1) {
          // got parent so probability of variable is 1
          prob *= 1.0;
          nsibs += parents[var[j].index + p*var[level].index];
        }
      }
    }
    
    // now check the rest
    if (prob > 0.0) {
      //for (j=0, nsibs=0, prob=1.0; j < level; j++) {
      for (j=0; j < level; j++) {
        if ((parents[var[level].index + p*var[j].index]) == 1.0) {
          if (model[var[j].index] == 0) {
            // missing parent so probability of model is 0
            prob *= 0.0;}
          if (model[var[j].index] == 1) {
            // got parent so probability doesn't change
            prob *= 1.0;
            nsibs += parents[var[j].index + p*var[level].index];
          }
        }
        /*    Rprintf("%d pos %d, index %d, parents %lf, model %d nsibs %d, prob %lf\n",
         j, var[j].index,var[level].index,parents[var[level].index + p*var[j].index],
         model[var[j].index], nsibs, prob);
         */
      }
      if ((nsibs == 0) && (prob > 0.0))  prob = var[level].prob;
    }
  }
  
  
  //  Rprintf("Prob 1 = %lf\n", prob);
  return(prob);
}


int *GetModel_m(SEXP Rmodel_m, int *model, int p) {
  int *model_m = INTEGER(Rmodel_m);
  for (int j = 0, l=0; j < p; j++) {
    if (model[j] == 1) {
      model_m[l++] = j;
    }
  }
  return model_m;
}

void CreateTree(NODEPTR branch, struct Var *vars, int *bestmodel,
                int *model, int n, int m, SEXP modeldim, SEXP Rparents) {
  for (int i = 0; i< n; i++) {
    int bit =  bestmodel[vars[i].index];
    if (bit == 1) {
      if (i < n-1 && branch->one == NULL)
        branch->one = make_node(-1.0);
      if (i == n-1 && branch->one == NULL)
        branch->one = make_node(0.0);
      branch = branch->one;
    } else {
      if (i < n-1 && branch->zero == NULL)
        branch->zero = make_node(-1.0);
      if (i == n-1 && branch->zero == NULL)
        branch->zero = make_node(0.0);
      branch = branch->zero;
    }
    model[vars[i].index] = bit;
    INTEGER(modeldim)[m]  += bit;
    branch->where = 0;
  }
}
//caller is responsible to call UNPROTECT(2);
double FitModel(SEXP Rcoef_m, SEXP Rse_m, double *XtY, XtXmat *XtX, int *model_m,
                double *XtYwork, double *XtXwork, double yty, double SSY, int pmodel, int p,
                int nobs, int m, double *pmse_m, int *rank_m, int pivot, double tol) {
  
  double *coefficients = REAL(Rcoef_m);
  double *se_m = REAL(Rse_m);
  
  
  XtXwork = xtx_work(XtX, (size_t) pmodel * pmodel, 0);
  for (int j=0; j < pmodel; j++) { //subsetting matrix (the upper triangle is used)
    XtYwork[j] = XtY[model_m[j]];
    for  ( int i = 0; i < pmodel; i++) {
      XtXwork[j*pmodel + i] = (i <= j) ? xtx_el(XtX, model_m[i], model_m[j]) : 0.0;
    }
  }
  *pmse_m = yty;
  memcpy(coefficients, XtYwork, sizeof(double)*pmodel);
  
  if (pivot == 1) {
    *rank_m = cholregpivot(XtYwork, XtXwork, coefficients, se_m, pmse_m, pmodel, nobs, pivot, tol);
  }
  else {
    cholreg(XtYwork, XtXwork, coefficients, se_m, pmse_m, pmodel, nobs);
    *rank_m = pmodel;
  }
  
  double R2_m = 1.0 - (*pmse_m * (double) ( nobs - *rank_m))/SSY;
  //	 Rprintf("R2 = %lf, mse = %lf, rank = %d\n", R2_m, *pmse_m, *rank_m);
  if (R2_m < 0.0 || *rank_m == 1) R2_m = 0.0;
  
  return R2_m;
}

void SetModel_glm(SEXP glm_fit, SEXP Rmodel_m, SEXP beta, SEXP se, SEXP modelspace,
                  SEXP deviance, SEXP R2, SEXP Q, SEXP Rintercept, 
                  double logprior_m, SEXP sampleprobs, SEXP logmarg, SEXP shrinkage, SEXP priorprobs,
                  int m) {
  
  REAL(logmarg)[m] = REAL(getListElement(getListElement(glm_fit, "lpy"),"lpY"))[0];
  REAL(shrinkage)[m] = REAL(getListElement(getListElement(glm_fit, "lpy"),
                                    "shrinkage"))[0];
  
  REAL(sampleprobs)[m] = 0.0;
  REAL(priorprobs)[m] = logprior_m;
  
  if (bas_store_coef()) {
    SET_ELEMENT(beta, m, getListElement(getListElement(glm_fit, "fit"),"coefficients"));
    SET_ELEMENT(se, m, getListElement(getListElement(glm_fit, "fit"),"se"));
  }
  SET_ELEMENT(modelspace, m, Rmodel_m);
  
  /* R2 is recomputed in R for GLMs, so this slot carries the dispersion
     (NA for the binomial and Poisson families), which bas.glm() moves to
     the 'dispersion' component of the object (GitHub issue #106) */
  REAL(R2)[m] = REAL(getListElement(getListElement(glm_fit, "lpy"),"dispersion"))[0];
  REAL(deviance)[m] = REAL(getListElement(getListElement(glm_fit, "fit"),"deviance"))[0];
  REAL(Q)[m] = REAL(getListElement(getListElement(glm_fit, "lpy"),"Q"))[0];
  REAL(Rintercept)[m] = REAL(getListElement(getListElement(glm_fit, "lpy"),"intercept"))[0];
  UNPROTECT(2);
}


void SetModel_lm(double logmarg_m, double shrinkage_m, double logprior_m, 
                 SEXP sampleprobs, SEXP Rlogmarg, SEXP shrinkage, SEXP priorprobs,
                 SEXP Rcoef_m, SEXP Rse_m, SEXP Rmodel_m, double mse_m, double R2_m,
                 SEXP beta, SEXP se, SEXP modelspace, SEXP Rmse, SEXP R2, int m) {

  REAL(sampleprobs)[m] = 0.0;
  REAL(Rlogmarg)[m] = logmarg_m;
  REAL(shrinkage)[m] = shrinkage_m;
  REAL(priorprobs)[m] = logprior_m;
  
  if (bas_store_coef()) {
    SET_ELEMENT(beta, m, Rcoef_m);
    SET_ELEMENT(se, m, Rse_m);
  }
  SET_ELEMENT(modelspace, m, Rmodel_m);
  
  REAL(R2)[m] = R2_m;
  REAL(Rmse)[m] = mse_m;
  
  UNPROTECT(3);
}





