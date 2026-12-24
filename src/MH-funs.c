// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
#include "bas.h"

int has_heredity(SEXP Rparents) {
  return INTEGER(getAttrib(Rparents, R_DimSymbol))[0] > 1;
}

/* 1 if every column in the model has the columns it requires
   (Rparents[a, b] = 1: column a requires column b), 0 if not.  Proposals
   that do not move whole terms (AMCMC's) are checked with it: a model that
   breaks heredity has prior probability 0. */
int heredity_ok(const int *model, SEXP Rparents) {
  if (!has_heredity(Rparents)) return 1;
  int p = INTEGER(getAttrib(Rparents, R_DimSymbol))[0];
  const double *P = REAL(Rparents);
  for (int a = 0; a < p; a++) {
    if (model[a] != 1) continue;
    for (int b = 0; b < p; b++)
      if (model[b] != 1 && P[a + (size_t) p * b] == 1.0) return 0;
  }
  return 1;
}

/* The conditional probabilities p(gamma_j = 1 | gamma_{-j}, Y) of the
   variables vars[0..n-1] under heredity, from cond computed without it:
   flipping j alone gives a model with prior probability 0 when j is in and
   a column in the model requires it (cond = 1), or when j is out and a
   column it requires is out (cond = 0).  The model is assumed to satisfy
   heredity. */
void heredity_conditionals(const int *model, const struct Var *vars, int n,
                           SEXP Rparents, double *cond) {
  heredity_conditionals_lo(model, vars, n, Rparents, cond, NULL);
}

/* the same, and (lodds not NULL) the log odds of gamma_j = 1 set to +Inf or
   -Inf for the flips that break heredity (wTGS gives them probability 0) */
void heredity_conditionals_lo(const int *model, const struct Var *vars, int n,
                              SEXP Rparents, double *cond, double *lodds) {
  if (!has_heredity(Rparents)) return;
  int p = INTEGER(getAttrib(Rparents, R_DimSymbol))[0];
  const double *P = REAL(Rparents);
  for (int i = 0; i < n; i++) {
    int j = vars[i].index;
    if (model[j] == 1) {
      for (int a = 0; a < p; a++)
        if (a != j && model[a] == 1 && P[a + (size_t) p * j] == 1.0) {
          cond[i] = 1.0; if (lodds) lodds[i] = R_PosInf; break;
        }
    } else {
      for (int b = 0; b < p; b++)
        if (b != j && model[b] != 1 && P[j + (size_t) p * b] == 1.0) {
          cond[i] = 0.0; if (lodds) lodds[i] = R_NegInf; break;
        }
    }
  }
}

/* 1 if two columns require each other (the levels of a factor under
   heredity, which enter and leave together) */
int heredity_has_blocks(SEXP Rparents) {
  if (!has_heredity(Rparents)) return 0;
  int p = INTEGER(getAttrib(Rparents, R_DimSymbol))[0];
  const double *P = REAL(Rparents);
  for (int a = 0; a < p; a++)
    for (int b = a + 1; b < p; b++)
      if (P[a + (size_t) p * b] == 1.0 && P[b + (size_t) p * a] == 1.0) return 1;
  return 0;
}

/* Drops from the model the columns that require a column not in it
   (iterated: the largest submodel that satisfies heredity; the columns of a
   factor stay only if all are in), for a starting model drawn without the
   constraints: ASI draws its chains' initial models from the prior
   inclusion probability.  (Adding the required columns instead took a draw
   with half of the columns to nearly the full model, where ASI, flipping
   columns independently, was trapped with factors.)  Returns the number of
   columns in the model (of pmodel). */
int heredity_repair(int *model, int pmodel, SEXP Rparents) {
  int p = INTEGER(getAttrib(Rparents, R_DimSymbol))[0], pm = 0, changed = 1;
  if (has_heredity(Rparents)) {
    const double *P = REAL(Rparents);
    while (changed) {
      changed = 0;
      for (int a = 0; a < p; a++) {
        if (model[a] != 1) continue;
        for (int b = 0; b < p; b++)
          if (model[b] != 1 && P[a + p * b] == 1.0) { model[a] = 0; changed = 1; break; }
      }
    }
  }
  for (int a = 0; a < pmodel; a++) pm += model[a];
  return pm;
}

/* Proposals under heredity constraints (force.heredity = TRUE; GitHub issue
   #20) move whole terms: the block of columns of a factor, or one degree of
   poly().  A term can be added when the terms it requires are in the model,
   and dropped when no other term in the model requires it.  The previous
   proposals flipped a column and then added its parents or dropped its
   children, which has no reverse move of the same kind (from the null model
   to x1 + x2 + x1:x2 in one step, but not back), with a Metropolis-Hastings
   ratio of 1, so that the MCMC frequencies were biased towards models with
   interactions.  Here a move is chosen uniformly among the moves possible
   in the model, so the ratio of the proposal probabilities is the ratio of
   the numbers of moves.  Parents[i + p j] is 1 when column i requires
   column j; the columns of a factor require each other. */
static int same_block(double *P, int p, int a, int b) {
  return a == b || (P[a + p * b] == 1.0 && P[b + p * a] == 1.0);
}

static void set_block(int *model, struct Var *vars, int n, double *P, int p,
                      int col, int value) {
  for (int i = 0; i < n; i++) {
    if (same_block(P, p, col, vars[i].index)) model[vars[i].index] = value;
  }
}

/* the term of column col can be added (if it is out) or dropped (if in) */
static int term_movable(int *model, double *P, int p, int col) {
  if (model[col] == 0) {
    for (int c = 0; c < p; c++)
      if (P[col + p * c] == 1.0 && model[c] == 0 && !same_block(P, p, col, c))
        return 0;
  } else {
    for (int k = 0; k < p; k++)
      if (model[k] == 1 && P[k + p * col] == 1.0 && !same_block(P, p, col, k))
        return 0;
  }
  return 1;
}

/* the terms (by their first sampled column) that can be moved: added
   (want = 0), dropped (want = 1) or either (want = -1), except the term of
   column exclude; returns their number, listed in list */
static int term_moves(int *model, struct Var *vars, int n, double *P, int p,
                      int *list, int want, int exclude) {
  int k = 0;
  for (int i = 0; i < n; i++) {
    int c = vars[i].index, first = 1;
    for (int j = 0; j < i && first; j++)
      if (same_block(P, p, c, vars[j].index)) first = 0;
    if (!first || (exclude >= 0 && same_block(P, p, c, exclude))) continue;
    if (want >= 0 && model[c] != want) continue;
    if (term_movable(model, P, p, c)) list[k++] = c;
  }
  return k;
}

/* add or drop a term (random walk), or swap a term in the model for one
   that is not (with probability problocal); returns the ratio of the
   proposal probabilities q(new -> old) / q(old -> new).  The model is not
   changed when there is no such move.  list needs space for n integers. */
double heredity_proposal(int *model, struct Var *vars, int n, double problocal,
                         SEXP Rparents, int *list) {
  int p = INTEGER(getAttrib(Rparents, R_DimSymbol))[0];
  double *P = REAL(Rparents);

  if (unif_rand() < problocal) {
    /* swap: drop r, then add a term a other than r */
    int nr = term_moves(model, vars, n, P, p, list, 1, -1);
    if (nr == 0) return 1.0;
    int r = list[(int) ftrunc(nr * unif_rand())];
    set_block(model, vars, n, P, p, r, 0);
    int na = term_moves(model, vars, n, P, p, list, 0, r);
    if (na == 0) {
      set_block(model, vars, n, P, p, r, 1);
      return 1.0;
    }
    int a = list[(int) ftrunc(na * unif_rand())];
    set_block(model, vars, n, P, p, a, 1);
    /* the reverse drops a and adds r back, among the same terms */
    int nr_new = term_moves(model, vars, n, P, p, list, 1, -1);
    return (double) nr / (double) nr_new;
  }
  int nm = term_moves(model, vars, n, P, p, list, -1, -1);
  if (nm == 0) return 1.0;
  int b = list[(int) ftrunc(nm * unif_rand())];
  set_block(model, vars, n, P, p, b, 1 - model[b]);
  int nm_new = term_moves(model, vars, n, P, p, list, -1, -1);
  return (double) nm / (double) nm_new;
}

double GetNextModelCandidate(int pmodel_old, int n, int n_sure, int *model, struct Var *vars, double problocal,
                             int *varin, int *varout, SEXP Rparents) {
  double MH = 1.0;
  if (has_heredity(Rparents)) {
    return heredity_proposal(model, vars, n, problocal, Rparents, varin);
  }
  if (pmodel_old == n_sure || pmodel_old == n_sure + n){
    MH =  random_walk_heredity(model, vars,  n, Rparents);
    MH =  1.0 - problocal;
  } else {
    if (unif_rand() < problocal) {
      // random
      MH =  random_switch_heredity(model, vars, n, pmodel_old, varin, varout, Rparents );
    } else {
      // Random walk proposal flip bit//
      MH =  random_walk_heredity(model, vars,  n, Rparents);
    }
  }
  return MH;
}


// # nocov start
// code below not being used internally - legacy?

double random_walk(int *model, struct Var *vars, int n) {
  int index;
  index = ftrunc(n*unif_rand());
  model[vars[index].index] = 1 - model[vars[index].index];
  return(1.0);
}

double random_switch(int *model, struct Var *vars, int n, int pmodel, int *varin, int *varout) {
  int  j, k, swapin, swapout, num_to_swap_in, num_to_swap_out;
  
  
  j = 0; k = 0;
  while (j < n && k < pmodel)
  {
    if (model[vars[j].index]==1) {varin[k] = vars[j].index; k++;}
    j++ ;
  }
  num_to_swap_in = k;
  j = 0; k = 0;
  
  while (j< n)
  {
    if (model[vars[j].index]==0) {varout[k] = vars[j].index; k++;}
    j++ ;
  }
  num_to_swap_out = k;
  
  swapin = ftrunc(unif_rand()*num_to_swap_in);    // swapin :corresponds to position of randomly chosen included variable
  swapout = ftrunc(unif_rand()*num_to_swap_out);  // swapout :corresponds to position of randomly chosen excluded variable
  
  model[varin[swapin]] = 0;
  model[varout[swapout]] =1;
  
  
  return(1.0);
}


// # nocov end

double random_walk_heredity(int *model, struct Var *vars, int n, SEXP Rparents) {
  int index,p,j;
  double *parents;
  
  parents = REAL(Rparents);
  
  index = ftrunc(n*unif_rand());
  model[vars[index].index] = 1 - model[vars[index].index];
  
  
  int *dims = INTEGER(getAttrib(Rparents,R_DimSymbol));
  p = dims[0];
  
  
  // # nocov start: with heredity constraints GetNextModelCandidate() uses
  // heredity_proposal()
  if (p > 1) {
    // force in parents
    //  Rprintf("%d %d %d %d\n",n,p,  vars[index].index, model[vars[index].index]);
    if (model[vars[index].index] == 1) {
      //  traverse row index of parents to add any missing parents/sibs
      for (j = 0; j < p; j++) {
        //     Rprintf("%d ", (int) parents[vars[index].index*p + j]);
        if (parents[vars[index].index + p*j] == 1.0) {
          model[j] =  model[vars[index].index];
        }
      }}
    else {
      //  to drop index, traverse column of parents to identify children/sibs
      //  that also need to be dropped.
      for (j = 0; j < p; j++) {
        //      Rprintf("%d ", (int) parents[vars[index].index + p*j]);
        if (parents[vars[index].index*p +j] == 1.0) {
          model[j] =  model[vars[index].index];
        } }
    }
    //    Rprintf("\n");
    
  }
  // # nocov end
  return(1.0);
}

double random_switch_heredity(int *model, struct Var *vars, int n,
                              int pmodel, int *varin, int *varout, SEXP Rparents)
{
  int  j, k, p, swapin, swapout, num_to_swap_in, num_to_swap_out;
  double *parents;
  
  j = 0; k = 0;
  while (j < n && k < pmodel)
  {
    if (model[vars[j].index]==1) {
      varin[k] = vars[j].index;
      k++;}
    j++ ;
  }
  num_to_swap_in = k;
  j = 0; k = 0;
  
  while (j< n)
  {
    if (model[vars[j].index]==0) {
      varout[k] = vars[j].index;
      k++;}
    j++ ;
  }
  num_to_swap_out = k;
  
  swapin = ftrunc(unif_rand()*num_to_swap_in);    // swapin :corresponds to position of randomly chosen included variable
  swapout = ftrunc(unif_rand()*num_to_swap_out);  // swapout :corresponds to position of randomly chosen excluded variable
  
  model[varin[swapin]] = 0;
  model[varout[swapout]] = 1;
  
  parents = REAL(Rparents);
  int *dims = INTEGER(getAttrib(Rparents,R_DimSymbol));
  p = dims[0];
  
  // force in parents and sibs of variable that was swapped in
  // # nocov start: with heredity constraints GetNextModelCandidate() uses
  // heredity_proposal()
  if (p > 1) {
    //  to drop swapin, traverse column of parents to identify children/sibs
    //  that also need to be dropped.  ignore others
    for (j = 0; j < p; j++) {
      if (parents[varin[swapin]*p +j] == 1.0)   model[j] = 0;
    }
    
    //  now traverse row of added variable in parents to add any missing parents/sibs
    for (j = 0; j < p; j++) {
      if (parents[varout[swapout] + p*j] == 1.0)   model[j] = 1;
    }
  }
  // # nocov end
  return(1.0);
}

double GetNextModelCandidate_AMC(int pmodel_old, int n, int n_sure, int *model, struct Var *vars, double problocal,
                             int *varin, int *varout, SEXP Rparents, double *marg_probs, double *U_inv) {
  double MH = 1.0;
  
  return MH;
}