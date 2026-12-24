// Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
// This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
// License text is available at https://www.gnu.org/licenses/gpl-3.0.html
// SPDX-License-Identifier: GPL-3.0
//
// before any R headers, or define in PKG_CPPFLAGS
#define USE_FC_LEN_T
#include <Rconfig.h>
#include <R_ext/BLAS.h>
#ifndef FCONE
# define FCONE
#endif

#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
// #include "mconf.h"
#include <math.h>
#include <string.h>
#include <float.h>
#include <limits.h>
#include <R.h>
#include <Rdefines.h>
#include <Rmath.h>
#include <Rinternals.h>
// #include <Defn.h>
#include <R_ext/Constants.h>
#include <R_ext/Applic.h>
#include <R_ext/Rdynload.h>

#include <R_ext/Lapack.h>
#include <R_ext/Linpack.h>

/* Defines from R/include/Defn.h */
NORET void UNIMPLEMENTED_TYPE(const char *s, SEXP x);
NORET void UNIMPLEMENTED_TYPEt(const char *s, SEXPTYPE t);

/* Defines. */
#define TRUE 1
#define FALSE 0
#define Bit unsigned char

/* Structs. */
struct Var {
  double prob;
  double logit;
  char flip;
  char leaveout;
  int index;
};

typedef struct Node *NODEPTR;

struct Node {
  double prob;
  /* the probability the node was given by the sampling distribution
     (before any mass was removed): 0 or 1 marks a branch that holds no
     model (heredity) */
  double base;
  /* 1 when every model below the node has been sampled */
  int done;
  int update;
  int counts_1;
  int counts_0;
  double logmarg;
  int where;
  NODEPTR zero;
  NODEPTR one;
};

typedef struct coefpriorstruc {
  const char *family;
  const char *class;
  double *hyper;
  double (*log_marginal_likelihood)(double dev, double regSS, int n, int p, int pgamma, double g, double *hyper);
  double (*shrinkage)(double dev,  double regSS, int n, int p, int pgamma, double g, double *hyper);
  double (*g)(double dev,  double regSS, int n, int p, int pgamma, double *hyper);
} coefdistptr;

//struct glmsfamily * make_glm_family(SEXP family);

typedef struct betapriorfamilystruc {
  const char *priorfamily;
  const char *samplingmodel;
  const char *priorclass;
  SEXP hyperparams;
  double (*logmarglik_fun)(SEXP hyperparams, int pmodel, double W, double loglik_mle, double logdet_Iintercept, int Laplace);
  double (*shrinkage_fun)(SEXP hyperparams, int pmodel, double W, int Laplace);
} betapriorptr;

betapriorptr * make_betaprior_structure(SEXP betaprior, SEXP glmfamily);

/* Subroutines. */

int *GetModel_m(SEXP Rmodel_m, int *model, int p);

void SetModel_glm(SEXP glm_fit, SEXP Rmodel_m, SEXP beta, SEXP se, SEXP modelspace,
                  SEXP deviance, SEXP R2, SEXP Q, SEXP Rintercept, 
                  double prior_m, SEXP sampleprobs, SEXP logmarg, SEXP shrinkage, SEXP priorprobs,
                  int m);

void SetModel_lm(double logmarg_m, double shrinkage_m, double prior_m,
                 SEXP sampleprobs, SEXP Rlogmarg, SEXP shrinkage, SEXP priorprobs, 
                 SEXP Rcoef_m, SEXP Rse_m, SEXP Rmodel_m, double mse_m, double R2_m,
                 SEXP beta, SEXP se, SEXP modelspace, SEXP mse, SEXP R2, int m);
void model_to_vec(int *model, int p, SEXP Rmodel);
double hyp2f1(double a, double b, double c, double x);
void compute_margprobs(SEXP modelspace, SEXP modeldim, SEXP Rmodelprobs, double *margprobs, int M, int p);
void compute_margprobs_file(SEXP modeldim, SEXP Rmodelprobs, double *margprobs, int k, int p, FILE *file, int *model);
double beta_binomial(int modeldim, int p, double *hyper);
double trunc_beta_binomial(int modeldim, int p, double *hyper);
double trunc_poisson(int modeldim, int p, double *hyper);
double trunc_power_prior(int modeldim, int p, double *hyper);
double Bernoulli(int *model, int p, double *hyper);
int no_prior_inclusion_is_1(int p, double *probs);
double compute_prior_probs(int *model, int modeldim, int p, SEXP modelprior, int noInclusionIs1);
void compute_margprobs_old(Bit **models, SEXP Rmodelprobs, double *margprobs, int k, int p);
void compute_modelprobs(SEXP modelprobs, SEXP logmarg, SEXP priorprobs,  int k);
void compute_FPS_estimates(int estimator, SEXP modelspace, SEXP modeldim,
                           SEXP Rlogmarg, SEXP Rlogprior, double *logq,
                           int *counts, int k, int p, double T, double *Pq,
                           double *modelprobs, double *bmaw, double *probne0,
                           double *logC, double *missing);
void set_bits(char *bits, int subset, int *pattern, int *position, int n);
int compare(struct Var *i, struct Var *j);
	/* For sim. */
double *makeprob(double *prob, double *y, double c, double w, double
		 sigma2, int p, int inc_int);
void update_tree(SEXP modelspace, struct Node *tree, SEXP modeldim, struct Var *vars,
                 int k, int p, int n, int kt, int *model, SEXP Rparents);
void update_tree_range(SEXP modelspace, struct Node *tree, SEXP modeldim,
                       struct Var *vars, int k, int p, int n, int first,
                       int kt, int *model, SEXP Rparents);
void update_tree_AMC(SEXP modelspace, struct Node *tree, SEXP modeldim,
                     struct Var *vars, int k, int p, int n, int first, int kt,
                     int *model, double *real_model, double *marg_probs,
                     double *Cov, double delta, SEXP Rparents);
double node_prob_AMC(int *model, double *real_model, int level,
                     struct Var *vars, int n, SEXP Rparents,
                     double *marg_probs, double *Cov, double delta);
void GetNextModel_swop_AMC(NODEPTR branch, struct Var *vars, int *model,
                           int n, int m, double *pigamma, SEXP modeldim,
                           SEXP Rparents, double *real_model,
                           double *marg_probs, double *Cov, double delta);
void compute_sampleprobs_modelspace_AMC(SEXP modelspace, SEXP modeldim,
                                        SEXP Rlogq, struct Var *vars, int n,
                                        int p, int k, int *model,
                                        double *real_model, double *marg_probs,
                                        double *Cov, double delta,
                                        SEXP Rparents);
void compute_sampleprobs_modelspace_tree(SEXP modelspace, SEXP modeldim,
                                         SEXP Rlogq, struct Var *vars,
                                         int n, int p, int k, int *model,
                                         SEXP Rparents);
void tree_marginals_unsampled(NODEPTR tree, SEXP modelspace, SEXP modeldim,
                              double *logq, int k, struct Var *vars, int n,
                              int p, SEXP Rparents, int dependent,
                              double *marg_probs, double *Cov, double delta,
                              int nsim, int *model, double *Pq);
  
void update_tree_file(struct Node *tree, SEXP modeldim, struct Var *vars, int k, int p, int n, int kt, FILE *file);
double random_switch_heredity(int *model, struct Var *vars, int n, int pmodel, int *varin, int *varout, SEXP Rparents);
double random_walk_heredity(int *model, struct Var *vars, int n, SEXP Rparents);
double random_switch(int *model, struct Var *vars, int n, int pmodel, int *varin, int *varout);
double random_walk(int *model, struct Var *vars, int n);
int update_probs(double *probs, struct Var *var, int m, int k, int p);
void print_subset(int subset, int rank, Bit **models, Bit *model,
		  double *subsetsum, int *pattern, int *position,
		  int n, struct Var *vars, int p);
int topk(Bit **models, double *prob, int k, struct Var *vars, int n, int p);
void do_insert(int child, double *subsetsum, int *queue);
int get_next(double *subsetsum, int *queue, int *queuesize);
void insert_children(int subset, double *list, double *subsetsum,
		     int *queue, int *queuesize, int *tablesize,
		     int *parent, int *pattern, int *position,
		     int *type, char *bits, int n);
void set_bits(char *bits, int subset, int *pattern, int *position, int n);
int sortvars(struct Var *vars, double *prob, int p);
void order_for_heredity(struct Var *vars, int n, SEXP Rparents);

void Lapack_chol2inv(double *cov, int p,double *covwork);
void F77_NAME(dpofa)(double *a, int *lda, int *n, int *info);
void F77_NAME(dposl)(double *a, int *lda, int *n, double  *b);
void F77_NAME(dpoco)(double *a, int *lda, int *n, double *rcond, double *z, int  *info);
void F77_NAME(dpodi)(double *a, int *lda, int *n, double *det,int  *job);
void F77_NAME(drsk)(char *UPLO, char *TRANS, int *N, int *K, double *ALPHA,
           double *A, int *LDA, double *BETA, double *C, int *LDC);

void  F77_NAME(dqrls)(double *x, int *n, int *p, double *y, int *inc, double *tol,
	    double *start, double *residuals, double *effects, int *rank,
	    int *pivot, double *qraux, double *work);

//void F77_NAME(dgtsv)( int *n, int *nrhs, double *dl, double *d, double *du, double *b, double *ldb, int *info);

/*  Following defined in R_ext/BLAS.h

double ddot_(int *n, double *x, int *incx, double *y, int *incy);
void dcopy_(int *n, double *x, int *incx, double *y, int *incy);
void dsymv_(const char *uplo, int *n, double *alpha, double *A, int *lda, double *X, int *incx, double *beta, double *Y, int *incy);
void dsyrk_(const char *uplo, const char *trans,
		const int *n, const int *k,
		const double *alpha, const double *a, const int *lda,
		const double *beta, double *c, const int *ldc);
void dgemv_(const char *trans, int *m, int *n, double *alpha, double *A,
            int *lda, double  *x, int *incx, double *beta, double *y,
            int *incy);

*/

int cholregpivot(double *XtY, double *XtX, double *coefficients,double *se, double *mse,  int p, int n, int pivot, double tol);
void cholreg(double *XtY, double *XtX, double *coefficients,double *se, double *mse,  int p, int n);
double quadform (double *bwork, double *R,  int p);
double **matalloc(int das,int dbs);
int **imatalloc(int das,int dbs);
unsigned char **cmatalloc(int das,int dbs);
void  freechmat(unsigned char **mat, int  nr);
void  freemat(double **mat, int  nr);
double *vecalloc(int das);
int *ivecalloc(int das);
int withprob(double p);
void olsreg(double *Y, double *Xmat, double *coefficients, double *se, double *mse, int *p, int *n, int *pivot,double *qraux, double *work, double *residuals, double *effects, double *v, double *betaols);
void gexpectations(int p, int pmodel, int nobs, double R2, double alpha,
int method, double R2Full, double SSY, double *logmarg, double *shrinkage);
void posroot(double a, double b, double c, double *root, double *status);
double logBF_gprior(double Rsquare, int n,  int p, double g);
double logBF_hyperGprior(double R2, int n, int p, double alpha);
double logBF_hyperGprior_laplace(double R2,  int n, int p, double alpha);
double shrinkage_hyperg(double Rsquare, int n, int p, double alpha);
double shrinkage_laplace(double Rsquare, int n, int p, double alpha);
double shrinkage_EB_local(double Rsquare, int n, int p, double alpha);
double logBF_intrinsic_hyperGprior(double Rsquare, double RSquareFull, int n, int p, int pm, double alpha);
double logBF_EB(double Rsquare, int n, int p, double alpha);
double LogBF_ZS_full(double r2full, double r2curr, int n, int ptotal, int d);
double LogBF_ZS_null(double R2, int n, int d);
#define GMIX_JZS 0
#define GMIX_HYPERG 1
#define GMIX_HYPERG_N 2
void gmix_shrinkage_moments(int prior, double R2, int n, int d, double alpha,
                            double *shrinkage, double *shrinkage2);

/* prior codes of bas.lm() for the ridge priors (lm_ridge.c) */
#define RIDGE_FIXED 10
#define RIDGE_HALF_CAUCHY 11
#define RIDGE_HYPER_G 12
#define IS_RIDGE(m) ((m) >= RIDGE_FIXED && (m) <= RIDGE_HYPER_G)
void gmix_logmarg_shrinkage(int prior, double R2, int n, int d, double alpha,
                            double *logmarg, double *shrinkage);
double log1pExp(double x);
double E_ZS_approx_null(double R2, int n, int d);
void phi1(double *a, double *b, double *c, double *x, double *y, int *div, double *scale, double*phi, 
             int *npara);
void phi1_density(double *u, int n, SEXP Rtheta);
double tcch_int(double a, double b, double r, double s, double v,  double k);
double log_tcch_integral(double a, double b, double r, double s, double v,
                         double theta);
double log_tcch2_integral(double a, double b, double r, double s, double v,
                          double theta, double r2, double theta2);
void tcch(double *a, double *b, double *r, double *s, double *v, double *theta, double *tcch, int *npara);
double phi1_int(double a, double b, double c, double x, double y, int div, double scale);
double BIC(double Rsquare, int n,  int p, double SSY);
double AIC(double Rsquare, int n,  int p, double SSY);
NODEPTR make_node(double pr);
void mark_sampled_model(NODEPTR tree, struct Var *vars, int *model, int n);
void mark_sampled_models(SEXP modelspace, SEXP modeldim, NODEPTR tree,
                         struct Var *vars, int p, int n, int first, int kt,
                         int *model);
SEXP getListElement(SEXP list, char *str);
/* X'X of the (weighted) design: dense, its upper triangle (p x p), or, when
   that would take more than getOption("BAS.xtx.mb") MB (default 512) and
   the sampler allows it, lazy: an element is a column of X'X kept by
   xtx_column() (X'x_j, O(np), for the variables of the models whose
   conditionals are computed) or else the dot product x_a'x_b (O(n)).
   Read it with xtx_el().  work: the workspace for
   the X'X of a model (q x q), grown by xtx_work(); work2 the same for
   asi_conditionals() */
typedef struct XtXmat {
  int p, n;
  double *dense;
  const double *X;
  double **col;
  int ncol;
  double *work, *work2;
  size_t wcap, wcap2;
} XtXmat;
const double *xtx_column(XtXmat *M, int j);
double *xtx_work(XtXmat *M, size_t len, int which);
void xtx_prepare(XtXmat *M, const int *model_m, int pmodel);
static inline double xtx_el(XtXmat *M, int a, int b) {
  if (M->dense != NULL)
    return (a <= b) ? M->dense[(size_t) b * M->p + a] : M->dense[(size_t) a * M->p + b];
  if (M->col[b] != NULL) return M->col[b][a];
  if (M->col[a] != NULL) return M->col[a][b];
  int inc = 1;
  return F77_NAME(ddot)(&M->n, M->X + (size_t) a * M->n, &inc, M->X + (size_t) b * M->n, &inc);
}
void PrecomputeData(double *Xwork, double *Ywork, double *wts, double **pXtXwork, double **pXtYwork, XtXmat **pXtX, double **pXtY, double *yty, double *SSY, int p, int nobs, int allow_lazy);

double CalculateRSquareFull(double *XtY, XtXmat *XtX, double *XtXwork, double *XtYwork, SEXP Rcoef_m, SEXP Rse_m, int p, int nobs, double yty, double SSY);




// CCH family
double CCH_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglike_mle, double logdet_Iintercept, int Laplace);
double CCH_glm_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace);
// Robust

double robust_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglik_mle, double logdet_Iintercept, int Laplace );
double robust_glm_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace );

double tCCH_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglik_mle, double logdet_Iintercept, int Laplace );
double tCCH_glm_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace );
double HyperTwo(double a, double b, double c, double x, double y);

double intrinsic_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglik_mle, double logdet_Iintercept, int Laplace );
double intrinsic_glm_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace );
double Jeffreys_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglike_mle, double logdet_Iintercept, int Laplace);
double TG_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglik_mle, double logdet_Iintercept, int Laplace );
double TG_glm_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace );

double EB_local_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglik_mle, double logdet_Iintercept, int Laplace );
double EB_local_glm_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace );

double betaprime_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglik_mle, double logdet_Iintercept, int Laplace );
double betaprime_glm_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace );

// BIC, AIC,...
double IC_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglike_mle, double logdet_Iintercept, int Laplace);
double IC_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace);
// g-prior
double g_prior_glm_logmarg(SEXP hyperparams, int pmodel, double W, double loglike_mle, double logdet_Iintercept, int Laplace);
double g_prior_shrinkage(SEXP hyperparams, int pmodel, double W, int Laplace);
// test-based BF
double testBF_prior_glm_logmarg(SEXP hyperparams, int pmodel, double W,
                                double loglik_mle, double logdet_Iintercept,
                                int Laplace );

double no_shrinkage(double dev,  double regSS, int n, int p, int pgamma, double g,  double *hyper);
double no_g(double dev,  double regSS, int n, int p, int pgamma, double *hyper);
double log_marginal_likelihood_IC(double dev, double regSS, int n, int p, int pgamma, double g, double *hyper) ;


extern double loghyperg1F1(double, double, double, int);
extern double shrinkage_chg(double a, double b, double Q, int laplace);

#ifndef R_STATS_FAMILY_H
#define R_STATS_FAMILY_H


// from r-source/src/statsErr.h

/*
#undef _
#ifdef ENABLE_NLS
#include <libintl.h>
#define _(String) dgettext ("stats", String)
#else
#define _(String) (String)
#endif
*/

//struct glmsfamily * make_glm_family(SEXP family);

typedef struct glmfamilystruc {
  const char *family;
  const char *link;
  void (*mu_eta)(double *eta, double *mu, int n);
  void (*linkfun)(double *mu, double *eta, int n);
  void (*variance)(double * mu, double *var, int n);
  void (*dev_resids)(double *y, double *mu, double *weights, double *resids, int n);
  void (*linkinv)(double *eta, double *mu, int n);
  void (*initialize)(double *Y, double *mu, double *weights, int n);
  double (*dispersion)(double *resid,  double *weights, int n, int rank);
  void (*info_matrix) (double *y, double *mu, double *weights, double *var, int n);
  double (*loglik) (double *y, double *mu, double *weights, double devb, int n);
  /* families with an unknown dispersion phi (Gaussian and Gamma; GitHub
     issue #106): 0 for a known dispersion (binomial, Poisson), 1 to
     integrate phi out under the reference prior 1/phi, 2 for the empirical
     Bayes (marginal maximum likelihood) estimate of phi */
  int dispersion_method;
  /* negative binomial (NB2): theta, NA if it is estimated for each model
     (estimate_theta = 1) or integrated over (estimate_theta = 2) */
  double theta;
  int estimate_theta;
  /* exact log-likelihood in phi minus its saddlepoint form, as a function
     of phi only (Gamma); NULL if the saddlepoint form is exact (Gaussian) */
  double (*phi_correction) (double phi, double *weights, int n);
  /* the same as a function of t = log(phi), with its first and second
     derivatives (if R1 is not NULL) */
  void (*phi_correction_t) (double t, double *weights, int n, double *R,
                            double *R1, double *R2);
  /* log-likelihood at the MLEs of the coefficients as a function of phi,
     with prior weights w as in a(phi) = phi / w */
  double (*loglik_phi) (double *y, double *mu, double *weights, double devb,
                        double phi, int n);
  /* the term sum_i -0.5 log(2 pi V(y_i) / w_i) of the saddlepoint
     (extended quasi-likelihood) approximation to the log-likelihood,
     which does not depend on the model */
  double (*eql_logconst) (double *y, double *weights, int n);
} glmstptr;

glmstptr * make_glmfamily_structure(SEXP family);
double dispersion_glm_logmarg(struct betapriorfamilystruc *bp, glmstptr *fam,
                              double *Y, double *mu, double *w, int n,
                              int pmodel, double D, double Q,
                              double logdet_Iintercept, double *shrinkage,
                              double *disp);

// Gaussian family (identity link), used to check the results for unknown
// dispersion against bas.lm (GitHub issue #106)
double gaussian_loglik(double *Y, double *mu, double *wts, double devb, int n);
double gaussian_loglik_phi(double *Y, double *mu, double *wts, double devb,
                           double phi, int n);
double gaussian_eql_logconst(double *Y, double *wts, int n);
double gamma_loglik_phi(double *Y, double *mu, double *wts, double devb,
                        double phi, int n);
double gamma_eql_logconst(double *Y, double *wts, int n);
double gamma_phi_correction(double phi, double *wts, int n);
void negbin_set_theta(double theta);
/* Gauss-Hermite rule with GH_NODES nodes for int exp(-z^2) f(z) dz */
#define GH_NODES 32
int hermite_rule(double *z, double *wt);
double fmin_brent(double ax, double bx, double (*f)(double, void *),
                  void *info, double tol);
double negbin_get_theta(void);
double quasipoisson_eql_logconst(double *Y, double *wts, int n);
double quasipoisson_loglik_phi(double *Y, double *mu, double *wts, double devb,
                               double phi, int n);
double quasipoisson_loglik(double *Y, double *mu, double *wts, double devb, int n);
void gamma_phi_correction_t(double t, double *wts, int n, double *R,
                            double *R1, double *R2);

// Binomial family
double binomial_loglik(double *Y, double *mu, double *wts, double devb, int n);
void logit_link(double *mu, double *eta, int n);
void logit_variance(double *mu, double *var, int n);
void logit_linkinv(double *eta, double *mu, int n);
void logit_mu_eta(double *eta, double *mu, int n);
void logit_info(double *y, double *mu, double *weights, double *var, int n);
void binomial_dev_resids(double *y, double *mu, double *wt, double *res, int n);
double binomial_dispersion(double *resid,  double *weights, int n, int rank);
void binomial_initialize(double *Y, double *mu,  double *weights, int n);
// Poisson
double poisson_loglik(double *Y, double *mu, double *wts, double devb, int n);
double poisson_dispersion(double *resid,  double *weights, int n, int rank) ;
void log_link(double *mu, double *eta, int n);
void poisson_variance(double *mu, double *var, int n);
void log_linkinv(double *eta, double *mu, int n);
void log_mu_eta(double *eta, double *mu, int n);
void poisson_log_info(double *y, double *mu, double *weights, double *var, int n);
void gamma_log_info(double *y, double *mu, double *weights, double *var, int n);
void poisson_dev_resids(double *y, double *mu, double *wt, double *res, int n);
void poisson_initialize(double *Y, double *mu,  double *weights, int n);
// Gamma
double gamma_loglik(double *Y, double *mu, double *wts, double devb, int n);
void gamma_variance(double *mu, double *var, int n);
void gamma_dev_resids(double *y, double *mu, double *wt, double *res, int n);
void gamma_initialize(double *Y, double *mu,  double *weights, int n);


// Normal
double Gaussian_dispersion(double *resid,  double *weights, int n, int rank) ;



// General Functions
double deviance(double *res, int n);
void chol2se(double *qr, double *se, double *cov, double *covwork, int p, int n);
void QR2cov(double *qr, double *cov, double *covwork, int p, int n);
#endif

void  update_Cov(double *Cov, double *priorCov, double *SSgam, double *marg_probs, double lambda, int n, int m);
/* the coupled adaptive dependent-Bernoulli proposal of AMCMC (amcmc-funs.c) */
/* heredity in the proposal (force.heredity): for each sampled variable j
   (vars order), req[start[j] .. start[j+1]) the sampled variables it
   requires, mutual[r] = 1 if req[r] also requires j (a column of the same
   factor); fix[j] = -1 if j requires a column that is always out, 1 if a
   column of its factor is always in, 0 otherwise.  stamp marks the
   variables already visited in the pass over the order (pass). */
typedef struct amc_hered {
  int n, *start, *req, *mutual, *fix;
  unsigned int *stamp, pass;
} amc_hered;
amc_hered *amc_hered_build(const struct Var *vars, int n, int p, const int *model,
                           SEXP Rparents);
void amc_hered_order(int *ord, int lo, int hi, const amc_hered *H, int *work);
double amc_bound(double mu, double delta, double rel);
void amc_conditionals(const double *x, const double *mu, const double *R, const int *ord,
                      int n, int kdep, double delta, double rel, double *pr, double *z,
                      amc_hered *H);
double amc_propose(const double *x, double *y, const double *mu, const double *R,
                   const int *ord, int n, double delta, double rel, double zeta, int indep,
                   const double *a, double *z, double *bout, amc_hered *H);
void amc_update_buffered(const double *x, double *t, double *gbar, double *C, double *s,
                         double *g0, double *t0, int *nb, int n, int *idx);
void amc_flush(double *S, double *C, double *s, const double *g0, double t0,
               const double *gbar, double t, const double *center, int *nb, int n);
double amc_propose_lq(const double *x, double *y, const double *mu, const double *R,
                      const int *ord, int n, int kdep, double delta, double rel,
                      double zeta, int indep, const double *a, double *z, double *bout,
                      amc_hered *H);
void amc_refactor(double *R, const double *S, const int *ord, int n, double k);
double amc_logq_blocks(const double *x, const int *ord, const double *pr, int n);
void amc_order(const double *mu, int *ord, int n, double *work);
void amc_update(const double *x, double *t, double *gbar, double *S, double *R,
                const int *ord, int n, double *u, double *uo, double *w,
                const double *center);
void amc_freeze(double *Cov, const double *S, int n, double k);
/* rank-1 update of a Cholesky factor, R^T R + u u^T (dch1up.f, qrupdate) */
void F77_NAME(dch1up)(int *n, double *R, int *ldr, double *u, double *w);
double cond_prob(double *model, int j, int n, double *mean, double *beta_matrix , double delta) ;

void insert_model_tree(struct Node *tree, struct Var *vars,  int n, int *model, int num_models);

/* hash table of the models visited by the MCMC samplers: where the stored
   models are, and the log marginal likelihoods of models fit but not
   stored (model_cache.c) */
/* refit.c: whether the samplers store coefficients (issue #20) */
int bas_store_coef(void);

typedef struct model_cache model_cache;
model_cache *model_cache_create(int nvars, double max_mb);
int model_cache_lookup(model_cache *c, int *model, struct Var *vars,
                       double *logmarg, int *where);
void model_cache_set_base(model_cache *c, int *model, struct Var *vars);
int model_cache_lookup_flip(model_cache *c, int i, double *logmarg, int *where);
void model_cache_insert_flip(model_cache *c, int i, double logmarg);
void model_cache_insert(model_cache *c, int *model, struct Var *vars,
                        double logmarg);
void model_cache_store(model_cache *c, int *model, struct Var *vars,
                       int where, double logmarg);
int asi_conditionals(int *model, int pm, struct Var *vars, int n, int p, int nobs,
                     XtXmat *XtX, double *XtY, double yty, double SSY, double alpha,
                     int method, double RSquareFull, SEXP modelprior,
                     int noInclusionIs1, int bernoulli, double *hyper, int *S,
                     int *posS, double *A, double *b, double *beta, double *w,
                     double *cond, model_cache *cache);
int asi_conditionals_lo(int *model, int pm, struct Var *vars, int n, int p, int nobs,
                        XtXmat *XtX, double *XtY, double yty, double SSY, double alpha,
                        int method, double RSquareFull, SEXP modelprior,
                        int noInclusionIs1, int bernoulli, double *hyper, int *S,
                        int *posS, double *A, double *b, double *beta, double *w,
                        double *cond, double *lodds, model_cache *cache);

double asi_logprior(int *model, int pm, int p, SEXP modelprior,
                    int noInclusionIs1, SEXP Rparents);
double asi_prior_inclusion(struct Var *vars, int n, int p, SEXP modelprior,
                           int noInclusionIs1, int *S);

int *GetModel_m(SEXP Rmodel_m, int *model, int p);

void CreateTree(NODEPTR branch, struct Var *vars, int *bestmodel,
                int *model, int n, int m, SEXP modeldim, SEXP Rparents);

void CreateTree_with_pigamma(NODEPTR branch, struct Var *vars, int *bestmodel, int *model, int n, int m,
                             SEXP modeldim, double *pigamma, SEXP Rparents);

double GetNextModelCandidate(int pmodel_old, int n, int n_sure, int *model, struct Var *vars, double problocal,
                             int *varin, int *varout, SEXP Rparents);
int has_heredity(SEXP Rparents);
int heredity_repair(int *model, int pmodel, SEXP Rparents);
int heredity_ok(const int *model, SEXP Rparents);
int heredity_has_blocks(SEXP Rparents);
void heredity_conditionals_lo(const int *model, const struct Var *vars, int n,
                              SEXP Rparents, double *cond, double *lodds);
void heredity_conditionals(const int *model, const struct Var *vars, int n,
                           SEXP Rparents, double *cond);
double heredity_proposal(int *model, struct Var *vars, int n, double problocal,
                         SEXP Rparents, int *list);
double got_parents(int *model, SEXP Rparents, int level, struct Var *var, int nsure);

void GetNextModel_swop(NODEPTR branch, struct Var *vars, int *model, int n, int m,  double *pigamma,
                       double problocal, SEXP modeldim,int *bestmodel,
                       SEXP Rparents);
double GetNextModel_AMC(struct Var *vars,
                      int *model, int n, int m, SEXP modeldim,
                      SEXP Rparents, double *real_model, double*marg_probs, 
                      double *Cov, double delta, double *sumprob);
void Substract_visited_probability_mass(NODEPTR branch, struct Var *vars, int *model, int n, int m, double *pigamma, double eps);


double FitModel(SEXP Rcoef_m, SEXP Rse_m, double *XtY, XtXmat *XtX, int *model_m,
                double *XtYwork, double *XtXwork, double yty, double SSY, int pmodel, int p,
                int nobs, int m, double *pmse_m, int *rank_m, int pivot, double tol);
double lm_fit_marginal(SEXP Rcoef_m, SEXP Rse_m, double *XtY, XtXmat *XtX, int *model_m,
                       double *XtYwork, double *XtXwork, double yty, double SSY,
                       int pmodel, int p, int nobs, int m, double *pmse_m, int *rank_m,
                       int pivot, double tol, double alpha, int method,
                       double RSquareFull, double *logmarg, double *shrinkage);
double ridge_logBF_fixed(int q, double logdet, double S, int nobs, double g,
                         double SSY);
double ridge_hc_gmode(double *A, const double *b, int q, int nobs, double SSY,
                      int method, double scale);
SEXP glm_FitModel(SEXP RX, SEXP RY, SEXP Rmodel_m, //input data
                  SEXP Roffset, SEXP Rweights,
                  glmstptr * glmfamily, SEXP Rcontrol,
                  SEXP Rlaplace, betapriorptr * betapriorfamily);

SEXP glm_bas(SEXP RX, SEXP RY, glmstptr * family, SEXP Roffset, SEXP Rweights, SEXP Rcontrol);

SEXP gglm_lpy(SEXP RX, SEXP RY,SEXP Rcoef, SEXP Rmu, SEXP Rdeviance, SEXP Rweights, glmstptr * glmfamily, betapriorptr * betapriorfamily, SEXP Rlaplace);

SEXP resizeVector(SEXP x, R_xlen_t len);
SEXP resize_vector(SEXP x, SEXP len);
SEXP xlengthgets(SEXP x, R_xlen_t len);

// issue 38
/* Sizes for the growable output vectors in the MCMC samplers (GitHub issue
   #107).  The initial size must exceed the one model stored before sampling
   starts, and each expansion grows the vectors by the factor expand (at
   least one slot): with (int) (expand * nModels) a small nModels
   (e.g. 1.25 * 2 = 2) did not grow, so that the next unique model was
   written past the end of the vectors.
   Each iteration adds at most one new model, so an expansion is capped at
   nUnique + nIterLeft, the most unique models possible after the remaining
   iterations, and at nModelsMax = min(2^p, burnin.iterations +
   MCMC.iterations + 1), set in R.  A single model (n.models = 1) is fit in R
   with method = "BAS". */
static inline int initial_nModels(int nModels)
{
  return (nModels < 2) ? 2 : nModels;
}

static inline int grow_nModels(int nModels, double expand, int nModelsMax,
                               int nUnique, int nIterLeft)
{
  double cap = fmin((double) nModelsMax, (double) nUnique + (double) nIterLeft);
  double target = ceil(expand * (double) nModels);
  if (target < (double) nModels + 1.0) target = (double) nModels + 1.0;
  if (target > cap) target = cap;
  return (int) target;
}

static inline int lessThanOne(double a)
{
  // DBL_EPSILON is too restrictive. This might need further tweaking
  double LOCAL_DBL_EPSILON = 1E-10;
  return (1.0 - a) >= (LOCAL_DBL_EPSILON);
}

