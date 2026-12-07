# Intended changes since the reference version (BAS 2.1.0 on CRAN), so that
# compare.R reports them as "known" rather than as failures.
#
# Each entry gives a regular expression for the cases, the components that
# changed, the largest difference that the change explains (a larger one is
# still reported as DIFF), and the reason, with the GitHub issue.  Remove an
# entry once the reference version includes the change.

known_changes <- list(
  list(cases = "^glm_",
       components = c("mle.se", "coef"),
       max = 2e-4,
       reason = paste("IRLS standard errors at the final weights rather",
                      "than those of the last iteration (devel 27d7f63)")),
  list(cases = "^glm_hsb_bic$",
       components = c("mle", "mle.se", "coef", "fitted"),
       max = Inf,
       reason = paste("complete separation (honors = write >= 60): the",
                      "MLEs do not exist, and the coefficients and SEs depend on",
                      "where IRLS stops (and so on the compiler and BLAS)")),
  list(cases = "^glm_(hyper_g|cch|beta_prime)$",
       components = c("logmarg", "shrinkage", "postprobs", "probne0",
                      "coef", "fitted"),
       max = 0.01,
       reason = "CCH priors use the tCCH integral, not Cephes 1F1 (#116)"),
  list(cases = "^glm_(intrinsic|tcch|bw_hg|hyper_g_n)$",
       components = c("logmarg", "shrinkage", "postprobs", "probne0",
                      "coef", "fitted"),
       max = 0.01,
       reason = "tCCH integral scaled, with a relative tolerance (#116)"),
  list(cases = "^lm_hyper_g_n$",
       components = NULL,
       max = 0.1,
       reason = "hyper-g-n by numerical integration, not Laplace (#115)"),
  list(cases = "^lm_jzs$",
       components = NULL,
       max = 1e-4,
       reason = "JZS numerical integration rewritten (#114)"),
  list(cases = "mcmc",
       components = "freq",
       max = Inf,
       reason = paste("MCMC counts: the burnin is not counted, nor the",
                      "initial model twice, and with thin the models",
                      "accepted between the iterations kept are stored",
                      "when counted (devel, AMCMC scope item 1)")),
  list(cases = "mcmc",
       components = c("probne0", "postprobs", "coef", "fitted"),
       max = 0.06,
       reason = paste("MCMC frequencies without the burnin (devel, AMCMC",
                      "scope item 1)"))
)
