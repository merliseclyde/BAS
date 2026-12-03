# Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html
#
#' Confluent hypergeometric1F1 function
#'
#' Compute the Confluent Hypergeometric function: 1F1(a,b,c,t) =
#' Gamma(b)/(Gamma(b-a)Gamma(a)) Int_0^1 t^(a-1) (1 - t)^(b-a-1) exp(c t) dt
#'
#'
#' @param a arbitrary
#' @param b Must be greater 0
#' @param c arbitrary
#' @param laplace `r lifecycle::badge("deprecated")` no longer used.  For
#' b > a > 0 the function is computed from its integral representation by a
#' series or numerical integration, which is accurate for large |c| (where the
#' Cephes library overflowed) and as fast as the Laplace approximation, which
#' could be inaccurate; otherwise the Cephes library is used.
#' @param log if TRUE, return log(1F1)
#' @author Merlise Clyde (\email{clyde@@stat.duke.edu})
#' @references Cephes library hyp1f1.c; GitHub issue #116
#' @keywords math
#' @examples
#' hypergeometric1F1(11.14756, 0.5, 0.00175097)
#'
#'
#' @rdname hypergeometric1F1
#' @family special functions
#' @export
hypergeometric1F1 = function(a,b,c, laplace=deprecated(), log=TRUE) {
    if (lifecycle::is_present(laplace)) {
      lifecycle::deprecate_soft(
        "2.2.0", "hypergeometric1F1(laplace)",
        details = paste(
          "The function is now computed accurately by a series or numerical",
          "integration, so `laplace` is ignored."
        )
      )
    }
    laplace <- FALSE
    n = length(a);
    out = rep(0, n);
    ans = .C(C_hypergeometric1F1, as.numeric(a), as.numeric(b), as.numeric(c), out=as.numeric(out), as.integer(n),
             as.integer(rep(laplace, n)))$out
    if (!log) ans = exp(ans)
    return(ans)
}
