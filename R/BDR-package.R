# BDR-package.R
#
# Package-level documentation tags.  They generate the useDynLib() and importFrom() lines of NAMESPACE.
# useDynLib(BDR, .registration = TRUE) is needed because R/RcppExports.R calls the compiled routines by
# their registered symbol names, for example .Call(`_BDR_BDR_integrate_odeint`, ...), and these symbols exist
# in the R namespace only if the shared library is loaded with registration.

#' @useDynLib BDR, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats setNames
NULL
