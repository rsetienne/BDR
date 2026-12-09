# bdr_python.R
#
# Optional solvers in Python (SciPy), used through the R package reticulate (new in version 1.0.15).
#
# The master equation between two nodes is a linear system dQ/dt = A Q with a constant matrix A.  The default solvers
# (methode = "odeint::...") solve it in C++.  The methods "scipy::dop853" and "scipy::expm_multiply" give the same
# arrays (dg, S, C; see BDR_rhs_setup) to Python once for every operator, where inst/python/bdr_scipy.py makes a SciPy
# sparse matrix of them and propagates the state with scipy.integrate.solve_ivp (DOP853) or with
# scipy.sparse.linalg.expm_multiply.  Python, NumPy, SciPy and reticulate are not needed for anything else.

# The Python module is loaded at the first use and kept here.
.bdr_py <- new.env(parent = emptyenv())

BDR_py_methods <- c("scipy::dop853", "scipy::expm_multiply")

#' Is Python available for the SciPy solvers?
#'
#' The methods \code{methode = "scipy::dop853"} and \code{methode = "scipy::expm_multiply"} of
#' \code{\link{BDR_loglik}} and \code{\link{BDR_ML}} compute the dynamics between two nodes with SciPy (Python). They
#' need the R package \pkg{reticulate}, a Python that it can find, and the Python modules NumPy and SciPy (version 1.4 or
#' later). This function tells whether they are there. Nothing else in the package needs Python.
#'
#' \pkg{reticulate} uses the Python that it finds first; \code{reticulate::use_python()},
#' \code{reticulate::use_virtualenv()} or the environment variable \code{RETICULATE_PYTHON} choose another one, before
#' Python is started in the R session. (An older \pkg{reticulate} does not work with NumPy 2; if the message says that
#' NumPy is incompatible, update \pkg{reticulate} or install NumPy 1.) If no Python is found, some versions of
#' \pkg{reticulate} offer to install one when R is used interactively.
#'
#' @param quiet If \code{FALSE}, a message tells what is missing when the answer is \code{FALSE}.
#' @return \code{TRUE} or \code{FALSE}. The attribute \code{"message"} has the versions of Python, NumPy and SciPy
#'   (when \code{TRUE}) or the reason (when \code{FALSE}).
#' @examples
#' \donttest{
#' BDR_python_available()
#' }
#' @export
BDR_python_available <- function(quiet = TRUE) {
  res <- function(ok, msg) {
    if (!ok && !quiet) message(msg)
    structure(ok, message = msg)
  }
  if (!requireNamespace("reticulate", quietly = TRUE)) return(res(FALSE, "the R package 'reticulate' is not installed"))
  tryCatch({
    if (!reticulate::py_available(initialize = TRUE)) return(res(FALSE, "reticulate cannot find a Python"))
    if (!reticulate::py_module_available("numpy")) return(res(FALSE, "the Python module numpy is not available"))
    if (!reticulate::py_module_available("scipy")) return(res(FALSE, "the Python module scipy is not available"))
    mod <- BDR_py_import()
    ver <- mod$versions()
    sv <- reticulate::import("scipy", convert = TRUE)$`__version__`
    if (utils::compareVersion(sv, "1.4.0") < 0) return(res(FALSE, paste0("SciPy ", sv, " is too old (version 1.4 or later is needed)")))
    # a small calculation with numbers passed from R to Python and back: this fails, for example, when reticulate and NumPy
    # do not fit together (an older reticulate with NumPy 2).  Two states, dq1/dt = -q1 and dq2/dt = -2 q2 + 0.5 q1, from
    # (1, 0); the solution at time 1 is (exp(-1), 0.5 (exp(-1) - exp(-2))).
    y <- BDR_py_propagate(mod$Operator(c(-1, -2), 1L, 0.5, 1L), c(1, 0), 1, 1e-14, 1e-10, "scipy::dop853")
    truth <- c(exp(-1), 0.5 * (exp(-1) - exp(-2)))
    if (length(y) != 2 || !isTRUE(max(abs(y - truth)) < 1e-8)) {
      return(res(FALSE, paste0("a test calculation in Python gave ", paste(format(y), collapse = ", "), " instead of ",
                               paste(format(truth), collapse = ", "))))
    }
    .bdr_py$mod <- mod                                  # kept for the next calls: the module works
    res(TRUE, ver)
  }, error = function(e) {
    .bdr_py$mod <- NULL
    res(FALSE, paste0("Python could not be started or used (", conditionMessage(e), "). If reticulate and NumPy do not ",
                      "fit together, for example an older reticulate with NumPy 2, update reticulate or use NumPy 1"))
  })
}

# Import inst/python/bdr_scipy.py (without keeping it).
BDR_py_import <- function() {
  path <- system.file("python", package = "BDR")
  if (!nzchar(path)) stop("the folder inst/python of the package BDR was not found", call. = FALSE)
  reticulate::import_from_path("bdr_scipy", path = path, convert = TRUE)
}

# The module, once it has passed the test of BDR_python_available(); otherwise the function stops with a message.
BDR_py_module <- function() {
  if (!is.null(.bdr_py$mod)) return(.bdr_py$mod)
  ok <- BDR_python_available()
  if (!isTRUE(ok)) {
    stop("methode = \"scipy::...\" needs Python with the modules numpy and scipy, used through the R package reticulate, but ",
         attr(ok, "message"), ". See ?BDR_python_available, or use another methode (for example the default).", call. = FALSE)
  }
  .bdr_py$mod
}

# The generator matrix of the arrays dg, S and C as a Python object (a sparse matrix in SciPy); built once for every operator.
# Only the entries of C that are not zero are sent: their values, their source states (the entries of S) and the row numbers
# (the entry k of the vector C is in the row (k - 1) %% d, counted from 0, as the matrix has d rows).
BDR_py_operator <- function(dg, S, C) {
  d <- length(dg)
  nz <- which(C != 0 & S >= 1L & S <= d)
  BDR_py_module()$Operator(as.numeric(dg), as.integer(S[nz]), as.numeric(C[nz]), as.integer((nz - 1L) %% d))
}

# Propagate the state Q over a time dt with a Python operator.  `methode` is "scipy::dop853" or "scipy::expm_multiply".
BDR_py_propagate <- function(pyop, Q, dt, atol, rtol, methode) {
  as.numeric(pyop$propagate(as.numeric(Q), as.numeric(dt), sub("^scipy::", "", methode), as.numeric(rtol), as.numeric(atol)))
}
