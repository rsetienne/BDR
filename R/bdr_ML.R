# bdr_ML.R
#
# Maximum likelihood estimation for the extended birth-death-reticulation
# model.  Uses the optimizer() function from DDD (which wraps simplex,
# subplex, and other methods) exactly as dd_ML does.

#' Maximum likelihood estimation for the extended BDR model
#'
#' Computes maximum likelihood estimates of the parameters of the extended
#' birth-death-reticulation (BDR) model for a given phylogenetic network.
#' The extended model (Section 3 of Etienne & Haegeman, in prep.) includes
#' speciation (lambda), subdivision (lambda_s), extinction (mu), subpopulation
#' extinction (mu_s), hybridization (eta_h), and introgression (eta_i) rates,
#' all subject to linear diversity dependence through a carrying capacity K.
#'
#' @param net A phylogenetic network of class \code{bdrnet} with the extant species only, e.g.
#'   \code{sim$tes} from \code{\link{bdr_sim}}; see \code{\link{bdr_loglik}}.
#' @param initparsopt Numeric vector of initial values for the parameters to be
#'   optimized. Length must equal \code{length(idparsopt)}.
#' @param idparsopt Integer vector identifying which of the 7 parameters to
#'   optimize. Parameters are indexed as:
#'   \cr 1 = lambda0   (intrinsic speciation rate)
#'   \cr 2 = lambda_s0 (intrinsic subdivision rate)
#'   \cr 3 = mu0       (full-species extinction rate)
#'   \cr 4 = mu_s0     (subpopulation extinction rate)
#'   \cr 5 = eta_h0    (hybridization rate per pair of 1-species)
#'   \cr 6 = eta_i0    (introgression rate per pair of 1-species)
#'   \cr 7 = K         (carrying capacity)
#'   Default: optimize all 7.
#' @param idparsfix Integer vector of parameter indices to hold fixed.
#'   Default: all parameters not in \code{idparsopt}.
#' @param parsfix Numeric vector of fixed parameter values corresponding to
#'   \code{idparsfix}.
#' @param nmax Maximum number of unobserved species tracked in the ODE.
#'   Default: \code{2 * (S + missnumspec)} where S is the tip count.
#' @param nmax_cond Maximum number of unobserved species in the process used for the conditioning
#'   (\code{cond} = 1, 2); the largest number of species of that process is \code{nmax_cond + S + missnumspec}
#'   (or the carrying capacity, if that is smaller). Default: the same as \code{nmax}. If the truncation
#'   loses probability mass a warning is given, once at the end; the cost of the conditioning grows quickly
#'   with \code{nmax_cond}; see \code{\link{bdr_loglik}}.
#' @param missnumspec Number of extant species missing from the network. A missing species can have
#'   a subpopulation or not at the present; see \code{\link{bdr_loglik}}.
#'   Default: 0.
#' @param cond Conditioning, as in \code{DDD::dd_ML}:
#'   \cr 0 = conditioning on the crown (or stem) age only
#'   \cr 1 = also on non-extinction (for a crown: both crown lineages have extant descendants)
#'   \cr 2 = also on the total number of extant species, \code{S + missnumspec}
#'   \cr 3 is not implemented; see \code{\link{bdr_loglik}}.
#' @param tol Optimization tolerances: c(reltolx, reltolf, abstolx).
#'   Default: c(1e-3, 1e-4, 1e-6).
#' @param tolint Tolerances of the ODE solver: c(abstolint, reltolint).
#'   Default: c(1e-10, 1e-8).
#' @param maxiter Maximum number of optimization iterations.
#'   Default: \code{1000 * round(1.25^length(idparsopt))}.
#' @param changeloglikifnoconv If TRUE, set loglik to \code{-Inf} when
#'   optimization does not converge. Default: FALSE.
#' @param optimmethod Optimization method passed to \code{DDD::optimizer}.
#'   Default: \code{"simplex"}. See \code{\link[DDD]{optimizer}}.
#' @param num_cycles Number of optimization cycles. Default: 1.
#' @param methode The method to solve the ODE: an odeint stepper (default
#'   \code{"odeint::runge_kutta_fehlberg78"}, as in DDD), \code{"lsoda"} or \code{"analytical"};
#'   see \code{\link{bdr_loglik}}.
#' @param root_state Initial state at the root, "all0" (default) or
#'   "uniform"; see \code{\link{bdr_loglik}}.
#' @param lineage_types \code{"exact"} (default) or \code{"pooled"}; see \code{\link{bdr_loglik}}.
#' @param max_tracked The largest number of lineages whose types are tracked at the same time with
#'   \code{lineage_types = "exact"} (default 10); see \code{\link{bdr_loglik}}.
#' @param verbose Print parameters and loglikelihood at each evaluation.
#'   Default: FALSE.
#' @return A data.frame with columns:
#'   \code{lambda0}, \code{lambda_s0}, \code{mu0}, \code{mu_s0},
#'   \code{eta_h0}, \code{eta_i0}, \code{K}, \code{loglik}, \code{df}
#'   (degrees of freedom = number of optimized parameters), \code{conv}
#'   (convergence code; 0 = converged).
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{bdr_loglik}}, \code{\link{bdr_network_check}},
#'   \code{\link[DDD]{optimizer}}
#' @references Etienne, R.S. & B. Haegeman. Birth-death-reticulation model
#'   (in preparation).
#' @export bdr_ML
bdr_ML <- function(
    net,
    initparsopt  = c(0.2, 0.2, 0.1, 0.1, 0.05, 0.05,
                     2 * (bdr_tip_count(net) + missnumspec)),
    idparsopt    = 1:7,
    idparsfix    = (1:7)[-idparsopt],
    parsfix      = c(0.2, 0.2, 0.1, 0.1, 0.05, 0.05,
                     2 * (bdr_tip_count(net) + missnumspec))[-idparsopt],
    nmax         = 2 * (bdr_tip_count(net) + missnumspec + 1),
    nmax_cond    = nmax,
    missnumspec  = 0L,
    cond         = 0L,
    tol          = c(1e-3, 1e-4, 1e-6),
    tolint       = c(1e-10, 1e-8),
    maxiter      = 1000 * round(1.25^length(idparsopt)),
    changeloglikifnoconv = FALSE,
    optimmethod  = "simplex",
    num_cycles   = 1,
    methode      = bdr_methods[1],
    root_state   = "all0",
    lineage_types = "exact",
    max_tracked  = 10,
    verbose      = FALSE
) {
  # ---- Validate ------------------------------------------------------------
  bdr_network_check(net)
  if (length(tol) != 3) stop("tol must be a vector of length 3")

  idpars <- sort(c(idparsopt, idparsfix))
  if (length(idpars) != 7 || !all(idpars == 1:7) ||
      length(initparsopt) != length(idparsopt) ||
      length(parsfix)     != length(idparsfix)) {
    cat("The parameters to be optimized and/or fixed are incoherent.\n")
    return(bdr_empty_result())
  }

  namepars <- c("lambda0", "lambda_s0", "mu0", "mu_s0", "eta_h0", "eta_i0",
                "K")
  optstr <- if (length(idparsopt) == 0) "nothing" else
              paste(namepars[idparsopt], collapse = ", ")
  fixstr <- if (length(idparsfix) == 0) "nothing" else
              paste(namepars[idparsfix], collapse = ", ")
  cat("You are optimizing", optstr, "\n")
  cat("You are fixing",     fixstr, "\n")
  cat("Optimizing the likelihood - this may take a while.\n")
  utils::flush.console()

  # ---- Assemble pars2 -------------------------------------------------------
  pars2 <- c(nmax = nmax, cond = cond, verbose = as.integer(verbose),
             abstolint = tolint[1], reltolint = tolint[2], nmax_cond = nmax_cond, max_tracked = max_tracked)

  # The conditioning (cond = 1, 2) warns when its truncation loses probability mass.  During an optimization
  # this would happen at every evaluation: the warnings are collected and reported once at the end.
  trunc_env <- new.env(); trunc_env$n <- 0L; trunc_env$lost <- 0
  catch_trunc <- function(expr) withCallingHandlers(expr, bdr_cond_truncation = function(w) {
    trunc_env$n <- trunc_env$n + 1L; trunc_env$lost <- max(trunc_env$lost, w$lost)
    invokeRestart("muffleWarning")
  })
  on.exit(if (trunc_env$n > 0) warning(sprintf(
    "The truncation of the conditioning process (nmax_cond = %d) lost probability mass in %d likelihood evaluation(s), up to %.2g. The probability of the conditioning event is then only approximate (error up to about %.2g); increase nmax_cond.",
    as.integer(nmax_cond), trunc_env$n, trunc_env$lost, 2 * trunc_env$lost), call. = FALSE), add = TRUE)

  # ---- Transform parameters for unconstrained optimization -----------------
  # (same reparametrization as DDD: trpar = par / (1 + par))
  trparsopt <- bdr_transform_pars(initparsopt)
  trparsfix <- bdr_transform_pars(parsfix)

  # ---- Evaluate initial loglikelihood --------------------------------------
  initloglik <- catch_trunc(bdr_loglik_choosepar(
    trparsopt   = trparsopt,
    trparsfix   = trparsfix,
    idparsopt   = idparsopt,
    idparsfix   = idparsfix,
    pars2       = pars2,
    net         = net,
    missnumspec = missnumspec,
    methode     = methode,
    root_state  = root_state,
    lineage_types = lineage_types
  ))
  cat("The loglikelihood for the initial parameter values is", initloglik, "\n")
  utils::flush.console()

  if (initloglik == -Inf) {
    cat("Initial parameter values have zero likelihood.",
        "Try different starting values.\n")
    return(bdr_empty_result())
  }

  # ---- Optimize ------------------------------------------------------------
  optimpars <- c(tol, maxiter)
  out <- catch_trunc(DDD::optimizer(
    optimmethod = optimmethod,
    optimpars   = optimpars,
    fun         = bdr_loglik_choosepar,
    trparsopt   = trparsopt,
    trparsfix   = trparsfix,
    idparsopt   = idparsopt,
    idparsfix   = idparsfix,
    pars2       = pars2,
    net         = net,
    missnumspec = missnumspec,
    methode     = methode,
    root_state  = root_state,
    lineage_types = lineage_types,
    num_cycles  = num_cycles
  ))

  # ---- Package results -----------------------------------------------------
  if (out$conv != 0) {
    cat("Optimization has not converged. Try different initial values.\n")
    res <- bdr_empty_result()
    res$conv <- unlist(out$conv)
    return(res)
  }

  MLtrpars <- as.numeric(unlist(out$par))
  MLpars   <- bdr_untransform_pars(MLtrpars)
  if (cond > 0) {                      # check the truncation of the conditioning at the estimate itself
    catch_trunc(bdr_loglik_choosepar(trparsopt = MLtrpars, trparsfix = trparsfix, idparsopt = idparsopt,
                                     idparsfix = idparsfix, pars2 = pars2, net = net, missnumspec = missnumspec,
                                     methode = methode, root_state = root_state, lineage_types = lineage_types))
  }

  # Assemble full parameter vector
  allMLpars <- numeric(7)
  allMLpars[idparsopt] <- MLpars
  if (length(idparsfix) > 0) allMLpars[idparsfix] <- parsfix
  if (allMLpars[7] > 1e7) allMLpars[7] <- Inf

  ML  <- as.numeric(unlist(out$fvalues))
  res <- data.frame(
    lambda0   = allMLpars[1],
    lambda_s0 = allMLpars[2],
    mu0       = allMLpars[3],
    mu_s0     = allMLpars[4],
    eta_h0    = allMLpars[5],
    eta_i0    = allMLpars[6],
    K         = allMLpars[7],
    loglik    = ML,
    df        = length(initparsopt),
    conv      = unlist(out$conv)
  )

  if (res$conv != 0 && changeloglikifnoconv) res$loglik <- -Inf

  cat(sprintf(
    "\nML estimates: lambda0=%f, lambda_s0=%f, mu0=%f, mu_s0=%f,\n",
    allMLpars[1], allMLpars[2], allMLpars[3], allMLpars[4]))
  cat(sprintf(
    "              eta_h0=%f, eta_i0=%f, K=%f\n",
    allMLpars[5], allMLpars[6], allMLpars[7]))
  cat(sprintf("Maximum loglikelihood: %f\n", ML))

  return(invisible(res))
}


# -----------------------------------------------------------------------
# Helper: count tip species in a network
# -----------------------------------------------------------------------
bdr_tip_count <- function(net) {
  sum(tabulate(net$edges$from, nbins = nrow(net$nodes)) == 0 &
        tabulate(net$edges$to, nbins = nrow(net$nodes)) == 1)
}


# -----------------------------------------------------------------------
# Helper: empty result data.frame for error returns
# -----------------------------------------------------------------------
bdr_empty_result <- function() {
  data.frame(
    lambda0   = -1, lambda_s0 = -1, mu0 = -1, mu_s0 = -1,
    eta_h0    = -1, eta_i0    = -1, K   = -1,
    loglik    = -1, df = -1, conv = -1
  )
}
