# bdr_ML.R
#
# Maximum likelihood estimation for the extended birth-death-reticulation
# model.  Uses the optimizer() function from DDD (which wraps simplex,
# subplex, and other methods) exactly as dd_ML does.

#' Maximum likelihood estimation for the birth-death-reticulation model
#'
#' Computes maximum likelihood estimates of the parameters of the birth-death-reticulation (BDR)
#' model of version 1.0.x for a given phylogenetic network (Section 3 of Etienne & Haegeman, in prep.): completion of
#' a speciation (lambda), subdivision (lambda_s), extinction (mu), loss of a subpopulation (mu_s), hybridization (eta_h)
#' and introgression (eta_i), with linear diversity dependence through a carrying capacity K. With
#' \code{dd_type = "population"} the number of subpopulations decreases the subdivision rate; with \code{dd_type = "species"} the number
#' of species decreases the completion rate and the rate of the hybridization of two 1-species (see \code{\link{BDR_loglik}}).
#'
#' @param net A phylogenetic network of class \code{bdrnet} with the extant species only, e.g.
#'   \code{sim$tes} from \code{\link{BDR_sim}}; see \code{\link{BDR_loglik}}.
#' @param initparsopt Numeric vector of initial values for the parameters to be
#'   optimized. Length must equal \code{length(idparsopt)}.
#' @param idparsopt Integer vector identifying which of the 7 (or 11) parameters to
#'   optimize. Parameters are indexed as:
#'   \cr 1 = lambda    (completion rate of a speciation)
#'   \cr 2 = lambda_s0 (intrinsic subdivision rate)
#'   \cr 3 = mu        (extinction rate)
#'   \cr 4 = mu_s      (rate of loss of a subpopulation)
#'   \cr 5 = eta_h     (hybridization rate per pair of species; of two 1-species if there are 11 parameters)
#'   \cr 6 = eta_i     (introgression rate per pair of species; of two 1-species if there are 11 parameters)
#'   \cr 7 = K         (carrying capacity)
#'   \cr 8 = eta_h_01, 9 = eta_h_00, 10 = eta_i_01, 11 = eta_i_00 (hybridization and introgression rates of a
#'   0-species and a 1-species, and of two 0-species)
#'   The parameters 8 to 11 are optional: if the parameters are 1 to 7 only, all three hybridization rates are equal
#'   and all three introgression rates are equal (the option for observed networks).
#'   Default: optimize parameters 1 to 7.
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
#'   with \code{nmax_cond}; see \code{\link{BDR_loglik}}.
#' @param missnumspec Number of extant species missing from the network. A missing species can have
#'   a subpopulation or not at the present; see \code{\link{BDR_loglik}}.
#'   Default: 0.
#' @param cond Conditioning, as in \code{DDD::dd_ML}:
#'   \cr 0 = conditioning on the crown (or stem) age only
#'   \cr 1 = also on non-extinction (for a crown: both crown lineages have extant descendants)
#'   \cr 2 = also on the total number of extant species, \code{S + missnumspec}
#'   \cr 3 is not implemented; see \code{\link{BDR_loglik}}.
#' @param tol Optimization tolerances: c(reltolx, reltolf, abstolx).
#'   Default: c(1e-3, 1e-4, 1e-6).
#' @param tolint Tolerances of the ODE solver: c(abstolint, reltolint).
#'   Default: c(1e-10, 1e-8). \code{methode = "uniformization"} uses the relative tolerance only; see \code{\link{BDR_loglik}}.
#' @param maxiter Maximum number of optimization iterations.
#'   Default: \code{1000 * round(1.25^length(idparsopt))}.
#' @param changeloglikifnoconv If TRUE, set loglik to \code{-Inf} when
#'   optimization does not converge. Default: FALSE.
#' @param optimmethod Optimization method passed to \code{DDD::optimizer}.
#'   Default: \code{"simplex"}.
#' @param num_cycles Number of optimization cycles. Default: 1.
#' @param methode The method to compute the dynamics between two nodes: \code{"uniformization"} (the default
#'   since version 1.0.16), an odeint stepper (\code{"odeint::runge_kutta_fehlberg78"}, the default up to version 1.0.15,
#'   as in DDD), \code{"lsoda"}, \code{"analytical"},
#'   \code{"scipy::dop853"} or \code{"scipy::expm_multiply"} (the last two need Python;
#'   see \code{\link{BDR_python_available}}); see \code{\link{BDR_loglik}}.
#' @param root_state Initial state at the root, "all0" (default) or
#'   "uniform"; see \code{\link{BDR_loglik}}.
#' @param lineage_types \code{"exact"} (the only option in version 1.0.0); see \code{\link{BDR_loglik}}.
#' @param max_tracked The base-2 logarithm of the largest number of configurations of the types of the tracked lineages
#'   (default 10); see \code{\link{BDR_loglik}}.
#' @param dd_type The type of diversity dependence, \code{"population"} (default) or \code{"species"}; see
#'   \code{\link{BDR_loglik}}.
#' @param rhs How the right-hand side of the equation is evaluated: \code{"auto"} (default), \code{"direct"} (needs far less
#'   memory, and is faster since version 1.0.16) or \code{"tables"}; see \code{\link{BDR_loglik}}.
#' @param verbose Print parameters and loglikelihood at each evaluation.
#'   Default: FALSE.
#' @return A data.frame with columns:
#'   \code{lambda}, \code{lambda_s0}, \code{mu}, \code{mu_s},
#'   \code{eta_h}, \code{eta_i}, \code{K}, \code{eta_h_01}, \code{eta_h_00}, \code{eta_i_01}, \code{eta_i_00},
#'   \code{loglik}, \code{df}
#'   (degrees of freedom = number of optimized parameters), \code{conv}
#'   (convergence code; 0 = converged).
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{BDR_loglik}}, \code{\link{BDR_network_check}}
#' @references Etienne, R.S. & B. Haegeman. Birth-death-reticulation model
#'   (in preparation).
#' @export BDR_ML
BDR_ML <- function(
    net,
    initparsopt  = c(0.2, 0.2, 0.1, 0.1, 0.05, 0.05,
                     2 * (BDR_tip_count(net) + missnumspec)),
    idparsopt    = 1:7,
    idparsfix    = setdiff(1:max(7, idparsopt), idparsopt),
    parsfix      = c(0.2, 0.2, 0.1, 0.1, 0.05, 0.05,
                     2 * (BDR_tip_count(net) + missnumspec), 0.05, 0.05, 0.05, 0.05)[idparsfix],
    nmax         = 2 * (BDR_tip_count(net) + missnumspec + 1),
    nmax_cond    = nmax,
    missnumspec  = 0L,
    cond         = 0L,
    tol          = c(1e-3, 1e-4, 1e-6),
    tolint       = c(1e-10, 1e-8),
    maxiter      = 1000 * round(1.25^length(idparsopt)),
    changeloglikifnoconv = FALSE,
    optimmethod  = "simplex",
    num_cycles   = 1,
    methode      = BDR_methods[1],
    root_state   = "all0",
    lineage_types = "exact",
    max_tracked  = 10,
    dd_type      = BDR_dd_types,
    rhs          = c("auto", "direct", "tables"),
    verbose      = FALSE
) {
  # ---- Validate ------------------------------------------------------------
  dd_type <- match.arg(dd_type)
  rhs <- match.arg(rhs)
  BDR_network_check(net)
  if (length(tol) != 3) stop("tol must be a vector of length 3")

  idpars <- sort(c(idparsopt, idparsfix))
  npar <- length(idpars)                       # 7: equal hybridization and introgression rates; 11: all rates separate
  if (!npar %in% c(7, 11) || !all(idpars == seq_len(npar)) ||
      length(initparsopt) != length(idparsopt) ||
      length(parsfix)     != length(idparsfix)) {
    cat("The parameters to be optimized and/or fixed are incoherent.\n")
    return(BDR_empty_result())
  }

  namepars <- if (npar == 7) c("lambda", "lambda_s0", "mu", "mu_s", "eta_h", "eta_i", "K") else
    c("lambda", "lambda_s0", "mu", "mu_s", "eta_h_11", "eta_i_11", "K", "eta_h_01", "eta_h_00", "eta_i_01", "eta_i_00")
  optstr <- if (length(idparsopt) == 0) "nothing" else
              paste(namepars[idparsopt], collapse = ", ")
  fixstr <- if (length(idparsfix) == 0) "nothing" else
              paste(namepars[idparsfix], collapse = ", ")
  cat("Diversity dependence:", dd_type, "\n")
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
  catch_trunc <- function(expr) withCallingHandlers(expr, BDR_cond_truncation = function(w) {
    trunc_env$n <- trunc_env$n + 1L; trunc_env$lost <- max(trunc_env$lost, w$lost)
    invokeRestart("muffleWarning")
  })
  on.exit(if (trunc_env$n > 0) warning(sprintf(
    "The truncation of the conditioning process (nmax_cond = %d) lost probability mass in %d likelihood evaluation(s), up to %.2g. The probability of the conditioning event is then only approximate (error up to about %.2g); increase nmax_cond.",
    as.integer(nmax_cond), trunc_env$n, trunc_env$lost, 2 * trunc_env$lost), call. = FALSE), add = TRUE)

  # ---- Transform parameters for unconstrained optimization -----------------
  # (same reparametrization as DDD: trpar = par / (1 + par))
  trparsopt <- BDR_transform_pars(initparsopt)
  trparsfix <- BDR_transform_pars(parsfix)

  # ---- Evaluate initial loglikelihood --------------------------------------
  initloglik <- catch_trunc(BDR_loglik_choosepar(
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
    dd_type     = dd_type,
    rhs         = rhs
  ))
  cat("The loglikelihood for the initial parameter values is", initloglik, "\n")
  utils::flush.console()

  if (initloglik == -Inf) {
    cat("Initial parameter values have zero likelihood.",
        "Try different starting values.\n")
    return(BDR_empty_result())
  }

  # ---- Optimize ------------------------------------------------------------
  optimpars <- c(tol, maxiter)
  out <- catch_trunc(DDD::optimizer(
    optimmethod = optimmethod,
    optimpars   = optimpars,
    fun         = BDR_loglik_choosepar,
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
    dd_type     = dd_type,
    rhs         = rhs,
    num_cycles  = num_cycles
  ))

  # ---- Package results -----------------------------------------------------
  if (out$conv != 0) {
    cat("Optimization has not converged. Try different initial values.\n")
    res <- BDR_empty_result()
    res$conv <- unlist(out$conv)
    return(res)
  }

  MLtrpars <- as.numeric(unlist(out$par))
  MLpars   <- BDR_untransform_pars(MLtrpars)
  if (cond > 0) {                      # check the truncation of the conditioning at the estimate itself
    catch_trunc(BDR_loglik_choosepar(trparsopt = MLtrpars, trparsfix = trparsfix, idparsopt = idparsopt,
                                     idparsfix = idparsfix, pars2 = pars2, net = net, missnumspec = missnumspec,
                                     methode = methode, root_state = root_state, lineage_types = lineage_types,
                                     dd_type = dd_type, rhs = rhs))
  }

  # Assemble full parameter vector
  allMLpars <- numeric(npar)
  allMLpars[idparsopt] <- MLpars
  if (length(idparsfix) > 0) allMLpars[idparsfix] <- parsfix
  if (allMLpars[7] > 1e7) allMLpars[7] <- Inf
  allMLpars <- BDR_pars11(allMLpars)             # equal rates when only 7 parameters are used

  ML  <- as.numeric(unlist(out$fvalues))
  res <- data.frame(
    lambda    = allMLpars[1],
    lambda_s0 = allMLpars[2],
    mu        = allMLpars[3],
    mu_s      = allMLpars[4],
    eta_h     = allMLpars[5],
    eta_i     = allMLpars[6],
    K         = allMLpars[7],
    eta_h_01  = allMLpars[8],
    eta_h_00  = allMLpars[9],
    eta_i_01  = allMLpars[10],
    eta_i_00  = allMLpars[11],
    loglik    = ML,
    df        = length(initparsopt),
    conv      = unlist(out$conv)
  )

  if (res$conv != 0 && changeloglikifnoconv) res$loglik <- -Inf

  cat(sprintf(
    "\nML estimates: lambda=%f, lambda_s0=%f, mu=%f, mu_s=%f,\n",
    allMLpars[1], allMLpars[2], allMLpars[3], allMLpars[4]))
  cat(sprintf(
    "              eta_h=%f, eta_i=%f, K=%f\n",
    allMLpars[5], allMLpars[6], allMLpars[7]))
  if (npar == 11) cat(sprintf(
    "              eta_h_01=%f, eta_h_00=%f, eta_i_01=%f, eta_i_00=%f\n",
    allMLpars[8], allMLpars[9], allMLpars[10], allMLpars[11]))
  cat(sprintf("Maximum loglikelihood: %f\n", ML))

  return(invisible(res))
}


# -----------------------------------------------------------------------
# Helper: count tip species in a network
# -----------------------------------------------------------------------
BDR_tip_count <- function(net) {
  sum(tabulate(net$edges$from, nbins = nrow(net$nodes)) == 0 &
        tabulate(net$edges$to, nbins = nrow(net$nodes)) == 1)
}


# -----------------------------------------------------------------------
# Helper: empty result data.frame for error returns
# -----------------------------------------------------------------------
BDR_empty_result <- function() {
  data.frame(
    lambda    = -1, lambda_s0 = -1, mu = -1, mu_s = -1,
    eta_h     = -1, eta_i     = -1, K  = -1,
    eta_h_01  = -1, eta_h_00  = -1, eta_i_01 = -1, eta_i_00 = -1,
    loglik    = -1, df = -1, conv = -1
  )
}
