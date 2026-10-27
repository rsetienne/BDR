# bdr_loglik.R
#
# Log-likelihood of a phylogenetic network under the extended
# birth-death-reticulation model (Section 3 of main.tex).  The computation
# itself is in bdr_loglik_net.R; this file holds the user-level function and
# the wrappers used by the optimizer.

#' Log-likelihood of a phylogenetic network under the extended BDR model
#'
#' Computes the log-likelihood of a phylogenetic network under the extended
#' birth-death-reticulation (BDR) model with diversity-dependent rates.
#' The extended model (Section 3 of Etienne & Haegeman, in prep.) tracks
#' species with and without subpopulations (0-species and 1-species).
#' A hybridization of the subpopulations of two 1-species creates a new species;
#' an introgression of the subpopulations of two 1-species creates no species and
#' has no direction.
#'
#' @details
#' \strong{Subdivisions are not seen.} In a reconstructed network a subpopulation is not a lineage,
#' and the time between the subdivision of a species and the reticulation that uses its subpopulation
#' is unknown. The network therefore has the reticulation at its own age, joined to the lineages of the
#' species that take part in it: by a branch of length zero if the species continues after the
#' reticulation (an attachment), or by a branch of positive length if it has no extant descendants after the
#' reticulation (only possible for a parent of a hybrid). An introgression needs two branches of length zero.
#' See \code{\link{bdr_newick2net}}. The zero length is not a waiting time of zero: the likelihood
#' integrates over all possible waiting times between the subdivision and the reticulation. The waiting
#' time belongs to a lineage (it starts when the lineage begins, or at its last reticulation, after which it
#' is a 0-species), so a young lineage has had little time to subdivide and an old one a long time. A long
#' wait means a small reticulation rate: the subdivision took place early, without a reticulation.
#' A hybridization shows that the new species exists, so a network with hybridizations also carries
#' information on the subdivision rate; a network with only introgressions carries little, because
#' the rates of subdivision, of loss of the subpopulation and of introgression are then hard to separate.
#'
#' \strong{Types of lineages.} With \code{lineage_types = "exact"} (default) the likelihood keeps the type
#' (0- or 1-species) of every lineage that still has an event ahead, and counts the types of the lineages that
#' go straight to a tip. This is exact. The cost grows as 2 to the power of the largest number of lineages that
#' are tracked at the same time (\code{pars2[7]}, \code{max_tracked}, default 10). With \code{lineage_types = "pooled"} all
#' lineages are treated as exchangeable, which is an approximation (it is exact when at most two lineages
#' are alive at every reticulation) whose cost is polynomial in the number of lineages.
#'
#' @param pars1 Numeric vector of 7 model parameters:
#'   \cr \code{pars1[1]} = lambda0, intrinsic speciation rate
#'   \cr \code{pars1[2]} = lambda_s0, intrinsic subdivision rate
#'   \cr \code{pars1[3]} = mu0, full-species extinction rate
#'   \cr \code{pars1[4]} = mu_s0, subpopulation extinction rate
#'   \cr \code{pars1[5]} = eta_h0, hybridization rate (per pair of 1-species)
#'   \cr \code{pars1[6]} = eta_i0, introgression rate (per pair of 1-species)
#'   \cr \code{pars1[7]} = K, carrying capacity (diversity-dependence)
#' @param pars2 Numeric vector of settings:
#'   \cr \code{pars2[1]} = nmax, maximum number of unobserved species tracked
#'   \cr \code{pars2[2]} = cond, conditioning, as in \code{DDD::dd_loglik}:
#'     0 = conditioning on the crown (or stem) age only;
#'     1 = also on non-extinction of the phylogeny (for a crown: both crown lineages have extant
#'     descendants; for a stem: the clade survives);
#'     2 = also on the total number of extant species, \code{S + missnumspec} (and, for a crown, on both crown
#'     lineages having extant descendants). The likelihood is divided by the probability of the
#'     conditioning event, computed for the unconditioned process of species numbers (a hybrid
#'     descends from both of its parents). The cost grows quickly with the maximum number of species
#'     (\code{nmax + S}, or the carrying capacity \code{K} if that is smaller). \code{cond = 3} of DDD
#'     (conditioning on the number of species without the age) is not implemented.
#'   \cr \code{pars2[3]} = verbose, print parameters and loglik (1) or not (0)
#'   \cr \code{pars2[4]} = abstolint, absolute tolerance of the ODE solver (default 1e-14)
#'   \cr \code{pars2[5]} = reltolint, relative tolerance of the ODE solver (default 1e-10)
#'   \cr \code{pars2[6]} = nmax_cond, maximum number of unobserved species in the process used for the
#'     conditioning (default: \code{nmax = pars2[1]}). The largest number of species of that process is
#'     \code{nmax_cond + S + missnumspec}, or the carrying capacity \code{K} if that is smaller; it grows
#'     adaptively until the probability mass that leaves the truncation is below 1e-6. If that limit is
#'     reached first, a warning of class \code{bdr_cond_truncation} is given: the probability of the
#'     conditioning event, and hence the conditioned likelihood, is then only approximate (the error is of
#'     the order of twice the lost mass). The cost of the conditioning grows steeply with \code{nmax_cond}
#'     (the number of states is of the order of the fourth power of the largest number of species).
#'   \cr \code{pars2[7]} = max_tracked, the largest number of lineages whose types are tracked at the same
#'     time with \code{lineage_types = "exact"} (default 10). A network that needs more is refused with an error
#'     that says so.
#' @param net A phylogenetic network of class \code{bdrnet} with the extant species
#'   only, e.g. \code{sim$tes} from \code{\link{bdr_sim}}. A hybridization is a node with
#'   two parents and one child; an introgression is a node with two parents and no child. The branches
#'   into a reticulation node have length zero (an attachment) or a positive length (a parent without extant
#'   descendants after a hybridization); see Details.
#' @param missnumspec Integer, total number of missing species (unsampled but
#'   extant). A missing species can be a 0-species or a 1-species (with a subpopulation) at the
#'   present: the likelihood sums over all numbers of each kind that add up to \code{missnumspec}, in the
#'   same way as it sums over the types of the observed species. (Up to version 0.2.9 only the case in
#'   which all missing species are 0-species was counted.) Default is 0.
#' @param methode How the dynamics between two nodes are computed. The right-hand side of the ODE is
#'   written in the style of \code{DDD::dd_loglik_rhs} (shifted copies of the state vector, no matrix) and
#'   solved with C++ code (Rcpp) and a stepper of Boost.odeint, as in DDD:
#'   \code{"odeint::runge_kutta_fehlberg78"} (default), \code{"odeint::runge_kutta_cash_karp54"},
#'   \code{"odeint::runge_kutta_dopri5"} or \code{"odeint::bulirsch_stoer"}. \code{"lsoda"} solves the same
#'   equation in R with \code{deSolve::ode}, and \code{"analytical"} builds the generator matrix and uses a
#'   matrix exponential. All methods give the same likelihood (differences of about 1e-10); the odeint
#'   methods are the fastest (about 6 to 10 times faster than \code{"lsoda"}, and \code{"analytical"} is
#'   much slower still for larger problems), and \code{"analytical"} serves as a reference.
#' @param root_state Initial state at the root: \code{"all0"} (default) means
#'   all root lineages are 0-species; \code{"uniform"} puts equal probability
#'   on every number of 0-species among the root lineages.
#' @param lineage_types \code{"exact"} (default) tracks the types of the lineages that still have an event
#'   ahead; \code{"pooled"} treats all lineages as exchangeable (an approximation); see Details.
#' @return The log-likelihood (a single numeric value; \code{-Inf} if the
#'   parameters are invalid or the network has zero likelihood). The likelihood is the
#'   density of one labeled configuration of the network (as in DDD, where the
#'   phylogeny likelihood treats the crown lineages as labeled).
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{bdr_ML}}, \code{\link{bdr_sim}}
#' @references Etienne, R.S. & B. Haegeman. Birth-death-reticulation model
#'   (in preparation).
#' @export bdr_loglik
bdr_loglik <- function(pars1, pars2, net,
                       missnumspec = 0L,
                       methode     = bdr_methods,
                       root_state  = c("all0", "uniform"),
                       lineage_types = c("exact", "pooled")) {
  methode <- match.arg(methode)
  root_state <- match.arg(root_state)
  lineage_types <- match.arg(lineage_types)
  if (!inherits(net, "bdrnet")) {
    stop("net must be a network of class 'bdrnet' (e.g. sim$tes from bdr_sim())")
  }
  bdr_loglik_net(pars1, pars2, net, missnumspec, root_state, methode, lineage_types)
}


# -----------------------------------------------------------------------
# Parameter transformation helpers (identical to DDD)
# -----------------------------------------------------------------------
bdr_transform_pars <- function(pars) {
  trpars <- sign(pars) * pars / (sign(pars) + pars)
  trpars[pars == 0]    <- 0
  trpars[pars == Inf]  <- 1
  trpars[pars == -Inf] <- -1
  trpars
}

bdr_untransform_pars <- function(trpars) {
  pars <- sign(trpars) * trpars / (sign(trpars) - trpars)
  pars[trpars == 0]  <- 0
  pars[trpars == 1]  <- Inf
  pars[trpars == -1] <- -Inf
  pars
}


# -----------------------------------------------------------------------
# Wrapper used by optimizer (analogous to dd_loglik_choosepar in DDD)
# -----------------------------------------------------------------------
bdr_loglik_choosepar <- function(trparsopt, trparsfix,
                                  idparsopt, idparsfix,
                                  pars2, net,
                                  missnumspec = 0L,
                                  methode     = bdr_methods[1],
                                  root_state  = "all0",
                                  lineage_types = "exact") {
  # Assemble full parameter vector from optimized + fixed parts
  np      <- length(idparsopt) + length(idparsfix)
  allpars <- numeric(np)
  allpars[idparsopt] <- bdr_untransform_pars(trparsopt)
  if (length(idparsfix) > 0) {
    allpars[idparsfix] <- bdr_untransform_pars(trparsfix)
  }

  # Guard against infinite carrying capacity
  K <- allpars[7]
  if (K > 1e7) allpars[7] <- Inf

  bdr_loglik(pars1 = allpars, pars2 = pars2, net = net, missnumspec = missnumspec,
             methode = methode, root_state = root_state, lineage_types = lineage_types)
}
