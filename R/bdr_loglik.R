# bdr_loglik.R
#
# Log-likelihood of a phylogenetic network under the birth-death-reticulation model of version 1.0.0
# (Section 3 of main.tex).  The computation itself is in bdr_loglik_net.R (with bdr_state.R, bdr_terms.R and
# bdr_events.R); this file holds the user-level function and the wrappers used by the optimizer.

#' Log-likelihood of a phylogenetic network under the birth-death-reticulation model
#'
#' Computes the log-likelihood of a phylogenetic network under the birth-death-reticulation (BDR) model with
#' diversity-dependent rates (version 1.0.x; Section 3 of Etienne & Haegeman, in prep.). Two types of diversity
#' dependence are available (argument \code{dd_type}, new in version 1.0.2).
#'
#' @details
#' \strong{The model.} A species is a 0-species (one subpopulation) or a 1-species (two subpopulations that came from a
#' subdivision). A 0-species subdivides at rate \code{lambda_s(N) = lambda_s0 max(0, 1 - N/K)}, where N is the number
#' of subpopulations of all species, seen and unseen. With \code{dd_type = "population"} (the default, the model of versions 1.0.0
#' and 1.0.1) this is the only rate that depends on diversity. A 1-species
#' completes its speciation at rate \code{lambda}: its two subpopulations become two 0-species, and the divergence
#' time of the two species is the time of the \emph{subdivision}, which is the node of the network. A 1-species loses
#' one of its subpopulations at rate \code{mu_s} (and becomes a 0-species) and goes extinct at rate \code{mu} (both
#' subpopulations). Two different species hybridize at a rate \code{eta_h} per pair of species and introgress at a rate
#' \code{eta_i} per pair of species; the rates depend on the types of the pair (00, 01 or 11), see \code{pars1}. For
#' a 1-species the subpopulation that takes part is chosen at random. In a hybridization of two 0-species the two parents
#' disappear and the hybrid (a 0-species) remains; in a hybridization of a 0-species and a 1-species the 0-species
#' disappears, the 1-species continues as a 0-species (with its other subpopulation) and the hybrid is a new 0-species;
#' in a hybridization of two 1-species both continue as 0-species and the hybrid is a new 0-species. An introgression
#' changes no type and creates no species; it only connects the two lineages.
#'
#' \strong{The observed network.} The lineages of the network are lineages of subpopulations. At the present one
#' subpopulation of every extant species is sampled (the only one of a 0-species, one of the two, chosen at random, of a
#' 1-species), so a 1-species at the present is one tip and its subdivision is not a node. A subdivision is a node (one
#' parent, two children) if both new subpopulations have sampled descendants; a hybridization is a node with two parents
#' of \emph{positive} branch length and one child, if the hybrid has sampled descendants; an introgression is two attachment
#' nodes, one on each lineage, joined by branches of length \emph{zero} to a node without child, if both lineages that
#' take part have sampled descendants. See \code{\link{BDR_newick2net}}. Everything else (subdivisions of which only one
#' subpopulation has sampled descendants, losses of subpopulations, extinctions, hybridizations of which the hybrid has no sampled
#' descendants, introgressions with a lineage without sampled descendants) is unseen and summed over.
#'
#' \strong{Exact computation.} The likelihood tracks the type of every lineage that still has a node ahead: a lone 0-species, a
#' 1-species whose other subpopulation is not observed, or a member of a pair of lineages that came from a visible
#' subdivision (pending until the speciation is completed, or until a subpopulation is lost or takes part in a
#' hybridization). The lineages that go straight to a tip are counted. This is exact. The cost grows with the number of
#' configurations of the tracked lineages (\code{max_tracked}, \code{pars2[7]}, is the base-2 logarithm of the largest number of
#' configurations; default 10).
#'
#' \strong{Two types of diversity dependence (\code{dd_type}).} Let \code{f(N) = max(0, 1 - N/K)}.
#' With \code{dd_type = "population"} (the default) \code{N} is the number of \emph{subpopulations} of all species (a 0-species has
#' one, a 1-species two) and only the subdivision rate depends on it: \code{lambda_s(N) = lambda_s0 f(N)}. With
#' \code{dd_type = "species"} \code{N} is the number of \emph{species} of all species (0-species and 1-species count one each,
#' seen and unseen, extant at that moment) and only the events that \emph{increase} the number of species depend on it: the completion
#' of a speciation, \code{lambda(N) = lambda f(N)}, and the hybridization of two 1-species (the two parents continue as 0-species and
#' the hybrid is new), \code{eta_h_11(N) = eta_h_11 f(N)}. The hybridization of two 0-species (the number of species decreases by one)
#' and of a 0-species and a 1-species (the number stays the same) are constant, as are the subdivision rate \code{lambda_s0}, the
#' loss of a subpopulation \code{mu_s}, the extinction rate \code{mu} and the introgression rates. (Version 1.0.2 multiplied all
#' three hybridization rates by \code{f(N)}.) Under \code{dd_type = "species"} the number of species cannot exceed \code{K}, whatever
#' the number of subpopulations.
#'
#' @param pars1 Numeric vector of 7 or 11 model parameters:
#'   \cr \code{pars1[1]} = lambda, completion rate of a speciation (of a 1-species; constant)
#'   \cr \code{pars1[2]} = lambda_s0, intrinsic subdivision rate
#'   \cr \code{pars1[3]} = mu, extinction rate of a species (constant)
#'   \cr \code{pars1[4]} = mu_s, rate of loss of one subpopulation of a 1-species (constant)
#'   \cr \code{pars1[5]} = eta_h, hybridization rate per pair of species (eta_h_11 if there are 11 parameters)
#'   \cr \code{pars1[6]} = eta_i, introgression rate per pair of species (eta_i_11 if there are 11 parameters)
#'   \cr \code{pars1[7]} = K, carrying capacity
#'   \cr \code{pars1[8:11]} = eta_h_01, eta_h_00, eta_i_01, eta_i_00 (optional): the hybridization rate of a 0-species and
#'   a 1-species, of two 0-species, and the introgression rates of a 0-species and a 1-species, and of two 0-species.
#'   With 7 parameters, all three hybridization rates are equal and all three introgression rates are equal; this is the
#'   option for applications to observed networks, in which the type of a species is not known.
#' @param pars2 Numeric vector of settings:
#'   \cr \code{pars2[1]} = nmax, maximum number of unobserved species tracked
#'   \cr \code{pars2[2]} = cond, conditioning, as in \code{DDD::dd_loglik}:
#'     0 = conditioning on the crown (or stem) age only;
#'     1 = also on non-extinction of the phylogeny (for a crown: both crown lineages have extant
#'     descendants; for a stem: the clade survives);
#'     2 = also on the total number of extant species, \code{S + missnumspec} (and, for a crown, on both crown lineages
#'     having extant descendants). The likelihood is divided by the probability of the
#'     conditioning event, computed for the process of species numbers (a hybrid
#'     descends from both of its parents). The cost grows quickly with the maximum number of species
#'     (\code{nmax + S}, or the carrying capacity \code{K} if that is smaller). \code{cond = 3} of DDD
#'     (conditioning on the number of species without the age) is not implemented.
#'   \cr \code{pars2[3]} = verbose, print parameters and loglik (1) or not (0)
#'   \cr \code{pars2[4]} = abstolint, absolute tolerance of the ODE solver (default 1e-14; not used by
#'     \code{methode = "uniformization"})
#'   \cr \code{pars2[5]} = reltolint, relative tolerance of the ODE solver (default 1e-10). For
#'     \code{methode = "uniformization"} it is the relative error of the sum that is allowed for every interval between
#'     two nodes (values between 1e-16 and 1e-3 are used; the smallest value costs about a fifth more time than 1e-10)
#'   \cr \code{pars2[6]} = nmax_cond, maximum number of unobserved species in the process used for the
#'     conditioning (default: \code{nmax = pars2[1]}). The largest number of species of that process is
#'     \code{nmax_cond + S + missnumspec}, or the carrying capacity \code{K} if that is smaller; it grows
#'     adaptively until the probability mass that leaves the truncation is below 1e-6. If that limit is
#'     reached first, a warning of class \code{BDR_cond_truncation} is given: the probability of the
#'     conditioning event, and hence the conditioned likelihood, is then only approximate (the error is of
#'     the order of twice the lost mass). The cost of the conditioning grows steeply with \code{nmax_cond}
#'     (the number of states is of the order of the fourth power of the largest number of species).
#'   \cr \code{pars2[7]} = max_tracked, the base-2 logarithm of the largest number of configurations of the types of the
#'     tracked lineages (a single lineage has 2 configurations, a pair of lineages 5; default 10). A network that
#'     needs more is refused with an error that says so.
#' @param net A phylogenetic network of class \code{bdrnet} with the extant species
#'   only, e.g. \code{sim$tes} from \code{\link{BDR_sim}}. A hybridization is a node with
#'   two parents (branches of positive length) and one child; an introgression is a node with two parents (branches of length
#'   zero, from attachment nodes) and no child; see Details.
#' @param missnumspec Integer, total number of missing species (unsampled but
#'   extant). A missing species can be a 0-species or a 1-species at the
#'   present: the likelihood sums over all numbers of each kind that add up to \code{missnumspec}. Default is 0.
#' @param methode How the dynamics between two nodes are computed. The equation between two nodes is linear with a constant
#'   matrix. \code{"uniformization"} (the default; new in version 1.0.16) writes its solution as a sum of products of
#'   that matrix with the state, weighted with Poisson probabilities; the terms are computed in C++ and all numbers that
#'   are added are positive, so there is no step size to choose and no loss of digits. It needs several times fewer
#'   evaluations of the right-hand side than the other methods, and the sum stops when the rest is below the relative
#'   tolerance \code{pars2[5]} (the absolute tolerance \code{pars2[4]} is not used).
#'   The other methods solve the same equation as an ODE. The right-hand side is
#'   written in the style of \code{DDD::dd_loglik_rhs} (shifted copies of the state vector, no matrix) and
#'   solved with C++ code (Rcpp) and a stepper of Boost.odeint, as in DDD:
#'   \code{"odeint::runge_kutta_fehlberg78"} (the default up to version 1.0.15), \code{"odeint::runge_kutta_cash_karp54"},
#'   \code{"odeint::runge_kutta_dopri5"} or \code{"odeint::bulirsch_stoer"}. \code{"lsoda"} solves the same
#'   equation in R with \code{deSolve::ode}, and \code{"analytical"} builds the generator matrix and uses a
#'   matrix exponential. \code{"scipy::dop853"} and \code{"scipy::expm_multiply"} (new in version 1.0.15) give
#'   the same arrays to Python, where SciPy solves the equation with \code{scipy.integrate.solve_ivp} (method
#'   DOP853) or computes the action of the matrix exponential with \code{scipy.sparse.linalg.expm_multiply}
#'   (this one works to rounding error and does not use the tolerances \code{atol} and \code{rtol}). The SciPy
#'   methods need the R package \pkg{reticulate}, Python, NumPy and SciPy; see \code{\link{BDR_python_available}}.
#'   The equations for the conditioning (\code{cond}) are solved with the same method (with \code{deSolve::ode} for
#'   \code{"lsoda"} and \code{"analytical"}). All methods give the same likelihood
#'   (differences of about 1e-10 with the default tolerances); \code{"analytical"} serves as a reference.
#' @param root_state Initial state at the root: \code{"all0"} (default) means
#'   all root lineages are 0-species; \code{"uniform"} puts equal probability
#'   on every number of 1-species among the root lineages.
#' @param lineage_types \code{"exact"} (default). (The option \code{"pooled"} of versions up to 0.3.3, an approximation that treats all
#'   lineages as exchangeable, is not available in version 1.0.x.)
#' @param rhs How the right-hand side of the equation is evaluated. \code{"direct"} computes the index and the coefficient of
#'   every term from the state itself and stores nothing per state, and it also carries out the
#'   transition at the nodes of the network in C++, from a table with one row per configuration of the tracked lineages, so that
#'   R holds no vector with an element per state other than the state vector. It is available for \code{"uniformization"}
#'   and the odeint methods. \code{"tables"} builds in R, for
#'   every state and every term of the equation, the index of the state that feeds it and the coefficient, and stores them
#'   (the tables need about 12 to 28 bytes for every state and every term, and R vectors per state: gigabytes for networks of
#'   20 tips); the methods \code{"lsoda"}, \code{"analytical"} and \code{"scipy::..."} need them. \code{"auto"} (the default
#'   since version 1.0.16) is \code{"direct"} where it is available and \code{"tables"} otherwise (up to version 1.0.15
#'   the default was \code{"tables"}). Both give the same likelihood (up to the tolerance of the solver). In version 1.0.16 the
#'   direct right-hand side was rewritten: it is now faster than the tables.
#' @param dd_type The type of diversity dependence: \code{"population"} (default; the number of subpopulations \code{N} decreases the
#'   subdivision rate, as in versions 1.0.0 and 1.0.1) or \code{"species"} (the number of species \code{N} decreases the completion
#'   rate and the rate of the hybridization of two 1-species); see Details.
#' @return The log-likelihood (a single numeric value; \code{-Inf} if the
#'   parameters are invalid or the network has zero likelihood). The likelihood is the
#'   density of one labeled configuration of the network (as in DDD, where the
#'   phylogeny likelihood treats the crown lineages as labeled).
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{BDR_ML}}, \code{\link{BDR_sim}}
#' @references Etienne, R.S. & B. Haegeman. Birth-death-reticulation model
#'   (in preparation).
#' @export BDR_loglik
BDR_loglik <- function(pars1, pars2, net,
                       missnumspec = 0L,
                       methode     = BDR_methods,
                       root_state  = c("all0", "uniform"),
                       lineage_types = c("exact", "pooled"),
                       dd_type     = BDR_dd_types,
                       rhs         = c("auto", "direct", "tables")) {
  methode <- match.arg(methode)
  rhs <- match.arg(rhs)
  root_state <- match.arg(root_state)
  lineage_types <- match.arg(lineage_types)
  dd_type <- match.arg(dd_type)
  if (!inherits(net, "bdrnet")) {
    stop("net must be a network of class 'bdrnet' (e.g. sim$tes from BDR_sim())")
  }
  BDR_loglik_net(pars1, pars2, net, missnumspec, root_state, methode, lineage_types, dd_type, rhs)
}


# -----------------------------------------------------------------------
# Parameter transformation helpers (identical to DDD)
# -----------------------------------------------------------------------
BDR_transform_pars <- function(pars) {
  trpars <- sign(pars) * pars / (sign(pars) + pars)
  trpars[pars == 0]    <- 0
  trpars[pars == Inf]  <- 1
  trpars[pars == -Inf] <- -1
  trpars
}

BDR_untransform_pars <- function(trpars) {
  pars <- sign(trpars) * trpars / (sign(trpars) - trpars)
  pars[trpars == 0]  <- 0
  pars[trpars == 1]  <- Inf
  pars[trpars == -1] <- -Inf
  pars
}


# -----------------------------------------------------------------------
# Wrapper used by optimizer (analogous to dd_loglik_choosepar in DDD)
# -----------------------------------------------------------------------
BDR_loglik_choosepar <- function(trparsopt, trparsfix,
                                  idparsopt, idparsfix,
                                  pars2, net,
                                  missnumspec = 0L,
                                  methode     = BDR_methods[1],
                                  root_state  = "all0",
                                  lineage_types = "exact",
                                  dd_type = "population",
                                  rhs = "auto") {
  # Assemble full parameter vector from optimized + fixed parts
  np      <- length(idparsopt) + length(idparsfix)
  allpars <- numeric(np)
  allpars[idparsopt] <- BDR_untransform_pars(trparsopt)
  if (length(idparsfix) > 0) {
    allpars[idparsfix] <- BDR_untransform_pars(trparsfix)
  }

  # Guard against infinite carrying capacity
  K <- allpars[7]
  if (K > 1e7) allpars[7] <- Inf

  BDR_loglik(pars1 = allpars, pars2 = pars2, net = net, missnumspec = missnumspec,
             methode = methode, root_state = root_state, lineage_types = lineage_types, dd_type = dd_type, rhs = rhs)
}
