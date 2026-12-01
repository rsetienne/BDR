# bdr_utils.R
#
# Parameters and rates of the model of version 1.0.0, shared by the likelihood, the conditioning and the simulator.
#
# THE PARAMETERS.  The full parameter vector has 11 elements
#    1  lambda      completion of a speciation (of a 1-species; constant)
#    2  lambda_s0   subdivision of a 0-species (the only rate that depends on diversity)
#    3  mu          extinction of a species (constant)
#    4  mu_s        loss of one subpopulation of a 1-species (constant)
#    5  eta_h_11    hybridization of two 1-species (per pair of species; constant)
#    6  eta_i_11    introgression between two 1-species (per pair of species; constant)
#    7  K           carrying capacity
#    8  eta_h_01    hybridization of a 0-species and a 1-species
#    9  eta_h_00    hybridization of two 0-species
#   10  eta_i_01    introgression between a 0-species and a 1-species
#   11  eta_i_00    introgression between two 0-species
# A vector of 7 elements (the first seven of the full vector) sets all three hybridization rates equal to
# eta_h = pars[5] and all three introgression rates equal to eta_i = pars[6].  This is the option for applications
# to observed networks, in which the type of a species (0 or 1) is not known.
#
# THE RATES AND THE TYPE OF DIVERSITY DEPENDENCE (argument dd_type, new in version 1.0.2).  Let f(N) = max(0, 1 - N / K).
#   dd_type = "population"  (the model of 1.0.0 and 1.0.1)  N is the number of SUBPOPULATIONS of all species (a 0-species has
#                           one, a 1-species has two).  Only the subdivision depends on N: lambda_s(N) = lambda_s0 f(N).
#   dd_type = "species"     N is the number of SPECIES of all species (0-species and 1-species count one each).  Only the
#                           events that INCREASE the number of species depend on N: the completion of a speciation
#                           lambda(N) = lambda f(N) (a 1-species becomes two species) and the hybridization of two 1-species
#                           eta_h_11(N) = eta_h_11 f(N) (two species and the hybrid: the number of species increases by one).
#                           The hybridization of two 0-species (the number decreases by one) and of a 0- and a 1-species (the
#                           number stays the same) are constant, and so are the subdivision rate lambda_s0, the loss of a
#                           subpopulation, the extinction and the three introgression rates.  (Version 1.0.2 multiplied all
#                           three hybridization rates by f(N); that was changed in 1.0.3.)
# The number that is passed as N to BDR_rates_vec must be the number that belongs to dd_type (see BDR_dd_count).

# The full vector of 11 parameters (a vector of 7 is expanded: the three hybridization rates and the three
# introgression rates are equal).
BDR_pars11 <- function(pars) {
  pars <- as.numeric(pars)                    # the names are dropped: a named vector would give named rates, and the simulator
                                              # reads the names of the event rates it builds from them
  if (length(pars) == 7) return(c(pars, pars[5], pars[5], pars[6], pars[6]))
  pars
}

# Names of the parameters, in the order of the full vector
BDR_par_names <- c("lambda", "lambda_s0", "mu", "mu_s", "eta_h_11", "eta_i_11", "K",
                   "eta_h_01", "eta_h_00", "eta_i_01", "eta_i_00")

# Are the parameters valid (7 or 11 non-negative numbers, K > 0)?
BDR_pars_ok <- function(pars) {
  length(pars) %in% c(7, 11) && is.numeric(pars) && !anyNA(pars) && all(pars >= 0) && pars[7] > 0
}

# The valid values of dd_type.  The first one is the default (the model of versions 1.0.0 and 1.0.1).
BDR_dd_types <- c("population", "species")

# Check dd_type: a single string that is one of BDR_dd_types (partial matching is not used, so that a typo is an error)
BDR_check_dd_type <- function(dd_type) {
  if (length(dd_type) != 1 || !is.character(dd_type) || !dd_type %in% BDR_dd_types) {
    stop("dd_type must be \"population\" or \"species\"")
  }
  dd_type
}

# The number N that the diversity dependence uses, from the number of subpopulations `npop` and the numbers of 0-species
# and 1-species (n0, n1): the number of subpopulations (n0 + 2 n1) or of species (n0 + n1).  The arguments may be vectors.
BDR_dd_count <- function(dd_type, n0, n1) if (dd_type == "species") n0 + n1 else n0 + 2 * n1

# The rates at N (N may be a vector).  N is the number of subpopulations (dd_type = "population") or of species
# (dd_type = "species").  With "population" only the subdivision rate is a vector (it depends on N) and the other rates
# are constants; with "species" the completion rate and the rate of the hybridization of two 1-species are vectors (they
# increase the number of species) and the other rates are constants.
BDR_rates_vec <- function(pars, N, dd_type = "population") {
  pars <- BDR_pars11(pars)
  f <- pmax(0, 1 - N / pars[7])
  if (dd_type == "species") {
    list(ls = pars[2], lam = pars[1] * f, mu = pars[3], mus = pars[4],
         eh11 = pars[5] * f, eh01 = pars[8], eh00 = pars[9],
         ei11 = pars[6], ei01 = pars[10], ei00 = pars[11])
  } else {
    list(ls = pars[2] * f, lam = pars[1], mu = pars[3], mus = pars[4],
         eh11 = pars[5], eh01 = pars[8], eh00 = pars[9],
         ei11 = pars[6], ei01 = pars[10], ei00 = pars[11])
  }
}

# The same for a single N (used by the simulator)
BDR_rates <- function(pars, N, dd_type = "population") BDR_rates_vec(pars, N, dd_type)

# ---- the index of a state ------------------------------------------------------------------------------------
# The state of the likelihood is described in bdr_loglik_net.R.  The number of pairs (n0, n1) of unobserved
# species with n0 + n1 <= nmax:
BDR_npairs <- function(nmax) (nmax + 1L) * (nmax + 2L) / 2L

# Position of the pair (n0, n1) among the pairs (n0 is the row; n1 varies fastest), 0-based; NA if outside.
BDR_pair_index <- function(n0, n1, nmax) {
  ok <- n0 >= 0 & n1 >= 0 & n0 + n1 <= nmax
  pair <- n0 * (nmax + 1) - n0 * (n0 - 1) / 2 + n1
  pair[!ok] <- NA
  pair
}

# Axis labels and titles for the plots, with Greek letters: the parameter names "lambda", "lambda_s0", "mu_s", "eta_h", "eta_tilde_i", ...
# become the plotmath expressions lambda, lambda[s0], mu[s], eta[h], tilde(eta)[i]. With log10 = TRUE the label reads "log10 <parameter>".
# The carrying capacity "K" is shown in italics, italic(K), as in the equations. A name that is not known is shown as it is.
BDR_param_label <- function(nm, log10 = FALSE) {
  known <- c(lambda = "lambda", lambda_0 = "lambda[0]", lambda_s = "lambda[s]", lambda_s0 = "lambda[s0]",
             mu = "mu", mu_s = "mu[s]", eta = "eta", eta_h = "eta[h]", eta_i = "eta[i]",
             eta_tilde = "tilde(eta)", eta_tilde_h = "tilde(eta)[h]", eta_tilde_i = "tilde(eta)[i]",
             K = "italic(K)")
  one <- function(s) {
    t <- if (s %in% names(known)) known[[s]] else paste0("'", s, "'")
    if (log10) t <- paste0("log[10]~", t)
    parse(text = t, keep.source = FALSE)[[1]]
  }
  as.expression(lapply(nm, one))
}
