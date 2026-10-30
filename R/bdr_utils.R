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
# THE RATES.  N is the number of subpopulations (a 0-species has one, a 1-species has two), of all species.  Only the
# subdivision depends on N: lambda_s(N) = lambda_s0 max(0, 1 - N / K).

# The full vector of 11 parameters (a vector of 7 is expanded: the three hybridization rates and the three
# introgression rates are equal).
bdr_pars11 <- function(pars) {
  pars <- as.numeric(pars)                    # the names are dropped: a named vector would give named rates, and the simulator
                                              # reads the names of the event rates it builds from them
  if (length(pars) == 7) return(c(pars, pars[5], pars[5], pars[6], pars[6]))
  pars
}

# Names of the parameters, in the order of the full vector
bdr_par_names <- c("lambda", "lambda_s0", "mu", "mu_s", "eta_h_11", "eta_i_11", "K",
                   "eta_h_01", "eta_h_00", "eta_i_01", "eta_i_00")

# Are the parameters valid (7 or 11 non-negative numbers, K > 0)?
bdr_pars_ok <- function(pars) {
  length(pars) %in% c(7, 11) && is.numeric(pars) && !anyNA(pars) && all(pars >= 0) && pars[7] > 0
}

# The rates at N subpopulations (N may be a vector).  Only the subdivision rate is a vector (it depends on N);
# the other rates are constants.
bdr_rates_vec <- function(pars, N) {
  pars <- bdr_pars11(pars)
  list(ls = pars[2] * pmax(0, 1 - N / pars[7]), lam = pars[1], mu = pars[3], mus = pars[4],
       eh11 = pars[5], eh01 = pars[8], eh00 = pars[9],
       ei11 = pars[6], ei01 = pars[10], ei00 = pars[11])
}

# The same for a single N (used by the simulator)
bdr_rates <- function(pars, N) bdr_rates_vec(pars, N)

# ---- the index of a state ------------------------------------------------------------------------------------
# The state of the likelihood is described in bdr_loglik_net.R.  The number of pairs (n0, n1) of unobserved
# species with n0 + n1 <= nmax:
bdr_npairs <- function(nmax) (nmax + 1L) * (nmax + 2L) / 2L

# Position of the pair (n0, n1) among the pairs (n0 is the row; n1 varies fastest), 0-based; NA if outside.
bdr_pair_index <- function(n0, n1, nmax) {
  ok <- n0 >= 0 & n1 >= 0 & n0 + n1 <= nmax
  pair <- n0 * (nmax + 1) - n0 * (n0 - 1) / 2 + n1
  pair[!ok] <- NA
  pair
}
