# bdr_utils.R
#
# Helpers shared by the likelihood and the simulator.
#
# State vector of the likelihood.  A state is (mask, a0, n0, n1):
#   mask  the types of the m TRACKED lineages: bit i - 1 is 1 if the tracked lineage i is a 1-species
#         (it has a subpopulation), 0 if it is a 0-species;
#   a0    the number of 0-species among the p POOLED lineages (the other p - a0 are 1-species);
#   n0, n1  the numbers of unobserved 0- and 1-species, n0 + n1 <= nmax.
# The states are packed into a flat vector with the pair (n0, n1) varying fastest, then mask, then a0.

# Number of pairs (n0, n1) with n0 + n1 <= nmax.
bdr_npairs <- function(nmax) (nmax + 1L) * (nmax + 2L) / 2L

# Total dimension of the state vector for m tracked lineages and p pooled lineages.
bdr_state_dim <- function(m, p, nmax) {
  as.integer(2^m * (as.integer(p) + 1) * bdr_npairs(nmax))
}

# Convert (mask, a0, n0, n1) to a 1-based index (vectorized).  Returns NA if out of range.
# Pairs (n0, n1) are enumerated with n0 as the row: row n0 starts at n0 (nmax + 1) - n0 (n0 - 1) / 2.
bdr_idx <- function(mask, a0, n0, n1, m, p, nmax) {
  ok <- n0 >= 0 & n1 >= 0 & n0 + n1 <= nmax & a0 >= 0 & a0 <= p & mask >= 0 & mask < 2^m
  pair <- n0 * (nmax + 1) - n0 * (n0 - 1) / 2 + n1
  idx <- (a0 * 2^m + mask) * bdr_npairs(nmax) + pair + 1
  idx[!ok] <- NA
  as.integer(idx)
}

# Diversity-dependent rates at total species number N (linear diversity-dependence, as in DDD model 1):
#   lambda(N)   = max(0, lambda0   (1 - N/K))      speciation
#   lambda_s(N) = max(0, lambda_s0 (1 - N/K))      subdivision
#   mu          = mu0                              extinction (constant)
#   mu_s        = mu_s0                            subpopulation extinction (constant)
#   eta_h(N)    = max(0, eta_h0    (1 - N/K))      hybridization (creates a species)
#   eta_i       = eta_i0                           introgression (constant: creates no species)
bdr_rates <- function(pars, N) {
  lambda0  <- pars[1]; lambdas0 <- pars[2]
  mu0      <- pars[3]; mus0     <- pars[4]
  etah0    <- pars[5]; etai0    <- pars[6]
  K        <- pars[7]
  list(
    lambda  = max(0, lambda0  * (1 - N / K)),
    lambdas = max(0, lambdas0 * (1 - N / K)),
    mu      = mu0,
    mus     = mus0,
    etah    = max(0, etah0 * (1 - N / K)),
    etai    = etai0
  )
}
