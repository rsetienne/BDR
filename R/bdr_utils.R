# bdr_utils.R
#
# Helpers shared by the likelihood and the simulator.
#
# State vector of the likelihood: the states (n0, n1, a0) with n0, n1 >= 0,
# n0 + n1 <= nmax (unobserved 0- and 1-species) and a0 in 0..k (number of the
# k free observed lineages that are 0-species) are packed into a flat vector.

# Total dimension of the state vector for k free lineages.
bdr_state_dim <- function(k, nmax) {
  n_pairs  <- (nmax + 1L) * (nmax + 2L) / 2L
  # k0 runs from 0 to k, i.e. k + 1 values (k = 0 gives the single value k0 = 0)
  as.integer(n_pairs * (as.integer(k) + 1L))
}

# Convert (n0, n1, a0) to a 1-based index.  Returns NA if out of range.
# Pairs (n0,n1) are enumerated in row-major order with n0 as the row:
#   row n0 starts at index  n0*(nmax+1) - n0*(n0-1)/2  (0-based within pairs)
bdr_idx <- function(n0, n1, k0, k, nmax) {
  if (n0 < 0 || n1 < 0 || n0 + n1 > nmax) return(NA_integer_)
  if (k0 < 0 || k0 > k)                    return(NA_integer_)
  n_pairs  <- as.integer((nmax + 1L) * (nmax + 2L) / 2L)
  row_start <- if (n0 == 0L) 0L else
                 as.integer(n0 * (nmax + 1L) - n0 * (n0 - 1L) / 2L)
  pair_idx  <- row_start + n1              # 0-based
  as.integer(k0 * n_pairs + pair_idx + 1L)  # 1-based (k0 in 0..k)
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

