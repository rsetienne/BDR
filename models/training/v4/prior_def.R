# The prior of the BDR_NN training, VERSION 4 (with missing species): ONE place, read by sim_task.R, merge_stream.R and validate_prod.R.  Change it here only (and then simulate
# and train again).  The prior of the 7 parameters and the window are those of version 3; the sampling (at the end) is new.
#
# Every one of the 7 parameters (all rates per crown age) has a LOGNORMAL prior, independent of the others, with support from 0 to infinity.
# [L, U] (the bounds of the earlier log-uniform prior) is the central 95% interval:
#       meanlog = ln(sqrt(U * L)),       sdlog = ln(U / L) / 3.92          (3.92 = 2 x 1.96)
# so 2.5% of the draws of a parameter lie below L and 2.5% above U.   Example, mu: L = 0.01, U = 10, meanlog = -1.151, sdlog = 1.762.
# eta_tilde = eta * K (the package value is eta = eta_tilde / K); see the design document, Section 4.
prior_par <- c("rate1", "rate2", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
prior_L   <- c(0.1,   1,    0.01, 0.01, 0.001, 0.001, 10)       # rate1 = completion rate, rate2 = subdivision rate
prior_U   <- c(100,   1000, 10,   100,  10,    10,    1000)
prior_meanlog <- log(sqrt(prior_U * prior_L)); prior_sdlog <- log(prior_U / prior_L) / 3.92
names(prior_L) <- names(prior_U) <- names(prior_meanlog) <- names(prior_sdlog) <- prior_par

# The window of the data that the network is trained for (a statement about the data, not about the parameters):
MIN_TIPS    <- 8L          # networks with fewer tips are thrown away
MAX_TIPS    <- 1000L       # networks with more tips are thrown away (the lognormal prior of K has no upper limit, so such networks occur)
MAX_SPECIES <- 2000        # a simulation is stopped as soon as more than this many species are alive (twice the window): such a network is far above 1,000 tips

# Version 4: MISSING SPECIES.  The sampling fraction f of a training network (the probability that an extant species is in the network) is 1 with probability
# P_COMPLETE, and otherwise uniform between F_MIN and 1.  Every extant species is in the sample with probability f, independently of the others.
# Measured in the pilot (species model, 280,000 accepted networks): 28.8% of the accepted networks were simulated with f = 1, 33.0% have no missing species at all,
# and the share of the extant species that is in the network is below 0.36 for 10% of them and below 0.21 for 1%.
P_COMPLETE  <- 0.25
F_MIN       <- 0.2
