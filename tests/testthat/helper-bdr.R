# Helper functions shared by the tests of the BDR package (version 1.0.0).
# testthat sources all files called helper-*.R before running the tests; the tests run inside the package
# namespace, so internal functions such as bdr_make_net() and bdr_sim_once() are available.
#
# The references below are written independently of the likelihood code of the package: they follow species, not
# lineages and states of the master equation.

bdr_test_pars2 <- function(nmax, cond = 0) c(nmax = nmax, cond = cond, verbose = 0, atol = 1e-13, rtol = 1e-10)

# a network (class bdrnet) from a raw graph: node ages, node types, edges from -> to
make_test_net <- function(ages, types, from, to, age) {
  nodes <- data.frame(id = seq_along(ages), age = ages, type = types,
                      label = ifelse(types == "tip", paste0("t", seq_along(ages)), ""), stringsAsFactors = FALSE)
  bdr_make_net(list(nodes = nodes, edges = data.frame(from = from, to = to)), age, extant_only = FALSE)
}

# the network of a single lineage from the stem age to the present (one extant species)
stem_net <- function(age) make_test_net(c(age, 0), c("root", "tip"), 1, 2, age)
# the crown with two tips
crown_net <- function(age) make_test_net(c(age, 0, 0), c("root", "tip", "tip"), c(1, 1), c(2, 3), age)
# crown: lineage A subdivides at age t into two tips, lineage B is one tip
tree3_net <- function(age, t) make_test_net(c(age, t, 0, 0, 0), c("root", "subdivision", "tip", "tip", "tip"),
                                            c(1, 1, 2, 2), c(2, 5, 3, 4), age)
# crown with one introgression between the two crown lineages at age t (two attachment nodes, two tips)
intro_net <- function(age, t) make_test_net(c(age, t, t, t, 0, 0), c("root", "attachment", "attachment", "introgression", "tip", "tip"),
                                            c(1, 1, 2, 3, 2, 3), c(2, 3, 5, 6, 4, 4), age)
# crown: the two crown lineages hybridize at age t; one tip (the hybrid)
hyb_net <- function(age, t) make_test_net(c(age, t, 0), c("root", "hybridization", "tip"), c(1, 1, 2), c(2, 2, 3), age)
# stem: subdivision at t1, the two lineages hybridize at t2 < t1 (sister species); one tip
sister_net <- function(age, t1, t2) make_test_net(c(age, t1, t2, 0), c("root", "subdivision", "hybridization", "tip"),
                                                  c(1, 2, 2, 3), c(2, 3, 3, 4), age)
# crown: A subdivides at t1, one child hybridizes at t2 with B; tips: the other child and the hybrid
hyb3_net <- function(age, t1, t2) make_test_net(c(age, t1, t2, 0, 0), c("root", "subdivision", "hybridization", "tip", "tip"),
                                                c(1, 1, 2, 2, 3), c(2, 3, 3, 4, 5), age)

# a crown network without reticulations for given branching times (decreasing, the first is the crown age); the
# topology is drawn at random.  Only the branching times matter for a likelihood without reticulations.
rand_tree_net <- function(brts, seed = 1) {
  set.seed(seed)
  age <- brts[1]; nn <- 3; types <- c("root", "tmp", "tmp"); ages <- c(age, 0, 0); from <- c(1, 1); to <- c(2, 3); act <- c(2, 3)
  for (tm in brts[-1]) {
    k <- sample(seq_along(act), 1); nd <- act[k]
    ages[nd] <- tm; types[nd] <- "subdivision"
    types[nn + 1:2] <- "tmp"; ages[nn + 1:2] <- 0
    from <- c(from, nd, nd); to <- c(to, nn + 1, nn + 2); act <- c(act[-k], nn + 1, nn + 2); nn <- nn + 2
  }
  types[act] <- "tip"
  make_test_net(ages, types, from, to, age)
}

# counts of the tips, hybridizations, introgressions and subdivisions of a network
net_counts <- function(net) {
  nn <- nrow(net$nodes); indeg <- tabulate(net$edges$to, nbins = nn); outdeg <- tabulate(net$edges$from, nbins = nn)
  c(tips = sum(outdeg == 0 & indeg == 1), hyb = sum(indeg == 2 & outdeg == 1), intro = sum(indeg == 2 & outdeg == 0),
    subd = sum(indeg == 1 & outdeg == 2 & net$nodes$type != "attachment"))
}

# ---------------------------------------------------------------------------
# Reference 1: the chain of the numbers (n0, n1) of 0- and 1-species, truncated at M species.  Every transition of
# the model, at the species level.  Returns the states and their probabilities at time T.
# ---------------------------------------------------------------------------
chain_species <- function(pars, T, start = c(1, 0), M = 14, dd_type = "population") {
  pr <- bdr_pars11(pars)
  st <- do.call(rbind, lapply(0:M, function(a) cbind(a, 0:(M - a)))); colnames(st) <- c("n0", "n1")
  key <- function(a, b) a * (M + 1) + b
  idx <- integer((M + 1)^2); idx[key(st[, 1], st[, 2]) + 1] <- seq_len(nrow(st))
  A <- matrix(0, nrow(st), nrow(st))
  for (k in seq_len(nrow(st))) {
    n0 <- st[k, 1]; n1 <- st[k, 2]
    r <- bdr_rates_vec(pr, if (dd_type == "species") n0 + n1 else n0 + 2 * n1, dd_type)   # N: species or subpopulations
    mv <- function(rate, d0, d1) {
      a <- n0 + d0; b <- n1 + d1; A[k, k] <<- A[k, k] - rate
      if (rate > 0 && a >= 0 && b >= 0 && a + b <= M) A[idx[key(a, b) + 1], k] <<- A[idx[key(a, b) + 1], k] + rate
    }
    mv(n0 * r$ls, -1, 1); mv(n1 * r$mus, 1, -1); mv(n1 * r$lam, 2, -1); mv(n0 * r$mu, -1, 0); mv(n1 * r$mu, 0, -1)
    mv(r$eh00 * n0 * (n0 - 1) / 2, -1, 0); mv(r$eh01 * n0 * n1, 1, -1); mv(r$eh11 * n1 * (n1 - 1) / 2, 3, -2)
  }
  p0 <- numeric(nrow(st)); p0[idx[key(start[1], start[2]) + 1]] <- 1
  list(st = st, p = as.numeric(Matrix::expm(Matrix::Matrix(A * T)) %*% p0))
}

# ---------------------------------------------------------------------------
# Reference 2: the chain with ancestry, for a crown without reticulations: state (a0, a1, b0, b1), the numbers of
# 0- and 1-species that descend from crown lineage A and from crown lineage B.
# ---------------------------------------------------------------------------
chain_crown <- function(pars, T, M = 8, dd_type = "population") {
  pr <- bdr_pars11(pars)
  st <- as.matrix(expand.grid(a0 = 0:M, a1 = 0:M, b0 = 0:M, b1 = 0:M)); st <- st[rowSums(st) <= M, ]
  key <- function(s) s[, 1] + (M + 1) * s[, 2] + (M + 1)^2 * s[, 3] + (M + 1)^3 * s[, 4]
  idx <- integer((M + 1)^4); idx[key(st) + 1] <- seq_len(nrow(st))
  A <- matrix(0, nrow(st), nrow(st))
  for (k in seq_len(nrow(st))) {
    s <- st[k, ]
    r <- bdr_rates_vec(pr, if (dd_type == "species") sum(s) else s[1] + s[3] + 2 * (s[2] + s[4]), dd_type)
    mv <- function(rate, d) {
      A[k, k] <<- A[k, k] - rate; t <- s + d
      if (rate > 0 && all(t >= 0) && sum(t) <= M) { j <- idx[key(matrix(t, 1)) + 1]; A[j, k] <<- A[j, k] + rate }
    }
    for (side in 0:1) {
      o <- 2 * side; n0 <- s[1 + o]; n1 <- s[2 + o]
      d <- function(x0, x1) { v <- c(0, 0, 0, 0); v[1 + o] <- x0; v[2 + o] <- x1; v }
      mv(n0 * r$ls, d(-1, 1)); mv(n1 * r$mus, d(1, -1)); mv(n1 * r$lam, d(2, -1)); mv(n0 * r$mu, d(-1, 0)); mv(n1 * r$mu, d(0, -1))
    }
  }
  p0 <- numeric(nrow(st)); p0[idx[key(matrix(c(1, 0, 1, 0), 1)) + 1]] <- 1
  list(st = st, p = as.numeric(Matrix::expm(Matrix::Matrix(A * T)) %*% p0))
}

# ---------------------------------------------------------------------------
# Reference 3: the standard DDD Q-equations (cond = 0, btorph = 1) for the linear diversity-dependent speciation rate
# la max(0, 1 - N/K) and constant extinction mu; brts = crown age followed by the branching times.
# ---------------------------------------------------------------------------
ref_dd_loglik <- function(la, mu, K, brts, nmax, missnumspec = 0) {
  brts <- sort(brts, decreasing = TRUE)
  tt <- c(-brts, 0); S <- length(tt)
  lam <- function(N) pmax(0, la * (1 - N / K))
  rhs <- function(t, x, k) {
    n <- 0:nmax; lx <- length(x); xx <- c(0, x, 0)
    list(lam(n - 1 + k) * (n + 2 * k - 1) * xx[1:lx] + mu * (n + 1) * xx[3:(lx + 2)] - (lam(n + k) + mu) * (n + k) * x)
  }
  x <- c(1, rep(0, nmax)); ll <- 0
  for (k in 2:S) {
    x <- deSolve::ode(x, c(tt[k - 1], tt[k]), rhs, k, method = "lsoda", rtol = 1e-10, atol = 1e-14)[2, -1]
    if (k < S) x <- lam(0:nmax + k) * x
    s <- sum(x); ll <- ll + log(s); x <- x / s
  }
  # the probability of exactly `missnumspec` missing species at the present is x[missnumspec + 1] (x is normalized)
  ntips <- length(brts) + 1; mm <- missnumspec
  unname(ll + log(x[mm + 1]) - lgamma(ntips + mm + 1) + lgamma(ntips + 1) + lgamma(mm + 1))
}

# Gauss-Legendre nodes and weights on [-1, 1]
gauss_legendre <- function(n) {
  i <- seq_len(n - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(x = e$values[o], w = 2 * e$vectors[1, o]^2)
}
# integral of f(t) over 0 < t < T
integrate_1 <- function(f, T, n = 16) {
  G <- gauss_legendre(n); t <- (G$x + 1) / 2 * T
  sum(G$w * T / 2 * vapply(t, f, 1))
}
# integral of f(t1, t2) over 0 < t2 < t1 < T
integrate_2 <- function(f, T, n = 16) {
  G <- gauss_legendre(n); tot <- 0
  for (a in seq_along(G$x)) {
    t1 <- (G$x[a] + 1) / 2 * T
    for (b in seq_along(G$x)) {
      t2 <- (G$x[b] + 1) / 2 * t1
      tot <- tot + G$w[a] * T / 2 * G$w[b] * t1 / 2 * f(t1, t2)
    }
  }
  tot
}

# simulate unconditioned histories and return the extant-species network (NULL if a crown lineage has no extant descendants)
sim_extant_net <- function(pars, age, soc, dd_type = "population") {
  g <- bdr_sim_once(pars, age, soc, dd_type)
  if (is.null(g)) return(NULL)
  net <- bdr_make_net(g, age, extant_only = TRUE)
  if (sum(net$edges$from == net$root) < soc) return(NULL)
  net
}

# the classes ("tips,hyb,intro,subd") of the networks of unconditioned simulations ("ext": a crown lineage has no extant descendants)
class_keys <- function(pars, age, soc, nsim, seed, dd_type = "population") {
  set.seed(seed)
  vapply(seq_len(nsim), function(i) {
    net <- sim_extant_net(pars, age, soc, dd_type)
    if (is.null(net)) "ext" else paste(net_counts(net), collapse = ",")
  }, "")
}

# parameter sets used in several tests (lambda, lambda_s0, mu, mu_s, eta_h, eta_i, K [, eta_h_01, eta_h_00, eta_i_01, eta_i_00])
pars_eq  <- c(1.2, 1.5, 0.3, 0.4, 0.3, 0.4, 8)
pars_neq <- c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8, 0.5, 0.7, 0.6, 0.2)
