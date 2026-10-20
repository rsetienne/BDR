# Helper functions shared by the tests of the BDR package.
# (testthat sources all files called helper-*.R before running the tests;
# the tests run inside the package namespace, so internal functions such as
# bdr_make_net() and bdr_sim_once() are available.)

bdr_test_pars2 <- function(nmax) c(nmax = nmax, cond = 0, verbose = 0)

# ---------------------------------------------------------------------------
# Reference: standard DDD Q-equations (dd_loglik2 with cond = 0, btorph = 1)
# for linear diversity-dependent speciation lambda(N) = max(0, la (1 - N/K))
# and constant extinction mu.  brts = crown age followed by the branching times.
# ---------------------------------------------------------------------------
ref_dd_loglik <- function(la, mu, K, brts, nmax) {
  brts <- sort(brts, decreasing = TRUE)
  tt <- c(-brts, 0); S <- length(tt)
  lam <- function(N) pmax(0, la * (1 - N / K))
  rhs <- function(t, x, k) {
    n <- 0:nmax; lx <- length(x); xx <- c(0, x, 0)
    list(lam(n - 1 + k) * (n + 2 * k - 1) * xx[1:lx] +
           mu * (n + 1) * xx[3:(lx + 2)] - (lam(n + k) + mu) * (n + k) * x)
  }
  x <- c(1, rep(0, nmax)); ll <- 0
  for (k in 2:S) {
    x <- deSolve::ode(x, c(tt[k - 1], tt[k]), rhs, k, method = "lsoda",
                      rtol = 1e-10, atol = 1e-14)[2, -1]
    if (k < S) x <- lam(0:nmax + k) * x
    s <- sum(x); ll <- ll + log(s); x <- x / s
  }
  unname(ll + log(x[1]))
}

# ---------------------------------------------------------------------------
# Network builders (class bdrnet) from a raw graph
# ---------------------------------------------------------------------------
make_test_net <- function(ages, types, edges, age, labels = NULL) {
  if (is.null(labels)) labels <- ifelse(types == "tip", paste0("t", seq_along(ages)), "")
  nodes <- data.frame(id = seq_along(ages), age = ages, type = types,
                      label = labels, stringsAsFactors = FALSE)
  bdr_make_net(list(nodes = nodes, edges = data.frame(from = edges[, 1], to = edges[, 2])),
               age, extant_only = FALSE)
}

# crown with two tips and nothing else
star_net <- function(age) {
  make_test_net(c(age, 0, 0), c("root", "tip", "tip"), rbind(c(1, 2), c(1, 3)), age)
}
# both crown lineages enter one hybridization node (two parallel branches), one tip (the hybrid)
parallel_net <- function(age, t) {
  make_test_net(c(age, t, 0), c("root", "hybridization", "tip"),
                rbind(c(1, 2), c(1, 2), c(2, 3)), age)
}
# both crown lineages subdivide (ages t1 on the first, t2 on the second lineage) and the
# subpopulations introgress (age tr): a node with two parents and no child
intro_pair_net <- function(age, t1, t2, tr) {
  make_test_net(c(age, t1, t2, tr, 0, 0), c("root", "subdivision", "subdivision", "introgression", "tip", "tip"),
                rbind(c(1, 2), c(1, 3), c(2, 5), c(2, 4), c(3, 6), c(3, 4)), age)
}

# dense matrix exponential of G * t
expm_dense <- function(G, t) as.matrix(Matrix::expm(Matrix::Matrix(G * t)))

# ---------------------------------------------------------------------------
# Classification of simulated (unconditioned) outcomes into network classes
# ---------------------------------------------------------------------------
net_degrees <- function(net) {
  nn <- nrow(net$nodes)
  indeg <- tabulate(net$edges$to, nbins = nn); outdeg <- tabulate(net$edges$from, nbins = nn)
  list(n = nn, indeg = indeg, outdeg = outdeg, tip = outdeg == 0 & indeg == 1,
       hybrid = indeg >= 2 & outdeg >= 1, intro = indeg >= 2 & outdeg == 0)
}
is_star <- function(net) {
  d <- net_degrees(net)
  d$n == 3 && d$outdeg[net$root] == 2 && sum(d$tip) == 2
}
is_parallel <- function(net) {
  d <- net_degrees(net)
  d$n == 3 && d$outdeg[net$root] == 2 && sum(d$tip) == 1 && sum(d$hybrid) == 1
}
# root, two branching nodes each with a tip and a branch into the same introgression node
is_intro_pair <- function(net) {
  d <- net_degrees(net); ed <- net$edges
  if (d$n != 6 || sum(d$tip) != 2 || sum(d$intro) != 1 || d$outdeg[net$root] != 2) return(FALSE)
  r <- which(d$intro); v <- setdiff(which(d$outdeg == 2), net$root)
  if (length(v) != 2) return(FALSE)
  par_r <- ed$from[ed$to == r]
  setequal(par_r, v) && all(vapply(v, function(u) sum(d$tip[ed$to[ed$from == u]]) == 1, NA))
}

# frequency (and standard error) of a network class among UNCONDITIONED simulations
class_freq_sim <- function(classifier, pars, age, nsim, seed) {
  set.seed(seed)
  hit <- 0
  for (i in seq_len(nsim)) {
    g <- bdr_sim_once(pars, age, 2)
    if (is.null(g)) next
    if (classifier(bdr_make_net(g, age, extant_only = TRUE))) hit <- hit + 1
  }
  p <- hit / nsim
  list(p = p, se = sqrt(p * (1 - p) / nsim))
}

# ---------------------------------------------------------------------------
# Reference for the conditioning: DDD (dd_loglik, cond = 1 and 2) when there are no reticulations.
# Returns probsc[n + 1] = Q^soc_n(T) / ((n + 2)(n + 3)/6) (crown) or Q^1_n(T) / (n + 1) (stem), n = 0, 1, ...
# The probability of non-extinction is sum(probsc); the probability of survival and M species is probsc[M - soc + 1].
# ---------------------------------------------------------------------------
ref_dd_probsc <- function(la, mu, K, age, nmax, soc = 2) {
  lam <- function(N) pmax(0, la * (1 - N / K))
  rhs <- function(t, x, k) {
    n <- 0:nmax; lx <- length(x); xx <- c(0, x, 0)
    list(lam(n - 1 + k) * (n + 2 * k - 1) * xx[1:lx] + mu * (n + 1) * xx[3:(lx + 2)] - (lam(n + k) + mu) * (n + k) * x)
  }
  x <- deSolve::ode(c(1, rep(0, nmax)), c(0, age), rhs, soc, rtol = 1e-10, atol = 1e-14)[2, -1]
  aux <- if (soc == 2) (2:(nmax + 2)) * (3:(nmax + 3)) / 6 else 1:(nmax + 1)
  unname(x / aux)
}

# survival and number of extant species among UNCONDITIONED simulations
surv_sim <- function(pars, age, soc, nsim, seed) {
  set.seed(seed)
  surv <- 0; cnt <- integer(0)
  for (i in seq_len(nsim)) {
    g <- bdr_sim_once(pars, age, soc)
    if (is.null(g)) next
    net <- bdr_make_net(g, age, extant_only = TRUE)
    if (sum(net$edges$from == net$root) == soc) { surv <- surv + 1; cnt <- c(cnt, sum(net$nodes$type == "tip")) }
  }
  list(p = surv / nsim, cnt = cnt, nsim = nsim)
}
