# bdr_nn.R
#
# BDR_NN: neural posterior estimation of the parameters of the diversity-dependent birth-death-reticulation model from one network
# (design document BDR_NN_design.md).  Everything that a USER needs is written in base R: the trained network is read from a model file
# (an .rds made by BDR_nn_build_model() from the files that the Python training script writes) and evaluated with matrix algebra.
#
# The network (Python training, BDR_nn_forward() here): input = 69 standardized summary numbers (BDR_nn_features());
#   4 layers of 256 units, SiLU activation; output = a mixture of M = 8 multivariate normal distributions on the 7 transformed parameters:
#   for every component a weight (log-softmax of M numbers), a mean (D), the diagonal (D, softplus + 1e-3) and the strict lower triangle
#   (D(D-1)/2, row by row) of the Cholesky factor L of the PRECISION matrix P = L L^T.  An ensemble of members is an equal mixture.
#
# The scale of the parameters (7 numbers, all per crown age): theta = (rate1, rate2, mu, mu_s, eta_tilde_h, eta_tilde_i, K) with
#   rate1 = completion rate (lambda_0 in the species model, lambda in the population model),
#   rate2 = subdivision rate (lambda_s in the species model, lambda_s0 in the population model),
#   eta_tilde = eta * K.  The prior is log-uniform on the ranges below; K lies between max(10, S - 1) and 1000 (S = number of tips: the
#   number of species or subpopulations can exceed K by less than one, because it is an integer).  Each log10(theta) is put as a fraction
#   u of its range and z = log(u / (1 - u)).
#   Since 1.0.6 a model can instead have a LOGNORMAL prior (model$prior, see BDR_nn_lognormal_prior()): every parameter has support from 0 to infinity,
#   [L, U] is its central 95% interval (meanlog = log(sqrt(L U)), sdlog = log(U / L) / 3.92) and z = log(theta).  Models without a 'prior' field are the
#   old ones (log-uniform ranges and the logit transform) and work as before.
#   Since 1.0.18 a model can have a 70th input: log(all extant species / species in the network) = log((S + missnumspec) / S). Such a model was trained on networks
#   from which every extant species was left out at random with a probability that differed between the training networks (BDR_sim_tes(..., sampling_fraction)),
#   and it works for complete networks too (the 70th input is then 0). A model with 69 inputs (version 3 and older) was trained on complete networks only:
#   BDR_NN() refuses missnumspec > 0 with such a model, because its estimate of K would be too low by about the sampling fraction.

BDR_nn_dd_names <- list(species    = c("lambda_0", "lambda_s", "mu", "mu_s", "eta_h", "eta_i", "K"),
                        population = c("lambda", "lambda_s0", "mu", "mu_s", "eta_h", "eta_i", "K"))
BDR_nn_par_names <- c("rate1", "rate2", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
BDR_nn_prior_lo <- c(-1, 0, -2, -2, -3, -3, 1)          # log10 of the lower edges (the last one is replaced by log10(max(10, S - 1)))
BDR_nn_prior_hi <- c(2, 3, 1, 2, 1, 1, 3)
BDR_nn_min_tips <- 8L; BDR_nn_max_tips <- 1000L
# the 70th input of a model trained with missing species (since 1.0.18), and the number of inputs of a model
BDR_nn_missing_name <- "log_missing_ratio"
BDR_nn_missing_input <- function(S, missnumspec) log((S + missnumspec) / S)
BDR_nn_n_inputs <- function(model) length(model$x_mean)
BDR_nn_input_names <- function(n) if (n == 70L) c(BDR_nn_feature_names(), BDR_nn_missing_name) else BDR_nn_feature_names()
# Since 1.0.9, for a model with a lognormal prior: a posterior draw is kept only if every ln(parameter) is within BDR_nn_prior_box_sd prior standard deviations of the
# centre of the prior (the prior density there is e^-32 = 1e-14 of its maximum: the true posterior has no mass outside), and ln(parameter) is never beyond +-BDR_nn_z_limit
# (exp() overflows at 709.8 and underflows at -745).  The share of the draws of the network that fell outside is reported (share_outside); BDR_NN() warns above
# BDR_nn_outside_warn.
BDR_nn_prior_box_sd <- 8; BDR_nn_z_limit <- 700; BDR_nn_outside_warn <- 0.01
# A draw with ln(K) less than BDR_nn_K_mirror_width below ln(S - 1) is mirrored in that edge (see BDR_nn_draw_z); a draw further below is discarded.
BDR_nn_K_mirror_width <- 1

# edges (log10) of the prior ranges for networks with S tips: 7 x length(S) matrix (lower, upper)
BDR_nn_edges <- function(S) {
  lo <- matrix(BDR_nn_prior_lo, 7, length(S)); lo[7, ] <- log10(pmax(10, S - 1))
  list(lo = lo, hi = matrix(BDR_nn_prior_hi, 7, length(S)))
}

# The lognormal prior of a model: [L, U] is the central 95% interval of every parameter (3.92 = 2 x 1.96)
BDR_nn_lognormal_prior <- function(L = c(0.1, 1, 0.01, 0.01, 0.001, 0.001, 10), U = c(100, 1000, 10, 100, 10, 10, 1000)) {
  stopifnot(length(L) == 7, length(U) == 7, all(L > 0), all(U > L))
  list(type = "lognormal", L = L, U = U, meanlog = log(sqrt(L * U)), sdlog = log(U / L) / 3.92)
}
BDR_nn_is_lognormal <- function(prior) !is.null(prior) && identical(prior$type, "lognormal")

# theta (n x 7, on the natural scale) -> z (n x 7) for networks with S tips (S has length n); prior = model$prior (NULL: the old log-uniform ranges and logit transform)
BDR_nn_to_z <- function(theta, S, prior = NULL) {
  theta <- matrix(theta, ncol = 7)
  if (BDR_nn_is_lognormal(prior)) { z <- log(theta); colnames(z) <- BDR_nn_par_names; return(z) }
  e <- BDR_nn_edges(rep_len(S, nrow(theta)))
  u <- (log10(theta) - t(e$lo)) / (t(e$hi) - t(e$lo)); u <- pmin(pmax(u, 1e-7), 1 - 1e-7)
  z <- log(u / (1 - u)); colnames(z) <- BDR_nn_par_names; z
}
# z (n x 7) -> theta (n x 7) for ONE network with S tips
BDR_nn_from_z <- function(z, S, prior = NULL) {
  z <- matrix(z, ncol = 7)
  if (BDR_nn_is_lognormal(prior)) { th <- exp(pmin(pmax(z, -BDR_nn_z_limit), BDR_nn_z_limit)); colnames(th) <- BDR_nn_par_names; return(th) }   # never Inf or 0
  e <- BDR_nn_edges(S); u <- stats::plogis(z)
  th <- 10^(matrix(e$lo[, 1], nrow(z), 7, byrow = TRUE) + u * matrix(e$hi[, 1] - e$lo[, 1], nrow(z), 7, byrow = TRUE))
  colnames(th) <- BDR_nn_par_names; th
}

# ---- reading the weights written by the Python training script ---------------------------------------------------------------
BDR_nn_read_member <- function(dir) {
  man <- utils::read.table(file.path(dir, "manifest.txt"), stringsAsFactors = FALSE, fill = TRUE)
  con <- file(file.path(dir, "weights.bin"), "rb"); on.exit(close(con))
  lay <- man[grepl("^(body|head)", man$V1), ]; L <- list()
  for (i in seq_len(nrow(lay))) {
    o <- lay$V2[i]; n <- lay$V3[i]
    W <- matrix(readBin(con, "numeric", o * n, size = 4), o, n, byrow = TRUE); b <- readBin(con, "numeric", o, size = 4)
    L[[i]] <- list(W = W, b = b)
  }
  list(layers = L, D = man$V2[man$V1 == "D"], M = man$V2[man$V1 == "M"])
}
BDR_nn_read_f32 <- function(file) { n <- file.size(file) / 4; readBin(file, "numeric", n, size = 4) }

# ---- the forward pass of a Gaussian-mixture (GM) member (X: n x 69 or 70 matrix of STANDARDIZED features) ------------------------
# Since 1.0.30 the GM functions have the suffix _GM; BDR_nn_forward(), BDR_nn_logp() and BDR_nn_sample_i() (R/bdr_nsf_dispatch.R) choose between GM and NSF.
BDR_nn_forward_GM <- function(m, X) {
  H <- X; nl <- length(m$layers)
  for (i in seq_len(nl - 1)) { H <- tcrossprod(H, m$layers[[i]]$W) + rep(m$layers[[i]]$b, each = nrow(H)); H <- H / (1 + exp(-H)) }   # SiLU
  O <- tcrossprod(H, m$layers[[nl]]$W) + rep(m$layers[[nl]]$b, each = nrow(H))
  D <- m$D; M <- m$M; n <- nrow(X)
  lw <- O[, 1:M, drop = FALSE]; mx <- apply(lw, 1, max); lw <- lw - (mx + log(rowSums(exp(lw - mx))))              # log-softmax
  # PyTorch reshape(n, M, k) is row-major (column = m * k + j); R arrays are column-major: build (n, k, M) and swap
  rs <- function(cols, k) aperm(array(O[, cols], c(n, k, M)), c(1, 3, 2))
  sp <- function(x) ifelse(x > 20, x, log1p(exp(x)))
  list(lw = lw, mu = rs(M + 1:(M * D), D), dg = sp(rs(M + M * D + 1:(M * D), D)) + 1e-3,
       off = rs(M + 2 * M * D + 1:(M * D * (D - 1) / 2), D * (D - 1) / 2))
}
BDR_nn_tri <- function(D) list(i = unlist(lapply(2:D, function(i) rep(i, i - 1))), j = unlist(lapply(2:D, function(i) seq_len(i - 1))))   # numpy tril_indices(D, -1)

# log density of the mixture of one member at (x, z): both standardized (n rows; since 1.0.30 also n = 1)
BDR_nn_logp_GM <- function(m, X, Z) {
  p <- BDR_nn_forward_GM(m, X); D <- m$D; M <- m$M; n <- nrow(X); tri <- BDR_nn_tri(D)
  lg <- matrix(0, n, M)
  for (k in seq_len(M)) {
    dgk <- matrix(p$dg[, k, ], n, D)                                             # matrix() keeps one row a row
    r <- Z - matrix(p$mu[, k, ], n, D); y <- r * dgk                             # (L^T r)_j = L_jj r_j + sum_{i > j} L_ij r_i
    for (q in seq_along(tri$i)) y[, tri$j[q]] <- y[, tri$j[q]] + p$off[, k, q] * r[, tri$i[q]]
    lg[, k] <- -0.5 * D * log(2 * pi) + rowSums(log(dgk)) - 0.5 * rowSums(y^2)
  }
  a <- p$lw + lg; mx <- apply(a, 1, max); mx + log(rowSums(exp(a - mx)))
}

# n draws (standardized z scale) from the equal mixture of GM members, for network i of the forward-pass results fw (a list, one per member)
BDR_nn_sample_i_GM <- function(fw, i, n, D = 7) {
  tri <- BDR_nn_tri(D); nm <- length(fw); Zs <- matrix(0, n, D); who <- sample.int(nm, n, replace = TRUE); pos <- 1L
  for (k in seq_len(nm)) {
    nk <- sum(who == k); if (nk == 0) next
    p <- fw[[k]]; comp <- sample.int(ncol(p$lw), nk, replace = TRUE, prob = exp(p$lw[i, ])); out <- matrix(0, nk, D)
    for (c in unique(comp)) {
      id <- which(comp == c); L <- diag(p$dg[i, c, ], D); L[cbind(tri$i, tri$j)] <- p$off[i, c, ]
      out[id, ] <- t(p$mu[i, c, ] + backsolve(t(L), matrix(stats::rnorm(D * length(id)), D)))                  # L^T y = eps
    }
    Zs[pos:(pos + nk - 1), ] <- out; pos <- pos + nk
  }
  Zs[sample.int(n), , drop = FALSE]
}

# ---- the model file ------------------------------------------------------------------------------------------------------------
#' Build the model file of BDR_NN from the output of the Python training script
#'
#' Not needed by users of \code{BDR_NN}. \code{dir} holds the standardization files and the member directories written by \code{train_mdn.py};
#' \code{ref} is the matrix (n x 69) of the (raw) features of the training networks, used for the warnings about networks outside the training range.
#' For a model trained with missing species (since 1.0.18) \code{ref} has 70 columns: the 69 numbers and \code{log((S + missnumspec) / S)}; the model file then also
#' stores the smallest sampling fraction and the largest number of extant species of the reference networks (element \code{sampling}).
#' @keywords internal
BDR_nn_build_model <- function(dir, dd_type, ref, info = list(), file = NULL, prior = NULL) {
  members <- list.files(dir, "^member[0-9]+$", full.names = TRUE); members <- members[order(as.integer(sub("member", "", basename(members))))]
  mem <- lapply(members, BDR_nn_read_member)
  ref <- as.matrix(ref); nin <- ncol(ref)
  if (!nin %in% c(69L, 70L)) stop("ref must have 69 columns (the summary numbers) or 70 (and the logarithm of all extant species / species in the network)")
  if (length(mem) && ncol(mem[[1]]$layers[[1]]$W) != nin) stop("the trained network has ", ncol(mem[[1]]$layers[[1]]$W), " inputs, but ref has ", nin, " columns")
  x_mean <- BDR_nn_read_f32(file.path(dir, "x_mean.bin")); x_sd <- BDR_nn_read_f32(file.path(dir, "x_sd.bin"))
  z_mean <- BDR_nn_read_f32(file.path(dir, "z_mean.bin")); z_sd <- BDR_nn_read_f32(file.path(dir, "z_sd.bin"))
  Xs <- sweep(sweep(ref, 2, x_mean), 2, x_sd, "/"); ev <- eigen(stats::cov(Xs), symmetric = TRUE)
  keep <- ev$values > 1e-8 * max(ev$values); V <- ev$vectors[, keep, drop = FALSE]; lam <- ev$values[keep]
  d2 <- rowSums((Xs %*% V)^2 %*% diag(1 / lam, length(lam)))
  model <- list(version = 1L, dd_type = dd_type, feature_names = BDR_nn_input_names(nin), x_mean = x_mean, x_sd = x_sd, z_mean = z_mean, z_sd = z_sd,
                members = mem, ref = list(min = apply(ref, 2, min), max = apply(ref, 2, max), V = V, lam = lam, thr = unname(stats::quantile(d2, 0.999)), n = nrow(ref)),
                info = utils::modifyList(list(created = as.character(Sys.time()), package_version = as.character(utils::packageVersion("BDR"))), info))
  if (!is.null(prior)) model$prior <- prior            # a lognormal prior (BDR_nn_lognormal_prior()); without it: the old log-uniform ranges
  if (nin == 70L) {                                     # trained with missing species: the range of the sampling in the reference networks (for the warnings of BDR_NN)
    iS <- match("logS", BDR_nn_feature_names()); tot <- round(exp(ref[, iS] + ref[, 70]))
    model$sampling <- list(min_fraction = min(exp(-ref[, 70])), max_species = max(tot), share_complete = mean(ref[, 70] == 0))
  }
  class(model) <- "bdr_nn_model"
  if (!is.null(file)) saveRDS(model, file, compress = "xz")
  model
}

# n draws of z (the transformed parameters, n x 7) for network i of the forward-pass results fw; S is the number of extant species of the clade: the number of tips of the network,
# plus the number of missing species for a model trained with missing species (since 1.0.18).  A model with a lognormal prior (z = ln(parameter)):
#   (1) draws that are not finite or that lie outside the box of +-BDR_nn_prior_box_sd prior standard deviations are discarded and replaced by new draws (the draws of the ensemble
#       restricted to the region that the prior can reach, which is all that the true posterior can occupy);
#   (2) K cannot be below S - 1: the number of species at the present, S, cannot exceed K by one or more (the rates of speciation and of hybridization are 0 when the number of species is
#       at least K, so the number of species is at most ceiling(K)); in the 100,000 check networks of the two models the true K was never below S - 1.  (The old prior had this limit as its
#       lower edge for K, max(10, S - 1).)  The ensemble puts some mass below S - 1 because a mixture of normal distributions cannot have the sharp edge; it smooths the edge, so mass
#       that belongs just above S - 1 lies just below it.  A draw that is less than BDR_nn_K_mirror_width (1 ln unit, a factor of 2.7) below S - 1 is therefore MIRRORED in the edge
#       (ln K becomes 2 ln(S - 1) - ln K, the method of images), which puts the mass back where it came from; a draw further below is discarded and replaced by a new draw like (1).
#       (Tested on 10,000 networks per model: discarding all draws below S - 1 and redrawing over-corrects the lower part of the posterior of K, for example the share of true values
#       below the 25% quantile was 0.280 instead of 0.250 for the species model; mirroring gives 0.269 and 0.250, and makes the 90% interval of K cover 0.905 instead of 0.913.)
# When all draws of the first round are acceptable and none is below the K edge, nothing changes (the random numbers used are the same as before 1.0.9).  The share of the first round that was outside the BOX
# (not counting the draws below the K edge) is the attribute "share_outside": a measure of a member that has gone wrong, which BDR_NN() warns about.  If, after max_rounds, the acceptance is so small that
# n draws could not be collected, the rest is filled by repeating accepted draws, or, if there is none, by moving draws onto the edge of the region (the share_outside is then close to 1,
# and BDR_NN() warns).  A model with the old (log-uniform) prior is not changed: its draws cannot overflow and K has its limit in the prior.
BDR_nn_draw_z <- function(model, fw, i, n, S = NA, max_rounds = 10L) {
  unstd <- function(zs) sweep(sweep(zs, 2, model$z_sd, "*"), 2, model$z_mean, "+")
  z <- unstd(BDR_nn_sample_i(fw, i, n, D = 7))
  if (!BDR_nn_is_lognormal(model$prior)) return(structure(z, share_outside = 0))
  pr <- model$prior; lo <- pr$meanlog - BDR_nn_prior_box_sd * pr$sdlog; hi <- pr$meanlog + BDR_nn_prior_box_sd * pr$sdlog
  lo_K <- if (length(S) == 1L && is.finite(S) && S > 1) log(S - 1) else -Inf
  # settle(): mark the draws outside the box, mirror the draws just below the K edge, and mark the draws that stay unacceptable (outside the box or far below the K edge)
  settle <- function(x) {
    x[!is.finite(x)] <- Inf; box <- rowSums(x >= rep(lo, each = nrow(x)) & x <= rep(hi, each = nrow(x))) == 7L
    near <- box & x[, 7] < lo_K & x[, 7] >= lo_K - BDR_nn_K_mirror_width; x[near, 7] <- 2 * lo_K - x[near, 7]
    list(x = x, box = box, ok = box & x[, 7] >= lo_K & x[, 7] <= hi[7])
  }
  cl <- settle(z); share_outside <- mean(!cl$box); keep <- cl$x[cl$ok, , drop = FALSE]; rounds <- 0L
  while (nrow(keep) < n && rounds < max_rounds) {
    rounds <- rounds + 1L; need <- n - nrow(keep)
    m <- min(ceiling(1.2 * need / max(mean(cl$ok), 0.01)), 100L * n)              # about the number of draws that gives `need` accepted ones
    sx <- settle(unstd(BDR_nn_sample_i(fw, i, m, D = 7))); keep <- rbind(keep, sx$x[sx$ok, , drop = FALSE])
  }
  if (nrow(keep) < n) {
    fill <- n - nrow(keep)
    if (nrow(keep) > 0L) keep <- rbind(keep, keep[sample.int(nrow(keep), fill, replace = TRUE), , drop = FALSE])
    else { x <- z[sample.int(n, fill, replace = TRUE), , drop = FALSE]; x[is.nan(x)] <- NA; x <- pmin(pmax(x, rep(lo, each = fill)), rep(hi, each = fill))
           x[is.na(x)] <- rep(pr$meanlog, each = fill)[is.na(x)]; x[, 7] <- pmax(x[, 7], lo_K); keep <- x }
  }
  structure(keep[seq_len(n), , drop = FALSE], share_outside = share_outside)
}

# posterior draws for networks given their raw inputs F (n x 69, or n x 70 for a model trained with missing species: the 69 numbers and log((S + missnumspec) / S)) and
# their numbers of extant species S (tips plus missing species; it sets the lower edge of K): a list with one (n_draws x 7) matrix per network, natural scale per crown age;
# the attribute "share_outside" of each matrix is the share of the first n_draws draws that were outside the region that the prior can reach (see BDR_nn_draw_z)
BDR_nn_posterior <- function(model, F, S, n_draws = 1000) {
  nin <- BDR_nn_n_inputs(model); if (length(F) %% nin != 0L) stop("the model has ", nin, " inputs; F must have ", nin, " columns")
  F <- matrix(F, ncol = nin); Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/")
  fw <- lapply(model$members, function(m) BDR_nn_forward(m, Xs))
  lapply(seq_len(nrow(F)), function(i) {
    z <- BDR_nn_draw_z(model, fw, i, n_draws, S = S[i]); th <- BDR_nn_from_z(z, S[i], model$prior); attr(th, "share_outside") <- attr(z, "share_outside"); th
  })
}

# ---- the range check of BDR_NN: is a summary number outside the range of the training networks? ------------------------------------
# The limits are stored in the model file (ref$min, ref$max).  They were read from single-precision training files, so a limit that is the logarithm of a
# whole number is rounded in the 8th digit: the smallest number of tips, log(8), is stored as 2.07944154739, which is 5.7e-9 ABOVE log(8) = 2.07944154168.
# Before 1.0.7 the rule had a tolerance of 1e-9 and flagged every network with exactly 8 tips as "outside the range" (a false warning; the posterior was not affected).
# 23 of the 69 numbers are the logarithm of a COUNT: logS = log(tips), ltt1 ... ltt20 = log(lineages), n_h = log(1 + hybridizations), n_i = log(1 + introgressions).
# For these the count is recovered by rounding exp(x) (expm1(x) for n_h and n_i) and compared as a whole number with the whole-number limits recovered from the
# model file in the same way: no tolerance, no rounding problem.  The recovery is exact while the single-precision error of the stored limit, count * 2^-24 * |x|,
# is below 0.25 (counts up to several hundred thousand; the limits of the models trained so far are 1,000 to 240,000); a number with a larger limit is compared like
# the others.  The other 46 numbers (times, branch lengths, fractions, yes/no flags) are real numbers: compared with the stored limits and an absolute tolerance
# of 1e-9, as before.  F: n x 69 matrix (or one network as a vector); the result is a logical n x 69 matrix, TRUE where a number is outside the range.
# For a model trained with missing species the matrices have 70 columns; the 70th, log((S + missnumspec) / S), is compared as a real number.
BDR_nn_count_features <- function() list(log = c("logS", paste0("ltt", 1:20)), log1p = c("n_h", "n_i"))
BDR_nn_outside_range <- function(F, ref, tol = 1e-9) {
  F <- matrix(F, ncol = length(ref$min)); out <- sweep(F, 2, ref$min - tol, "<") | sweep(F, 2, ref$max + tol, ">")
  nm <- BDR_nn_feature_names(); cf <- BDR_nn_count_features()
  for (type in names(cf)) {
    j <- match(cf[[type]], nm); inv <- if (type == "log") exp else expm1
    lo <- inv(ref$min[j]); hi <- inv(ref$max[j])
    ok <- hi * 2^-24 * abs(ref$max[j]) < 0.25                 # the stored limits can be rounded to whole numbers
    j <- j[ok]; if (!length(j)) next
    cnt <- round(inv(F[, j, drop = FALSE]))
    out[, j] <- sweep(cnt, 2, round(lo[ok]), "<") | sweep(cnt, 2, round(hi[ok]), ">")
  }
  out
}

#' Neural posterior estimation of the parameters of the birth-death-reticulation model
#'
#' Estimates the parameters of the diversity-dependent birth-death-reticulation model from one phylogenetic network with a trained neural
#' network (neural posterior estimation, see the design document of BDR_NN). The answer is a posterior distribution, not one number per parameter.
#' It is computed in a fraction of a second whatever the size of the network, by base R code that reads the trained weights from a model file.
#'
#' @param net A network of class \code{bdrnet} (for instance \code{BDR_sim(...)$tes}), a character string or file with an Extended Newick network,
#'   or an \code{ape} tree of class \code{phylo}. The network must have a crown (two lineages at the root) and 8 to 1000 tips. All extant species of the clade must be in it,
#'   unless you give the number of missing species with \code{missnumspec}.
#' @param dd_type \code{"species"} or \code{"population"}: the model, as in \code{\link{BDR_loglik}}. A separately trained network exists for each.
#' @param crown_age Crown age in your own time unit. Default: the age of the network. The rates are returned per crown age and per unit of your time
#'   (the first divided by \code{crown_age}); K is not changed.
#' @param model The trained model: a file (.rds), a model object, or an ID: \code{"NSF_species"}, \code{"NSF_population"}, \code{"GM_species"}, or \code{"GM_population"}.
#'   Default (since BDR 1.0.31): the newest neural spline flow (NSF) model of \code{dd_type} in the model folder; if no NSF model was downloaded, the newest
#'   Gaussian mixture (GM) model, with a note once per session. Download the default model once with \code{BDR_nn_download_model("NSF_species")} (or
#'   \code{"NSF_population"}); pass \code{model = "GM_species"} (or \code{"GM_population"}) to use GM. Models downloaded with
#'   \code{BDR_nn_download_model()} are found in the folder of the option \code{BDR.model_dir} or in R's user data folder. The trained models are not part of
#'   the installed package.
#' @param n_draws Number of posterior draws.
#' @param level Credible level of the intervals (default 0.95).
#' @param seed Optional seed of the random number generator.
#' @param check Give warnings if the network or the posterior is outside what the training covers (summary numbers that are logarithms of counts are compared
#'   with the training range as whole numbers); stop if the number of tips is outside 8 to 1000.
#' @param missnumspec The number of extant species of the clade that are not in the network (one whole number, 0 or more), as in \code{\link{BDR_loglik}}.
#'   Default 0: the network has all extant species. A value above 0 needs a model that was trained with missing species (a model file with 70 inputs, made
#'   since BDR 1.0.18; all models that BDR 1.1.1 downloads); a model with 69 inputs (such as the GM models of version 3, which are no longer distributed)
#'   was trained on complete networks only, and \code{BDR_NN} stops with an error if you give it
#'   \code{missnumspec > 0} (see Details).
#' @return An object of class \code{bdr_nn}: a list with \code{summary} (median, mean and credible interval of every parameter, per crown age and per unit of time),
#'   \code{draws} (posterior draws per crown age), \code{features} (the 69 numbers), \code{warnings}, \code{share_outside} (see Details), and information on the input:
#'   \code{tips}, \code{missnumspec}, \code{n_extant} (tips plus missing species) and \code{sampling_fraction} (tips / \code{n_extant}); and on the model:
#'   \code{model_family} (\code{"GM"} or \code{"NSF"}), \code{n_members} (the number of networks in its ensemble) and \code{model_info}.
#' @details The parameters: for \code{dd_type = "species"} lambda_0 (completion of speciation, multiplied by f(N)), lambda_s (subdivision), mu, mu_s, eta_h, eta_i, K;
#'   for \code{"population"} lambda (completion), lambda_s0 (subdivision, multiplied by f(N)), mu, mu_s, eta_h, eta_i, K; see \code{\link{BDR_loglik}}.
#'   All rates are per crown age. The summary numbers of the network are computed by \code{\link{BDR_nn_features}}. The prior depends on the model file. Models trained with BDR 1.0.5 (the old ones) have a log-uniform prior on K in [10, 1000], the completion rate in [0.1, 100] and the
#'   subdivision rate in [1, 1000] (per crown age), mu in [0.01, 10], mu_s in [0.01, 100], and eta * K in [0.001, 10] for both reticulation rates. Models trained with a
#'   lognormal prior have the same bounds as the central 95\% interval of a lognormal distribution (meanlog = log(sqrt(L U)), sdlog = log(U / L) / 3.92), so every parameter
#'   can take any positive value. The posterior is relative to the prior of the model file; it is in the \code{prior} element of the result.
#'
#'   For a model with a lognormal prior the posterior draws are restricted to the region that the prior can reach: a draw is discarded (and replaced by a new one) if the
#'   logarithm of one of its parameters is more than 8 prior standard deviations from the centre of the prior, or is not finite. The prior density there is about 1e-14 of its
#'   maximum, so the true posterior has no mass in the discarded region, but the neural network can put mass there, mostly for a network that is far from the training networks
#'   (one member of the ensemble then sometimes gives a very wide component, whose draws cannot even be written as a number). K cannot be below the number of tips minus 1
#'   (the number of species cannot exceed K by one or more, and in 100,000 check networks the true K was never below it), but a mixture of normal distributions has no sharp edge: it smooths the edge, so that
#'   some mass that belongs just above tips - 1 lies just below it. A draw of K that is less than a factor of 2.7 (1 natural-log unit) below tips - 1 is therefore mirrored in that edge (log K becomes 2 log(tips - 1)
#'   minus log K), which puts the mass back where it came from; a draw further below is discarded and replaced by a new one. \code{share_outside} is the share of the first
#'   \code{n_draws} draws that was outside the region that the prior can reach (draws below K = tips - 1 are not counted: they are common and harmless); a warning is given when it is above 1\%. The draws, the medians and the intervals are finite numbers.
#'
#'   \strong{Missing species.} If some extant species of the clade are not in the network, give their number with \code{missnumspec}. The method assumes that the
#'   species in the network are a random sample of the extant species (every extant species had the same chance to be in it), as the likelihood with
#'   \code{missnumspec} does; it does not fit a sample chosen by taxonomy (for example one species per genus). A model trained with missing species has a 70th
#'   input, \code{log((tips + missnumspec) / tips)}, and was trained on networks with sampling fractions from 1 down to a lower limit (0.2 for the models made with
#'   the training scripts of version 4); \code{BDR_NN} warns when the sampling fraction of your network is below the smallest fraction of the training networks, or when
#'   the clade has more extant species than any training network. K cannot be below the number of extant species minus 1, so the lower edge of K
#'   (described above) is \code{tips + missnumspec - 1}. A model trained on complete networks only (69 inputs, such as GM version 3) ignores missing species: tested on simulated networks,
#'   it underestimates K by about the sampling fraction (with 90\% of the species in the network its 90\% interval contained the true K in 64\% of the networks, with 50\% in
#'   47\%), and the completion rate, mu and the introgression rate are underestimated too. For that reason \code{BDR_NN} stops if you give such a model \code{missnumspec > 0}.
#'
#'   The trained models (about 5 MB each) are not part of the package. Download the model once with \code{\link{BDR_nn_download_model}}; \code{BDR_NN} never downloads by itself.
#' @seealso \code{\link{BDR_nn_download_model}}, \code{\link{BDR_nn_features}}
#' @aliases print.bdr_nn summary.bdr_nn
#' @export BDR_NN
BDR_NN <- function(net, dd_type = c("species", "population"), crown_age = NULL, model = NULL, n_draws = 10000, level = 0.95, seed = NULL, check = TRUE, missnumspec = 0) {
  dd_type <- match.arg(dd_type)
  if (!is.numeric(missnumspec) || length(missnumspec) != 1L || !is.finite(missnumspec) || missnumspec < 0 || missnumspec != round(missnumspec))
    stop("missnumspec must be one whole number of 0 or more: the number of extant species of the clade that are not in the network", call. = FALSE)
  model <- BDR_nn_load_model(model, dd_type); nin <- BDR_nn_n_inputs(model)
  if (missnumspec > 0 && nin != 70L)
    stop("this model was trained on complete networks only (all extant species in the network) and cannot be used with missnumspec > 0: its estimate of K would be ",
         "too low by about the sampling fraction. Use a model that was trained with missing species (a model file with 70 inputs, made with BDR 1.0.18 or later; ",
         "see ?BDR_NN and ?BDR_nn_download_model).", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  if (inherits(net, "phylo")) { if (!requireNamespace("ape", quietly = TRUE)) stop("package 'ape' is needed to read a phylo object"); net <- ape::write.tree(net) }
  if (is.character(net)) net <- BDR_newick2net(net)
  if (!inherits(net, "bdrnet")) stop("net must be a bdrnet, an Extended Newick string or file, or an ape phylo")
  if (sum(net$edges$from == net$root) != 2) stop("the network must have a crown (two lineages at the root); stem networks are not supported")
  S <- sum(net$nodes$type == "tip")
  if (S < BDR_nn_min_tips || S > BDR_nn_max_tips) {
    msg <- paste0("the network has ", S, " tips; the neural network was trained for ", BDR_nn_min_tips, " to ", BDR_nn_max_tips, " tips")
    if (check) stop(msg) else warning(msg)
  }
  if (is.null(crown_age)) crown_age <- net$age
  f <- BDR_nn_features(net); wrn <- character(0)
  Stot <- S + missnumspec                                          # all extant species of the clade; K cannot be below Stot - 1
  x <- if (nin == 70L) c(f, stats::setNames(BDR_nn_missing_input(S, missnumspec), BDR_nn_missing_name)) else f
  if (check) {
    out <- which(BDR_nn_outside_range(x, model$ref)[1, 1:69])     # counts (tips, lineages, hybridizations, introgressions) are compared as whole numbers, see BDR_nn_outside_range
    if (length(out)) wrn <- c(wrn, paste0("the network is outside the range of the training networks for ", length(out), " of the 69 summary numbers (",
                                          paste(utils::head(names(f)[out], 5), collapse = ", "), if (length(out) > 5) ", ...", "): the posterior may be unreliable"))
    if (nin == 70L && !is.null(model$sampling)) {                  # the sampling: fraction and number of extant species within those of the training networks?
      if (S / Stot < model$sampling$min_fraction - 1e-9)
        wrn <- c(wrn, sprintf("the sampling fraction of the network (%d of %d extant species, %.3f) is below the smallest sampling fraction of the training networks (%.3f): the posterior may be unreliable",
                              S, as.integer(Stot), S / Stot, model$sampling$min_fraction))
      if (Stot > model$sampling$max_species)
        wrn <- c(wrn, sprintf("the clade has %d extant species, more than any training network (%d): the posterior may be unreliable", as.integer(Stot), as.integer(model$sampling$max_species)))
    }
    xs <- (x - model$x_mean) / model$x_sd; d2 <- sum((as.numeric(xs %*% model$ref$V))^2 / model$ref$lam)
    if (d2 > model$ref$thr) wrn <- c(wrn, sprintf("the distance of the network from the training networks (Mahalanobis squared %.0f) is above the 99.9th percentile of the training networks (%.0f)", d2, model$ref$thr))
  }
  th <- BDR_nn_posterior(model, matrix(x, 1), Stot, n_draws)[[1]]
  so <- attr(th, "share_outside"); if (is.null(so)) so <- 0
  if (check && so > BDR_nn_outside_warn)
    wrn <- c(wrn, sprintf(paste0("%.1f%% of the draws of the neural network lay outside the region that the prior can reach (more than %d prior standard deviations from the centre of the prior, ",
                                 "or not finite); they were discarded and replaced by new draws. The ensemble is unreliable for this network: do not trust the posterior"), 100 * so, as.integer(BDR_nn_prior_box_sd)))
  eta_h <- th[, "eta_tilde_h"] / th[, "K"]; eta_i <- th[, "eta_tilde_i"] / th[, "K"]
  nm <- BDR_nn_dd_names[[dd_type]]
  draws <- cbind(th[, 1:4], eta_h, eta_i, th[, "K"], eta_tilde_h = th[, "eta_tilde_h"], eta_tilde_i = th[, "eta_tilde_i"]); colnames(draws) <- c(nm, "eta_tilde_h", "eta_tilde_i")
  if (check && BDR_nn_is_lognormal(model$prior)) {          # lognormal prior: no edges; warn when most of the posterior sits in the far tails of the prior
    pr <- model$prior; u <- stats::pnorm((log(th) - rep(pr$meanlog, each = nrow(th))) / rep(pr$sdlog, each = nrow(th))); pn <- c(nm[1:4], "eta_tilde_h", "eta_tilde_i", "K")
    for (j in 1:7) {
      lowm <- mean(u[, j] < 0.01); highm <- mean(u[, j] > 0.99)
      if (lowm > 0.1) wrn <- c(wrn, sprintf("more than 10%% of the posterior of %s (%.0f%%) is in the lowest 1%% of its prior: not determined by the data, or below what the prior allows", pn[j], 100 * lowm))
      if (highm > 0.1) wrn <- c(wrn, sprintf("more than 10%% of the posterior of %s (%.0f%%) is in the highest 1%% of its prior: not determined by the data, or above what the prior allows", pn[j], 100 * highm))
    }
  } else if (check) {
    e <- BDR_nn_edges(S); u <- (log10(th) - t(e$lo)[rep(1, nrow(th)), ]) / (t(e$hi)[rep(1, nrow(th)), ] - t(e$lo)[rep(1, nrow(th)), ])
    pn <- c(nm[1:4], "eta_tilde_h", "eta_tilde_i")
    for (j in 1:6) {
      lowm <- mean(u[, j] < 0.02); highm <- mean(u[, j] > 0.98)
      if (lowm > 0.1) wrn <- c(wrn, sprintf("more than 10%% of the posterior of %s (%.0f%%) is in the lowest 2%% of its prior range: not determined by the data, or below the range", pn[j], 100 * lowm))
      if (highm > 0.1) wrn <- c(wrn, sprintf("more than 10%% of the posterior of %s (%.0f%%) is in the highest 2%% of its prior range: not determined by the data, or above the range", pn[j], 100 * highm))
    }
    if (mean(u[, 7] > 0.98) > 0.1) wrn <- c(wrn, sprintf("more than 10%% of the posterior of K (%.0f%%) is in the highest 2%% of its prior range", 100 * mean(u[, 7] > 0.98)))
  }
  a <- (1 - level) / 2; per_time <- c(rep(TRUE, 4), TRUE, TRUE, FALSE, TRUE, TRUE)
  tab <- data.frame(parameter = colnames(draws), median = apply(draws, 2, stats::median), mean = colMeans(draws),
                    lower = apply(draws, 2, stats::quantile, a, names = FALSE), upper = apply(draws, 2, stats::quantile, 1 - a, names = FALSE), row.names = NULL)
  fac <- ifelse(per_time, 1 / crown_age, 1)
  tab$median_per_time <- tab$median * fac; tab$mean_per_time <- tab$mean * fac; tab$lower_per_time <- tab$lower * fac; tab$upper_per_time <- tab$upper * fac
  p_noh <- mean(draws[, "eta_tilde_h"] < 0.01)
  structure(list(summary = tab, draws = draws, features = f, warnings = wrn, dd_type = dd_type, level = level, crown_age = crown_age, network_age = net$age, tips = S,
                 missnumspec = as.integer(missnumspec), n_extant = as.integer(Stot), sampling_fraction = S / Stot,
                 p_eta_tilde_h_below_0.01 = p_noh, share_outside = so, model_info = model$info, model_family = if (BDR_nn_is_nsf(model)) "NSF" else "GM",
                 n_members = length(model$members), prior = model$prior), class = "bdr_nn")
}

#' @export
print.bdr_nn <- function(x, digits = 3, ...) {
  cat("BDR_NN: posterior of the diversity-dependent birth-death-reticulation model\n(dd_type = '", x$dd_type, "')\n", sep = "")
  cat("network with ", x$tips, " tips", if (isTRUE(x$missnumspec > 0)) paste0(" and ", x$missnumspec, " missing species (", x$n_extant, " extant species, sampling fraction ",
      signif(x$sampling_fraction, 3), ")"), "; crown age ", signif(x$crown_age, 5), "; ", nrow(x$draws), " posterior draws, ", 100 * x$level, "% credible intervals\n", sep = "")
  if (!is.null(x$model_family)) cat("model: ", c(GM = "Gaussian mixture (GM)", NSF = "neural spline flow (NSF)")[[x$model_family]], ", ensemble of ", x$n_members, " networks\n", sep = "")
  cat("\n")
  s <- x$summary; out <- data.frame(parameter = s$parameter, median = s$median, lower = s$lower, upper = s$upper,
                                    `median/T` = s$median_per_time, `lower/T` = s$lower_per_time, `upper/T` = s$upper_per_time, check.names = FALSE)
  out[-1] <- lapply(out[-1], function(v) formatC(signif(v, digits), digits = digits, format = "g")); print(out, row.names = FALSE, right = TRUE)
  cat("\n", paste(strwrap("Rates per crown age (median, lower, upper) and per unit of your own time (columns /T: divided by the crown age; K is not changed). eta_tilde = eta * K.", width = 90), collapse = "\n"), "\n", sep = "")
  cat("Posterior probability that eta_tilde_h < 0.01 (no evidence for hybridization): ", signif(x$p_eta_tilde_h_below_0.01, 3), "\n", sep = "")
  if (length(x$warnings)) { cat("\nWarnings:\n"); for (w in x$warnings) cat(" - ", w, "\n", sep = "") }
  invisible(x)
}
#' @export
summary.bdr_nn <- function(object, ...) object$summary

#' @param x A \code{bdr_nn} object.
#' @param which \code{"marginal"} (default): the posterior of each parameter (K, the two rates, mu, mu_s, eta_tilde_h, eta_tilde_i) on the log10 scale, against the prior
#'   (dashed line); \code{"pairs"}: pairs plot of the posterior draws on the log10 scale (shows trade-offs such as lambda against K).
#' @param ... Further arguments for plotting.
#' @rdname BDR_NN
#' @export
plot.bdr_nn <- function(x, which = c("marginal", "pairs"), ...) {
  which <- match.arg(which); d <- x$draws[, c(1:4, 8, 9, 7)]; colnames(d)[5:6] <- c("eta_tilde_h", "eta_tilde_i")
  lab <- BDR_param_label(colnames(d)); lab10 <- BDR_param_label(colnames(d), log10 = TRUE)       # Greek letters in the figures
  if (which == "pairs") { graphics::pairs(log10(d), pch = ".", labels = lab, ...); return(invisible(x)) }
  op <- graphics::par(mfrow = c(2, 4), mar = c(4, 3, 2, 1)); on.exit(graphics::par(op))
  if (BDR_nn_is_lognormal(x$prior)) {                         # lognormal prior: the prior density (dashed) is a normal density on the log10 scale
    pr <- x$prior
    for (j in 1:7) {
      m <- pr$meanlog[j] / log(10); s <- pr$sdlog[j] / log(10); xj <- log10(d[, j]); rng <- range(m + c(-3.5, 3.5) * s, stats::quantile(xj, c(0.001, 0.999))); xj <- xj[xj >= rng[1] & xj <= rng[2]]
      graphics::hist(xj, breaks = seq(rng[1], rng[2], length.out = 41), freq = FALSE, xlim = rng, main = lab[j], xlab = lab10[j], ylab = "", col = "grey80", border = "white")
      xx <- seq(rng[1], rng[2], length.out = 200); graphics::lines(xx, stats::dnorm(xx, m, s), lty = 2)
    }
    return(invisible(x))
  }
  e <- BDR_nn_edges(x$tips)
  for (j in 1:7) {
    rng <- c(e$lo[j, 1], e$hi[j, 1])
    graphics::hist(log10(d[, j]), breaks = seq(rng[1], rng[2], length.out = 41), freq = FALSE, xlim = rng, main = lab[j],
                   xlab = lab10[j], ylab = "", col = "grey80", border = "white")
    graphics::abline(h = 1 / diff(rng), lty = 2)
  }
  invisible(x)
}
