# Conditional rational-quadratic spline coupling-flow inference.  The training
# implementation is models/training/nsf_v1/train_nsf.py; these routines keep
# posterior sampling and density evaluation in base R at package run time.

BDR_nn_read_nsf_member <- function(dir) {
  # Metadata rows have two fields and layer rows have three. Specify all three
  # columns because read.table infers the width from the first lines by default.
  man <- utils::read.table(file.path(dir, "manifest.txt"),
                           col.names = c("V1", "V2", "V3"), row.names = NULL,
                           stringsAsFactors = FALSE, fill = TRUE)
  meta <- function(nm) {
    i <- match(nm, man$V1)
    if (is.na(i)) stop("missing ", nm, " in NSF manifest", call. = FALSE)
    as.numeric(man$V2[i])
  }
  arch <- as.character(man$V2[match("ARCH", man$V1)])
  if (!identical(arch, "NSF_RQS_COUPLING_V1")) stop("unsupported NSF architecture in ", dir, call. = FALSE)
  rows <- man[grepl("^flow[0-9]+_(body[0-9]+|head)$", man$V1), , drop = FALSE]
  con <- file(file.path(dir, "weights.bin"), "rb"); on.exit(close(con))
  read_linear <- function(i) {
    nr <- as.integer(rows$V2[i]); nc <- as.integer(rows$V3[i])
    W <- matrix(readBin(con, "numeric", nr * nc, size = 4), nr, nc, byrow = TRUE)
    b <- readBin(con, "numeric", nr, size = 4)
    list(W = W, b = b)
  }
  flow_id <- as.integer(sub("^flow([0-9]+)_.*$", "\\1", rows$V1))
  flows <- lapply(sort(unique(flow_id)), function(k) {
    ii <- which(flow_id == k); nm <- rows$V1[ii]
    body_i <- ii[grepl("_body[0-9]+$", nm)]
    body_i <- body_i[order(as.integer(sub(".*_body", "", rows$V1[body_i])))]
    head_i <- ii[grepl("_head$", nm)]
    if (length(head_i) != 1L) stop("NSF manifest must have one head for flow ", k, call. = FALSE)
    list(body = lapply(body_i, read_linear), head = read_linear(head_i))
  })
  list(architecture = arch, D = as.integer(meta("D")), K = as.integer(meta("K")), bound = meta("BOUND"),
       ninput = as.integer(meta("NINPUT")), flows = flows)
}

BDR_nn_nsf_mlp <- function(flow, input) {
  h <- input
  if (length(flow$body)) for (l in flow$body) {
    h <- tcrossprod(h, l$W) + rep(l$b, each = nrow(h))
    h <- h / (1 + exp(-h))
  }
  tcrossprod(h, flow$head$W) + rep(flow$head$b, each = nrow(h))
}

BDR_nn_nsf_softplus <- function(x) ifelse(x > 20, x, log1p(exp(x)))
BDR_nn_nsf_softmax <- function(x) {
  x <- x - x[cbind(seq_len(nrow(x)), max.col(x, ties.method = "first"))]     # the row maxima (max.col is much faster than apply(x, 1, max))
  e <- exp(x); e / rowSums(e)
}
BDR_nn_nsf_cumsum_rows <- function(x) x %*% upper.tri(diag(ncol(x)), diag = TRUE)   # the cumulative sums of every row, as one product of matrices

# One-dimensional RQS, applied to all rows. raw contains K widths, K heights,
# and K-1 unconstrained interior derivatives. The two tail derivatives are 1.
BDR_nn_nsf_spline <- function(x, raw, K, bound, inverse = FALSE) {
  n <- length(x); min_bin <- 1e-3; min_deriv <- 1e-3
  # Subsetting an array drops dimensions when a member receives one draw.
  # Restore the row-by-parameter matrix before indexing spline parameters.
  if (length(raw) != n * (3L * K - 1L)) stop("RQS parameters have unexpected dimensions", call. = FALSE)
  raw <- matrix(raw, nrow = n, ncol = 3L * K - 1L)
  widths <- min_bin + (2 * bound - K * min_bin) * BDR_nn_nsf_softmax(raw[, seq_len(K), drop = FALSE])
  heights <- min_bin + (2 * bound - K * min_bin) * BDR_nn_nsf_softmax(raw[, K + seq_len(K), drop = FALSE])
  cw <- cbind(rep(-bound, n), -bound + BDR_nn_nsf_cumsum_rows(widths))
  ch <- cbind(rep(-bound, n), -bound + BDR_nn_nsf_cumsum_rows(heights))
  cw[, K + 1L] <- bound; ch[, K + 1L] <- bound
  rd <- raw[, 2L * K + seq_len(K - 1L), drop = FALSE]
  deriv <- cbind(1, BDR_nn_nsf_softplus(rd) + min_deriv, 1)
  inside <- is.finite(x) & x >= -bound & x <= bound
  q <- pmin(pmax(x, -bound), bound)
  search <- if (inverse) ch else cw
  qmat <- matrix(q, nrow = n, ncol = K - 1L)
  idx <- 1L + rowSums(qmat >= search[, 2:K, drop = FALSE])
  idx <- pmin(pmax(idx, 1L), K)
  at <- function(a, j) a[cbind(seq_len(n), j)]
  x0 <- at(cw, idx); x1 <- at(cw, idx + 1L); y0 <- at(ch, idx); y1 <- at(ch, idx + 1L)
  w <- x1 - x0; h <- y1 - y0; delta <- h / w
  d0 <- at(deriv, idx); d1 <- at(deriv, idx + 1L)
  if (inverse) {
    yd <- q - y0
    a <- yd * (d0 + d1 - 2 * delta) + h * (delta - d0)
    b <- h * d0 - yd * (d0 + d1 - 2 * delta)
    c <- -delta * yd
    disc <- pmax(b * b - 4 * a * c, 0)
    theta0 <- 2 * c / (-b - sqrt(disc) - 1e-14)
    theta <- pmin(pmax(ifelse(abs(a) < 1e-10, -c / (b + 1e-14), theta0), 0), 1)
    out <- x0 + theta * w
  } else {
    theta <- pmin(pmax((q - x0) / w, 0), 1); omt <- theta * (1 - theta)
    out <- y0 + h * (delta * theta^2 + d0 * omt) / (delta + (d0 + d1 - 2 * delta) * omt)
  }
  omt <- theta * (1 - theta); den <- delta + (d0 + d1 - 2 * delta) * omt
  num <- delta^2 * (d1 * theta^2 + 2 * delta * omt + d0 * (1 - theta)^2)
  ld <- log(pmax(num, 1e-30)) - 2 * log(pmax(den, 1e-30))
  if (inverse) ld <- -ld
  out[!inside] <- x[!inside]; ld[!inside] <- 0
  list(value = out, logdet = ld)
}

BDR_nn_nsf_condition <- function(member, flow_id, X, Z) {
  D <- member$D; p <- 3L * member$K - 1L
  active <- which((seq_len(D) - 1L) %% 2L == (flow_id - 1L) %% 2L)
  passive <- setdiff(seq_len(D), active)
  raw <- BDR_nn_nsf_mlp(member$flows[[flow_id]], cbind(X, Z[, passive, drop = FALSE]))
  list(raw = aperm(array(as.vector(t(raw)), c(p, length(active), nrow(raw))), c(3, 2, 1)), active = active)
}

BDR_nn_nsf_logp <- function(member, X, Z) {
  Z <- as.matrix(Z); X <- as.matrix(X); u <- Z; ld <- numeric(nrow(Z))
  for (k in rev(seq_along(member$flows))) {
    cp <- BDR_nn_nsf_condition(member, k, X, u)
    for (j in seq_along(cp$active)) {
      ii <- cp$active[j]; sp <- BDR_nn_nsf_spline(u[, ii], cp$raw[, j, ], member$K, member$bound, inverse = TRUE)
      u[, ii] <- sp$value; ld <- ld + sp$logdet
    }
  }
  -0.5 * (rowSums(u * u) + member$D * log(2 * pi)) + ld
}

# For sampling, the input x is the same for all draws: its part of the first layer of every flow is computed once (since 1.0.30; the same numbers as
# BDR_nn_nsf_condition() up to rounding, and about twice as fast).
BDR_nn_nsf_condition_x <- function(member, flow_id, x, Z) {
  D <- member$D; p <- 3L * member$K - 1L; n <- nrow(Z)
  active <- which((seq_len(D) - 1L) %% 2L == (flow_id - 1L) %% 2L)
  passive <- setdiff(seq_len(D), active)
  flow <- member$flows[[flow_id]]
  if (!length(flow$body)) return(BDR_nn_nsf_condition(member, flow_id, matrix(rep(x, each = n), nrow = n), Z))
  nin <- length(x); W1 <- flow$body[[1]]$W
  h <- tcrossprod(Z[, passive, drop = FALSE], W1[, nin + seq_along(passive), drop = FALSE]) +
       rep(drop(W1[, seq_len(nin), drop = FALSE] %*% x) + flow$body[[1]]$b, each = n)
  h <- h / (1 + exp(-h))
  for (l in flow$body[-1]) { h <- tcrossprod(h, l$W) + rep(l$b, each = n); h <- h / (1 + exp(-h)) }
  raw <- tcrossprod(h, flow$head$W) + rep(flow$head$b, each = n)
  list(raw = aperm(array(as.vector(t(raw)), c(p, length(active), n)), c(3, 2, 1)), active = active)
}

BDR_nn_nsf_sample_member <- function(member, x, n) {
  Z <- matrix(stats::rnorm(n * member$D), n, member$D)
  for (k in seq_along(member$flows)) {
    cp <- BDR_nn_nsf_condition_x(member, k, x, Z)
    for (j in seq_along(cp$active)) {
      ii <- cp$active[j]; Z[, ii] <- BDR_nn_nsf_spline(Z[, ii], cp$raw[, j, ], member$K, member$bound)$value
    }
  }
  Z
}

BDR_nn_build_nsf_model <- function(dir, dd_type, ref, info = list(), file = NULL, prior = NULL) {
  members <- list.files(dir, "^member[0-9]+$", full.names = TRUE)
  members <- members[order(as.integer(sub("member", "", basename(members))))]
  mem <- lapply(members, BDR_nn_read_nsf_member)
  ref <- as.matrix(ref); nin <- ncol(ref)
  if (!nin %in% c(69L, 70L)) stop("ref must have 69 or 70 columns")
  if (length(mem) && mem[[1]]$ninput != nin) stop("the NSF input count does not match ref")
  x_mean <- BDR_nn_read_f32(file.path(dir, "x_mean.bin")); x_sd <- BDR_nn_read_f32(file.path(dir, "x_sd.bin"))
  z_mean <- BDR_nn_read_f32(file.path(dir, "z_mean.bin")); z_sd <- BDR_nn_read_f32(file.path(dir, "z_sd.bin"))
  Xs <- sweep(sweep(ref, 2, x_mean), 2, x_sd, "/"); ev <- eigen(stats::cov(Xs), symmetric = TRUE)
  keep <- ev$values > 1e-8 * max(ev$values); V <- ev$vectors[, keep, drop = FALSE]; lam <- ev$values[keep]
  d2 <- rowSums((Xs %*% V)^2 %*% diag(1 / lam, length(lam)))
  model <- list(version = 1L, architecture = "NSF_RQS_COUPLING_V1", dd_type = dd_type,
                feature_names = BDR_nn_input_names(nin), x_mean = x_mean, x_sd = x_sd, z_mean = z_mean, z_sd = z_sd,
                members = mem, ref = list(min = apply(ref, 2, min), max = apply(ref, 2, max), V = V, lam = lam,
                                          thr = unname(stats::quantile(d2, 0.999)), n = nrow(ref)),
                info = utils::modifyList(list(created = as.character(Sys.time()), package_version = as.character(utils::packageVersion("BDR"))), info))
  if (!is.null(prior)) model$prior <- prior
  if (nin == 70L) {
    iS <- match("logS", BDR_nn_feature_names()); tot <- round(exp(ref[, iS] + ref[, 70]))
    model$sampling <- list(min_fraction = min(exp(-ref[, 70])), max_species = max(tot), share_complete = mean(ref[, 70] == 0))
  }
  class(model) <- "bdr_nn_model"
  if (!is.null(file)) saveRDS(model, file, compress = "xz")
  model
}


