# Build the model file and run the checks of the design (accuracy, coverage, ranks, by group, loss) on the held-out check networks, with the R code that users run
# (BDR_NN's own functions).  VERSION 4: networks with missing species and models with 70 inputs; needs BDR 1.0.18 or later.  The prior is the lognormal prior of
# prior_def.R (read from prior.rds in the data folder).
# New in version 4:
#   * every table is also given per class of SAMPLING FRACTION (the share of the extant species that is in the network, tips / extant species: 1, 0.8 to below 1, ...);
#   * the lower edge of K is (tips + missing species) - 1, as in BDR_NN(..., missnumspec);
#   * if the published version 3 model is found (argument 6), it is scored on the SAME check networks, used as a user would use it who ignores the missing species
#     (69 inputs, lower edge of K = tips - 1): its loss, accuracy and coverage per class of sampling fraction, and the loss of version 4 minus that of version 3 per network
#     (paired: the same networks), the most direct test of whether the new model is as good as the old one on complete networks.
# "Relative width of the 90% interval" is the width of the 90% posterior interval divided by the width of the central 95% interval of the prior (log10 scale).
#   Rscript validate_prod.R <data folder> <species|population> <model folder (member0..)> <output prefix> [number of posterior draws] [version 3 model file .rds]
suppressMessages(library(BDR))
a <- commandArgs(TRUE); datadir <- a[1]; dd <- a[2]; modeldir <- a[3]; outp <- a[4]; nd <- if (length(a) > 4) as.integer(a[5]) else 1000L
v3file <- if (length(a) > 5 && nzchar(a[6]) && file.exists(a[6])) a[6] else NULL
if (package_version(as.character(utils::packageVersion("BDR"))) < "1.0.18") stop("BDR 1.0.18 or later is needed (models with 70 inputs)")
dims <- as.integer(strsplit(readLines(file.path(datadir, "dims.txt")), " ")[[1]]); n_all <- dims[1]; NIN <- dims[2]; n_train <- dims[4]; nc <- n_all - n_train; stopifnot(NIN == 70L)
read_rows <- function(f, ncol, rows) { con <- file(f, "rb"); on.exit(close(con)); seek(con, (rows[1] - 1) * ncol * 4); matrix(readBin(con, "numeric", n = length(rows) * ncol, size = 4), ncol = ncol, byrow = TRUE) }
ref <- read_rows(file.path(datadir, "X.bin"), NIN, 1:min(n_train, 500000))             # reference networks for the warnings of BDR_NN (70 columns)
chk <- (n_train + 1):n_all; F <- read_rows(file.path(datadir, "X.bin"), NIN, chk); Zc <- read_rows(file.path(datadir, "Z.bin"), 7, chk)
meta <- as.data.frame(readRDS(file.path(datadir, "meta_check.rds"))); stopifnot(nrow(meta) == nc); S <- meta$tips; Sx <- meta$extant
stopifnot(all(abs(F[, 70] - log(Sx / S)) < 1e-5))                                         # the 70th input is log(extant / tips) (single precision)
pr <- readRDS(file.path(datadir, "prior.rds")); prior <- BDR:::BDR_nn_lognormal_prior(unname(pr$L), unname(pr$U)); stopifnot(isTRUE(all.equal(prior$meanlog, unname(pr$meanlog))), isTRUE(all.equal(prior$sdlog, unname(pr$sdlog))))
model <- BDR:::BDR_nn_build_model(modeldir, dd, ref, info = list(n_train = n_train, n_members = length(list.files(modeldir, "^member")), pilot = FALSE, prior = "lognormal",
                                  version = "v4", sampling = c(p_complete = pr$p_complete, f_min = pr$f_min), inputs = NIN), file = paste0(outp, "_model.rds"), prior = prior)
pn <- BDR:::BDR_nn_par_names; truth <- log10(as.matrix(meta[, pn]))
fr <- S / Sx; frc <- cut(fr, c(-Inf, 0.2, 0.4, 0.6, 0.8, 1 - 1e-12, Inf), labels = c("below 0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8 to <1", "1 (complete)"))
frc <- factor(frc, levels = rev(levels(frc)))
cls <- ifelse(meta$nh == 0, "none", ifelse(meta$nhv == 0, "hidden only", ifelse(meta$nh > meta$nhv, "visible and hidden", "visible only")))
tb <- cut(S, c(7, 15, 30, 60, 190, 1000), labels = c("8-15", "16-30", "31-60", "61-190", "191-1000"))
levs <- c(0.5, 0.8, 0.9, 0.95)

# held-out loss per network: -log q(true z) of the ensemble (equal mixture of the members); q(z) = q'(z') / prod(z_sd)
ens_nll <- function(model, Fm) {
  Xs <- sweep(sweep(Fm, 2, model$x_mean), 2, model$x_sd, "/"); Zs <- sweep(sweep(Zc, 2, model$z_mean), 2, model$z_sd, "/")
  lps <- sapply(model$members, function(m) BDR:::BDR_nn_logp(m, Xs, Zs)); lps <- matrix(lps, nrow(Fm)); mx <- apply(lps, 1, max)
  list(nll = -(mx + log(rowSums(exp(lps - mx))) - log(ncol(lps))) + sum(log(model$z_sd)), nll_members = -colMeans(lps) + sum(log(model$z_sd)))
}
# posterior summaries of every check network: median, 90% interval, rank of the truth among the draws, coverage of the nested intervals; Sk = number used for the lower edge of K
score <- function(model, Fm, Sk, label) {
  n <- nrow(Fm); med <- lo <- hi <- matrix(0, n, 7); rk <- matrix(0L, n, 7); cov_in <- array(FALSE, c(n, 7, length(levs))); so <- numeric(n)
  t0 <- Sys.time(); blocks <- split(seq_len(n), ceiling(seq_len(n) / 2000))
  for (b in blocks) {
    dr <- BDR:::BDR_nn_posterior(model, Fm[b, , drop = FALSE], Sk[b], nd)
    for (ii in seq_along(b)) { i <- b[ii]; L <- log10(dr[[ii]]); med[i, ] <- apply(L, 2, median); s0 <- attr(dr[[ii]], "share_outside"); so[i] <- if (is.null(s0)) 0 else s0
      for (j in 1:7) { x <- L[, j]; rk[i, j] <- sum(x < truth[i, j])
        for (l in seq_along(levs)) { q <- quantile(x, c((1 - levs[l]) / 2, 1 - (1 - levs[l]) / 2), names = FALSE); cov_in[i, j, l] <- truth[i, j] >= q[1] & truth[i, j] <= q[2]; if (levs[l] == 0.9) { lo[i, j] <- q[1]; hi[i, j] <- q[2] } } } }
    if (max(b) %% 20000 == 0 || max(b) == n) cat(label, ": posterior draws for", max(b), "of", n, "networks\n")
  }
  list(med = med, lo90 = lo, hi90 = hi, rank = rk, cov = cov_in, share_outside = so, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
prior_w <- matrix(log10(prior$U / prior$L), nc, 7, byrow = TRUE)
tab <- function(sc, idx) data.frame(parameter = pn, n = length(idx), MAE_log10 = colMeans(abs(sc$med[idx, , drop = FALSE] - truth[idx, , drop = FALSE])),
             bias_log10 = colMeans(sc$med[idx, , drop = FALSE] - truth[idx, , drop = FALSE]), RMSE_log10 = sqrt(colMeans((sc$med[idx, , drop = FALSE] - truth[idx, , drop = FALSE])^2)),
             rel_width90 = colMeans((sc$hi90 - sc$lo90)[idx, , drop = FALSE] / prior_w[idx, , drop = FALSE]), cov50 = colMeans(sc$cov[idx, , 1, drop = FALSE]), cov80 = colMeans(sc$cov[idx, , 2, drop = FALSE]),
             cov90 = colMeans(sc$cov[idx, , 3, drop = FALSE]), cov95 = colMeans(sc$cov[idx, , 4, drop = FALSE]))
by_group <- function(sc, g) do.call(rbind, lapply(levels(factor(g)), function(k) if (any(g == k)) cbind(group = k, tab(sc, which(g == k)))))

## version 4
L4 <- ens_nll(model, F); set.seed(2026); sc4 <- score(model, F, Sx, paste(dd, "version 4"))      # fixed seed: the posterior draws, and so the tables, can be repeated exactly
res <- list(version = 4L, dd = dd, ntrain = n_train, nd = nd, n = nc, meta = meta, truth = truth, par = pn, levs = levs, prior = prior, prior_width = prior_w,
            class = cls, S = S, extant = Sx, fraction = fr, fraction_class = frc, tips_class = tb, model_sampling = model$sampling,
            nll = L4$nll, nll_members = L4$nll_members, med = sc4$med, lo90 = sc4$lo90, hi90 = sc4$hi90, rank = sc4$rank, cov = sc4$cov, share_outside = sc4$share_outside, secs_posterior = sc4$secs)
res$overall <- tab(sc4, seq_len(nc)); res$loss <- mean(L4$nll); res$loss_members <- L4$nll_members                      # the mean loss of every member alone
res$by_class <- by_group(sc4, cls); res$loss_by_class <- tapply(L4$nll, cls, mean)
res$by_tips <- by_group(sc4, tb); res$loss_by_tips <- tapply(L4$nll, tb, mean); res$n_by_tips <- table(tb)
res$by_fraction <- do.call(rbind, lapply(levels(frc), function(k) if (any(frc == k)) cbind(group = k, tab(sc4, which(frc == k))))); res$loss_by_fraction <- tapply(L4$nll, frc, mean); res$n_by_fraction <- table(frc)
res$rank_hist <- sapply(1:7, function(j) tabulate(pmin(10, floor(sc4$rank[, j] / (nd + 1) * 10) + 1), 10)); colnames(res$rank_hist) <- pn
res$rank_chisq <- apply(res$rank_hist, 2, function(h) sum((h - sum(h) / 10)^2 / (sum(h) / 10)))
Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/"); d2 <- rowSums(((Xs %*% model$ref$V)^2) %*% diag(1 / model$ref$lam, length(model$ref$lam)))
res$warn_rate <- c(mahal = mean(d2 > model$ref$thr), outside_range = mean(rowSums(BDR:::BDR_nn_outside_range(F, model$ref)[, 1:69, drop = FALSE]) > 0),
                   share_outside_above_1pct = mean(sc4$share_outside > 0.01))

## version 3 on the same networks, used as if the networks were complete (what a user gets who ignores the missing species)
if (!is.null(v3file)) {
  m3 <- readRDS(v3file); stopifnot(inherits(m3, "bdr_nn_model"), identical(m3$dd_type, dd), length(m3$x_mean) == 69L)
  L3 <- ens_nll(m3, F[, 1:69, drop = FALSE]); set.seed(2027); sc3 <- score(m3, F[, 1:69, drop = FALSE], S, paste(dd, "version 3"))
  d <- L4$nll - L3$nll
  pair <- function(idx) data.frame(n = length(idx), loss_v4 = mean(L4$nll[idx]), loss_v3 = mean(L3$nll[idx]), median_v4 = median(L4$nll[idx]), median_v3 = median(L3$nll[idx]),
                                   diff_v4_minus_v3 = mean(d[idx]), se = sd(d[idx]) / sqrt(length(idx)), median_diff = median(d[idx]), share_v4_better = mean(d[idx] < 0))
  res$v3 <- list(file = basename(v3file), info = m3$info, nll = L3$nll, med = sc3$med, lo90 = sc3$lo90, hi90 = sc3$hi90, rank = sc3$rank, cov = sc3$cov, share_outside = sc3$share_outside,
                 overall = tab(sc3, seq_len(nc)), loss = mean(L3$nll),
                 by_fraction = do.call(rbind, lapply(levels(frc), function(k) if (any(frc == k)) cbind(group = k, tab(sc3, which(frc == k))))), loss_by_fraction = tapply(L3$nll, frc, mean),
                 by_tips_complete = by_group(sc3, ifelse(frc == "1 (complete)", as.character(tb), NA)),
                 paired = rbind(cbind(group = "all", pair(seq_len(nc))), do.call(rbind, lapply(levels(frc), function(k) if (any(frc == k)) cbind(group = k, pair(which(frc == k)))))))
  res$by_tips_complete <- by_group(sc4, ifelse(frc == "1 (complete)", as.character(tb), NA))
}
saveRDS(res, paste0(outp, "_val.rds"))

## printed summary
cat("== ", dd, " version 4: ntrain", n_train, " check networks", nc, " posterior time", round(sc4$secs, 1), "s for", nc, "x", nd, "draws\n"); print(format(res$overall, digits = 3), row.names = FALSE)
cat("held-out loss -log q(true z): ensemble", round(res$loss, 3), " mean of members", round(mean(res$loss_members), 3), "\nby tips:", paste(names(res$loss_by_tips), round(res$loss_by_tips, 3), collapse = "; "), "\n")
cat("by sampling fraction (tips / extant species):\n")
f4 <- res$by_fraction; for (k in levels(frc)) if (any(frc == k)) { z <- f4[f4$group == k, ]
  cat(sprintf("  %-13s n %6d  loss %7.3f  coverage 90%%: K %.3f, other six %.3f to %.3f;  error of the median of K (log10) %+.3f\n", k, z$n[1], res$loss_by_fraction[[k]], z$cov90[7], min(z$cov90[1:6]), max(z$cov90[1:6]), z$bias_log10[7])) }
cat("rank chi-square (9 df; 95% limit 16.9):", round(res$rank_chisq, 1), "\nwarning rates:", paste(names(res$warn_rate), signif(res$warn_rate, 3), collapse = "; "), "\n")
if (!is.null(v3file)) {
  cat("\n== the published model", basename(v3file), "on the same networks, used as if they were complete (69 inputs, K edge = tips - 1):\n")
  f3 <- res$v3$by_fraction; for (k in levels(frc)) if (any(frc == k)) { z <- f3[f3$group == k, ]
    cat(sprintf("  %-13s loss %7.3f  coverage 90%%: K %.3f, other six %.3f to %.3f;  error of the median of K (log10) %+.3f\n", k, res$v3$loss_by_fraction[[k]], z$cov90[7], min(z$cov90[1:6]), max(z$cov90[1:6]), z$bias_log10[7])) }
  cat("loss of version 4 minus version 3, per network (negative: version 4 better), by sampling fraction:\n"); print(format(res$v3$paired, digits = 3), row.names = FALSE)
} else cat("\n(no version 3 model given: no comparison with the published model)\n")
