# Build the model file and run the checks of the design (accuracy, coverage, ranks, by group, loss) on the held-out check networks,
# with the R code that users run (BDR_NN's own functions).   Needs BDR 1.0.9 or later.  The prior is the lognormal prior of prior_def.R (read from prior.rds in the data folder).
# "Relative width of the 90% interval" is the width of the 90% posterior interval divided by the width of the central 95% interval of the prior (log10 scale).
#   Rscript validate_prod.R <data folder> <species|population> <model folder (member0..)> <output prefix> [number of posterior draws]
suppressMessages(library(BDR))
a <- commandArgs(TRUE); datadir <- a[1]; dd <- a[2]; modeldir <- a[3]; outp <- a[4]; nd <- if (length(a) > 4) as.integer(a[5]) else 1000L
dims <- as.integer(strsplit(readLines(file.path(datadir, "dims.txt")), " ")[[1]]); n_all <- dims[1]; n_train <- dims[4]; nc <- n_all - n_train
read_rows <- function(f, ncol, rows) { con <- file(f, "rb"); on.exit(close(con)); seek(con, (rows[1] - 1) * ncol * 4); matrix(readBin(con, "numeric", n = length(rows) * ncol, size = 4), ncol = ncol, byrow = TRUE) }
ref <- read_rows(file.path(datadir, "X.bin"), 69, 1:min(n_train, 500000))                 # reference networks for the warnings of BDR_NN
chk <- (n_train + 1):n_all; F <- read_rows(file.path(datadir, "X.bin"), 69, chk); Zc <- read_rows(file.path(datadir, "Z.bin"), 7, chk)
meta <- as.data.frame(readRDS(file.path(datadir, "meta_check.rds"))); stopifnot(nrow(meta) == nc); S <- meta$tips
pr <- readRDS(file.path(datadir, "prior.rds")); prior <- BDR:::BDR_nn_lognormal_prior(unname(pr$L), unname(pr$U)); stopifnot(isTRUE(all.equal(prior$meanlog, unname(pr$meanlog))), isTRUE(all.equal(prior$sdlog, unname(pr$sdlog))))
model <- BDR:::BDR_nn_build_model(modeldir, dd, ref, info = list(n_train = n_train, n_members = length(list.files(modeldir, "^member")), pilot = FALSE, prior = "lognormal"), file = paste0(outp, "_model.rds"), prior = prior)
pn <- BDR:::BDR_nn_par_names; truth <- log10(as.matrix(meta[, pn]))
# held-out loss per network: -log q(true z) of the ensemble (equal mixture of the members); q(z) = q'(z') / prod(z_sd)
Xs0 <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/"); Zs0 <- sweep(sweep(Zc, 2, model$z_mean), 2, model$z_sd, "/")
lps <- sapply(model$members, function(m) BDR:::BDR_nn_logp(m, Xs0, Zs0)); mx <- apply(lps, 1, max); ens_lp <- mx + log(rowSums(exp(lps - mx))) - log(ncol(lps))
nll <- -ens_lp + sum(log(model$z_sd)); nll_members <- -colMeans(lps) + sum(log(model$z_sd))
set.seed(2026); n <- nc; levs <- c(0.5, 0.8, 0.9, 0.95); med <- lo <- hi <- matrix(0, n, 7); rk <- matrix(0L, n, 7); cov_in <- array(FALSE, c(n, 7, length(levs)))
t0 <- Sys.time(); blocks <- split(seq_len(n), ceiling(seq_len(n) / 2000))
for (b in blocks) {
  dr <- BDR:::BDR_nn_posterior(model, F[b, , drop = FALSE], S[b], nd)
  for (ii in seq_along(b)) { i <- b[ii]; L <- log10(dr[[ii]]); med[i, ] <- apply(L, 2, median)
    for (j in 1:7) { x <- L[, j]; rk[i, j] <- sum(x < truth[i, j])
      for (l in seq_along(levs)) { q <- quantile(x, c((1 - levs[l]) / 2, 1 - (1 - levs[l]) / 2), names = FALSE); cov_in[i, j, l] <- truth[i, j] >= q[1] & truth[i, j] <= q[2]; if (levs[l] == 0.9) { lo[i, j] <- q[1]; hi[i, j] <- q[2] } } } }
  cat("posterior draws for", max(b), "of", n, "networks\n")
}
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); width <- hi - lo; prior_w <- matrix(log10(prior$U / prior$L), n, 7, byrow = TRUE)
cls <- ifelse(meta$nh == 0, "none", ifelse(meta$nhv == 0, "hidden only", ifelse(meta$nh > meta$nhv, "visible and hidden", "visible only")))
res <- list(nll = nll, nll_members = nll_members, dd = dd, ntrain = n_train, nd = nd, secs_posterior = secs, n = n, meta = meta, truth = truth, med = med, lo90 = lo, hi90 = hi, rank = rk, cov = cov_in, levs = levs,
            prior_width = prior_w, prior = prior, class = cls, S = S, par = pn)
tab <- function(idx) data.frame(parameter = pn, n = length(idx), MAE_log10 = colMeans(abs(med[idx, , drop = FALSE] - truth[idx, , drop = FALSE])), RMSE_log10 = sqrt(colMeans((med[idx, , drop = FALSE] - truth[idx, , drop = FALSE])^2)),
             rel_width90 = colMeans(width[idx, , drop = FALSE] / prior_w[idx, , drop = FALSE]), cov50 = colMeans(cov_in[idx, , 1]), cov80 = colMeans(cov_in[idx, , 2]), cov90 = colMeans(cov_in[idx, , 3]), cov95 = colMeans(cov_in[idx, , 4]))
res$overall <- tab(seq_len(n)); res$loss <- mean(nll); res$loss_members <- mean(nll_members)
res$by_class <- do.call(rbind, lapply(unique(cls), function(k) cbind(group = k, tab(which(cls == k))))); res$loss_by_class <- tapply(nll, cls, mean)
tb <- cut(S, c(7, 15, 30, 60, 190, 1000), labels = c("8-15", "16-30", "31-60", "61-190", "191-1000"))
res$by_tips <- do.call(rbind, lapply(levels(tb), function(k) if (any(tb == k)) cbind(group = k, tab(which(tb == k))))); res$loss_by_tips <- tapply(nll, tb, mean); res$n_by_tips <- table(tb)
res$rank_hist <- sapply(1:7, function(j) tabulate(pmin(10, floor(rk[, j] / (nd + 1) * 10) + 1), 10)); colnames(res$rank_hist) <- pn
res$rank_chisq <- apply(res$rank_hist, 2, function(h) sum((h - sum(h) / 10)^2 / (sum(h) / 10)))
Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/"); d2 <- rowSums(((Xs %*% model$ref$V)^2) %*% diag(1 / model$ref$lam, length(model$ref$lam)))
res$warn_rate <- c(mahal = mean(d2 > model$ref$thr), outside_range = mean(apply(F, 1, function(f) any(f < model$ref$min - 1e-9 | f > model$ref$max + 1e-9))))
saveRDS(res, paste0(outp, "_val.rds"))
cat("== ", dd, " ntrain", n_train, " check networks", n, " posterior time", round(secs, 1), "s for", n, "x", nd, "draws\n"); print(format(res$overall, digits = 3), row.names = FALSE)
cat("held-out loss -log q(true z): ensemble", round(res$loss, 3), " mean of members", round(res$loss_members, 3), "\nby tips:", paste(names(res$loss_by_tips), round(res$loss_by_tips, 3), collapse = "; "), "\n")
cat("rank chi-square (9 df; 95% limit 16.9):", round(res$rank_chisq, 1), "\nwarning rates:", res$warn_rate, "\n")
