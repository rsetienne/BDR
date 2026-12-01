# Collects the results of the information analysis (every variant of submit_info.sh) into info_species.rds and info_population.rds,
# and writes one csv table per model and set of variants.
#   Rscript info_collect.R <run folder> <info folder>
# What is read: for every variant  <info>/<dd>_<set>/<name>/member0/{history.json, check_nll.txt, check_marg_nll.txt}
#   check_nll.txt      the loss -log q(true z) of every held-out check network (z = ln parameter), in nats; lower is better
#   check_marg_nll.txt the same for each of the 7 parameters alone (from the marginal density of the mixture), n_check x 7
# What is written (one list per model, read by plot_results.R):
#   dd, par (the 7 parameter names), tips and tipclass (of the check networks), tipclass_levels,
#   sets$families and sets$single, each with
#     variants   one row per variant: name, kind, seed, n_inputs, status (finished / not finished / missing), best_epoch, passes, stopped_by, minutes, loss (mean over check networks)
#                and, for the finished ones, rise (loss minus the loss of the base: the mean of the networks trained on all 69 numbers with the three seeds), se (standard error of the
#                paired difference over the check networks) and the same loss by tips class
#     nll        n_check x (finished variants): loss of every check network
#     marg_mean  (finished variants) x 7: mean marginal loss of each parameter;   marg_by_tips: (finished variants) x tips classes x 7
#     base       the base loss of every check network (mean over the seeds of the 'all' variants);  seed_sd the standard deviation of the mean loss over those seeds (chance variation of training)
#     cols       the 0-based input columns of every variant (a list, named by variant)
a <- commandArgs(TRUE); run <- a[1]; info <- a[2]
source("prior_def.R")
tipc <- c("8-15", "16-30", "31-60", "61-190", "191-1000")
get <- function(txt, key) { m <- regmatches(txt, regexpr(paste0("\"", key, "\": *\"?[-0-9.e+A-Za-z ]+"), txt)); if (length(m)) sub(paste0("\"", key, "\": *\"?"), "", m) else NA_character_ }
rd <- function(f) if (file.exists(f)) as.matrix(read.table(f)) else NULL
fe <- file.exists(file.path(info, c("variants_families.tsv", "variants_single.tsv"))); if (!any(fe)) stop("no variant lists in ", info)
nfound <- 0
for (dd in c("species", "population")) {
  mf <- file.path(run, paste0("data_", dd), "meta_check.rds")
  if (!file.exists(mf)) { cat(dd, ": no", mf, "- skipped\n"); next }
  meta <- as.data.frame(readRDS(mf)); tips <- meta$tips; tc <- cut(tips, c(7, 15, 30, 60, 190, 1000), labels = tipc); n <- length(tips)
  out <- list(dd = dd, par = prior_par, tips = tips, tipclass = tc, tipclass_levels = tipc, sets = list())
  for (set in c("families", "single")) {
    vf <- file.path(info, paste0("variants_", set, ".tsv")); if (!file.exists(vf)) next
    V <- read.delim(vf, stringsAsFactors = FALSE, colClasses = "character"); V$seed <- as.integer(V$seed); V$n_inputs <- lengths(strsplit(V$cols, ","))
    cols <- lapply(strsplit(V$cols, ","), as.integer); names(cols) <- V$name; V$cols <- NULL
    V$status <- "missing"; V$best_epoch <- NA_integer_; V$passes <- NA_integer_; V$stopped_by <- NA_character_; V$minutes <- NA_real_; V$loss <- NA_real_
    nll <- list(); mg <- list()
    for (i in seq_len(nrow(V))) {
      d <- file.path(info, paste0(dd, "_", set), V$name[i], "member0"); hf <- file.path(d, "history.json")
      if (!file.exists(hf)) next
      t <- paste(readLines(hf, warn = FALSE), collapse = ""); fin <- grepl("\"finished\": true", t, fixed = TRUE)
      V$status[i] <- if (fin) "finished" else "not finished"; V$best_epoch[i] <- as.integer(get(t, "best_epoch")); V$stopped_by[i] <- get(t, "stopped_by")
      V$passes[i] <- length(gregexpr("\\[[0-9]+, [-0-9.e+]+, [-0-9.e+]+\\]", t)[[1]]); V$minutes[i] <- as.numeric(get(t, "seconds")) / 60
      if (!fin) next
      x <- rd(file.path(d, "check_nll.txt")); m <- rd(file.path(d, "check_marg_nll.txt"))
      if (is.null(x) || is.null(m) || nrow(x) != n || nrow(m) != n) { V$status[i] <- "result files wrong"; next }
      nll[[V$name[i]]] <- x[, 1]; mg[[V$name[i]]] <- m; V$loss[i] <- mean(x[, 1])
    }
    ok <- V$status == "finished"
    cat(sprintf("%s %s: %d variants listed, %d finished, %d not finished or missing\n", dd, set, nrow(V), sum(ok), sum(!ok)))
    if (any(!ok)) cat("   not finished or missing:", paste(head(V$name[!ok], 8), collapse = ", "), if (sum(!ok) > 8) sprintf(", ... (%d in all; list: %s)", sum(!ok), file.path(info, sprintf("info_missing_%s_%s.txt", dd, set))) else "", "\n")
    if (any(!ok)) writeLines(paste(V$name[!ok], V$status[!ok]), file.path(info, sprintf("info_missing_%s_%s.txt", dd, set)))
    if (!any(ok)) next
    NL <- do.call(cbind, nll); fv <- V$name[ok]
    bn <- intersect(V$name[ok & V$kind == "all"], colnames(NL)); base <- if (length(bn)) rowMeans(NL[, bn, drop = FALSE]) else rep(NA_real_, n)
    seed_sd <- if (length(bn) > 1) sd(colMeans(NL[, bn, drop = FALSE])) else NA_real_
    V$rise <- NA_real_; V$se <- NA_real_
    for (nm in fv) { dlt <- NL[, nm] - base; V$rise[V$name == nm] <- mean(dlt); V$se[V$name == nm] <- sd(dlt) / sqrt(n) }
    bt <- sapply(tipc, function(k) { w <- which(tc == k); if (length(w)) colMeans(NL[w, , drop = FALSE]) else rep(NA_real_, ncol(NL)) })     # variants x classes
    if (is.null(dim(bt))) bt <- matrix(bt, nrow = ncol(NL), dimnames = list(colnames(NL), tipc))
    for (k in seq_along(tipc)) V[[paste0("loss_", tipc[k])]] <- bt[match(V$name, rownames(bt)), k]
    marg_mean <- t(sapply(fv, function(nm) colMeans(mg[[nm]]))); colnames(marg_mean) <- prior_par
    marg_by_tips <- array(NA_real_, c(length(fv), length(tipc), 7), dimnames = list(fv, tipc, prior_par))
    for (nm in fv) for (k in seq_along(tipc)) { w <- which(tc == k); if (length(w)) marg_by_tips[nm, k, ] <- colMeans(mg[[nm]][w, , drop = FALSE]) }
    out$sets[[set]] <- list(variants = V, nll = NL, marg_mean = marg_mean, marg_by_tips = marg_by_tips, base = base, seed_sd = seed_sd, cols = cols)
    tb <- V[ok, c("name", "kind", "n_inputs", "passes", "stopped_by", "minutes", "loss", "rise", "se")]
    tb <- tb[order(tb$rise), ]; write.csv(tb, file.path(info, sprintf("info_table_%s_%s.csv", dd, set)), row.names = FALSE)
    cat(sprintf("   base loss %.4f (%d seeds), chance variation of the mean loss between seeds (sd) %s\n", mean(base), length(bn), if (is.na(seed_sd)) "not available" else sprintf("%.4f", seed_sd)))
    top <- tb[tb$kind %in% c("drop_family", "drop_combo", "drop_number"), ]; top <- top[order(-top$rise), ]
    cat("   largest rises of the loss when the numbers are left out (nats):\n"); print(format(head(top[, c("name", "n_inputs", "rise", "se")], 12), digits = 3), row.names = FALSE)
  }
  if (length(out$sets)) { saveRDS(out, file.path(info, paste0("info_", dd, ".rds"))); nfound <- nfound + 1; cat("written:", file.path(info, paste0("info_", dd, ".rds")), "\n") }
}
if (nfound == 0) stop("no results found: the variants have not finished yet (squeue --me), or the paths are wrong")
