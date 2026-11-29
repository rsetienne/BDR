# Tables (markdown) and figures of the VERSION 4 run (networks with missing species) from the validation results.
#   Rscript report_prod.R <output folder> <val_species_val.rds> <val_population_val.rds> <run folder>
# A model whose validation file is missing is left out (the report of the other model is still made).
a <- commandArgs(TRUE); out <- a[1]; dir.create(out, showWarnings = FALSE, recursive = TRUE); run <- a[4]
V <- list(); for (k in 1:2) if (file.exists(a[k + 1])) V[[c("species", "population")[k]]] <- readRDS(a[k + 1])
if (!length(V)) stop("no validation results found"); dds <- names(V)
col <- c(species = "#2a78d6", population = "#eb6834"); col3 <- "#8a8984"; ink <- "#0b0b0b"; ink2 <- "#52514e"
pn <- c("rate1", "rate2", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
label <- function(dd) if (dd == "species") c("completion rate (lambda_0)", "subdivision rate (lambda_s)", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K") else c("completion rate (lambda)", "subdivision rate (lambda_s0)", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
short <- c("completion rate", "subdivision rate", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
fmt <- function(x, d = 3) formatC(x, digits = d, format = "f"); md <- character(0); add <- function(...) md <<- c(md, paste0(...))
tbl <- function(df) { add("| ", paste(names(df), collapse = " | "), " |"); add("|", paste(rep("---", ncol(df)), collapse = "|"), "|"); for (i in seq_len(nrow(df))) add("| ", paste(df[i, ], collapse = " | "), " |"); add("") }
add("# BDR_NN version 4 (networks with missing species): validation\n")
add("Words: the **sampling fraction** of a network is the share of the extant species of the clade that is in the network (tips / extant species). The **loss** is minus the natural logarithm of the posterior density at the true parameters (lower is better). **Coverage** of the 90% interval is the share of networks whose central 90% posterior interval contains the true value (0.90 for a correct posterior). The **error** of K is the mean of log10(posterior median / true K). Version 3 is the published model, used on the same networks as if they were complete (69 inputs; the missing species are ignored).\n")
## training summary (from the history.json of every member; plain text search, no JSON package needed)
add("## Training of the members\n")
get <- function(txt, key) { m <- regmatches(txt, regexpr(paste0("\"", key, "\": *\"?[-0-9.e A-Za-z]+"), txt)); if (length(m)) sub(paste0("\"", key, "\": *\"?"), "", m) else NA }
rows <- list()
for (dd in dds) for (d in list.files(file.path(run, paste0("models_", dd)), "^member[0-9]+$", full.names = TRUE)) { f <- file.path(d, "history.json"); if (!file.exists(f)) next; t <- paste(readLines(f, warn = FALSE), collapse = "")
  np <- length(gregexpr("\\[[0-9]+, ", t)[[1]])
  rows[[length(rows) + 1]] <- data.frame(model = dd, member = sub("member", "", basename(d)), passes = np, `best pass` = get(t, "best_epoch"), `stopped by` = get(t, "stopped_by"),
                                         `check-set loss` = fmt(as.numeric(get(t, "check_nll_z")), 3), hours = fmt(as.numeric(get(t, "seconds")) / 3600, 2), check.names = FALSE) }
if (length(rows)) tbl(do.call(rbind, rows))
## by sampling fraction, version 4 against version 3
for (dd in dds) { v <- V[[dd]]; f4 <- v$by_fraction; grp <- unique(f4$group); has3 <- !is.null(v$v3)
  add("## ", dd, " model: by sampling fraction (", format(v$n, big.mark = ","), " held-out networks; version 4 trained on ", format(v$ntrain, big.mark = ","), " networks)\n")
  rr <- lapply(grp, function(k) { z <- f4[f4$group == k, ]; r <- data.frame(`sampling fraction` = k, n = z$n[1], `loss v4` = fmt(v$loss_by_fraction[[k]], 2), `coverage 90% K v4` = fmt(z$cov90[7], 3),
           `coverage 90% other six v4` = sprintf("%.3f-%.3f", min(z$cov90[1:6]), max(z$cov90[1:6])), `error K v4` = sprintf("%+.3f", z$bias_log10[7]), `abs error K v4` = fmt(z$MAE_log10[7], 3), check.names = FALSE)
    if (has3) { y <- v$v3$by_fraction; y <- y[y$group == k, ]
      r <- cbind(r, data.frame(`loss v3` = fmt(v$v3$loss_by_fraction[[k]], 2), `coverage 90% K v3` = fmt(y$cov90[7], 3), `coverage 90% other six v3` = sprintf("%.3f-%.3f", min(y$cov90[1:6]), max(y$cov90[1:6])),
                               `error K v3` = sprintf("%+.3f", y$bias_log10[7]), check.names = FALSE)) }
    r })
  tbl(do.call(rbind, rr))
  if (has3) { p <- v$v3$paired; add("**Loss of version 4 minus version 3 on the same networks** (negative: version 4 better; se = standard error of the mean of the paired differences):\n")
    tbl(data.frame(`sampling fraction` = p$group, n = p$n, `mean difference` = sprintf("%+.3f", p$diff_v4_minus_v3), se = fmt(p$se, 3), `median difference` = sprintf("%+.3f", p$median_diff),
                   `share of networks where v4 is better` = fmt(p$share_v4_better, 3), check.names = FALSE)) }
}
## overall and by tips / class (version 4)
for (dd in dds) { v <- V[[dd]]; o <- v$overall
  add("## ", dd, " model, version 4: accuracy and coverage on all held-out networks\n")
  tbl(data.frame(parameter = label(dd), `mean abs error (log10)` = fmt(o$MAE_log10, 2), `relative width of 90% interval` = fmt(o$rel_width90, 2), `coverage 50%` = fmt(o$cov50, 3), `80%` = fmt(o$cov80, 3), `90%` = fmt(o$cov90, 3), `95%` = fmt(o$cov95, 3), `rank chi-square` = fmt(v$rank_chisq, 1), check.names = FALSE))
  add("Held-out loss: ensemble ", fmt(v$loss, 3), ", members ", paste(fmt(v$loss_members, 3), collapse = ", "), ". Warnings of BDR_NN on these networks: distance ", fmt(100 * v$warn_rate[["mahal"]], 2), "%, outside range ", fmt(100 * v$warn_rate[["outside_range"]], 2),
      "%, more than 1% of the draws outside the prior region ", fmt(100 * v$warn_rate[["share_outside_above_1pct"]], 2), "%. Posterior time ", fmt(v$secs_posterior, 0), " s.\n")
  for (what in c("by_tips", "by_class")) { g <- v[[what]]; add("### ", dd, " model, version 4: ", if (what == "by_class") "by class of the network" else "by number of tips", " (error in log10 / relative width of the 90% interval; loss)\n")
    grp <- unique(g$group); ls <- if (what == "by_tips") v$loss_by_tips else v$loss_by_class
    tbl(do.call(rbind, lapply(grp, function(k) { z <- g[g$group == k, ]; data.frame(group = k, n = z$n[1], loss = fmt(ls[[k]], 2), `coverage 90%: min-max` = sprintf("%.2f-%.2f", min(z$cov90), max(z$cov90)),
         `error / width` = paste(sprintf("%.2f / %.2f", z$MAE_log10, z$rel_width90), collapse = "; "), check.names = FALSE) })))
    add("(parameter order: ", paste(label(dd), collapse = ", "), ")\n") }
  if (!is.null(v$v3) && !is.null(v$by_tips_complete)) { g4 <- v$by_tips_complete; g3 <- v$v3$by_tips_complete
    add("### ", dd, " model: complete networks only, by number of tips: coverage of the 90% interval of K and mean absolute error of K (log10), version 4 / version 3\n")
    tbl(do.call(rbind, lapply(unique(g4$group), function(k) { z4 <- g4[g4$group == k, ]; z3 <- g3[g3$group == k, ]
      data.frame(tips = k, n = z4$n[1], `coverage 90% K` = sprintf("%.3f / %.3f", z4$cov90[7], z3$cov90[7]), `abs error K` = sprintf("%.3f / %.3f", z4$MAE_log10[7], z3$MAE_log10[7]),
                 `coverage 90% other six (min-max)` = sprintf("%.2f-%.2f / %.2f-%.2f", min(z4$cov90[1:6]), max(z4$cov90[1:6]), min(z3$cov90[1:6]), max(z3$cov90[1:6])), check.names = FALSE) }))) }
}
writeLines(md, file.path(out, "production_tables.md"))
## figures
png_ <- function(f, w, h) grDevices::png(file.path(out, f), width = w, height = h, res = 110, bg = "#fcfcfb")
par_ <- function(...) graphics::par(col = ink, col.axis = ink2, col.lab = ink2, col.main = ink, fg = ink2, ...)
png_("fig_coverage_by_fraction.png", 1500, 330 * length(dds) + 60); par_(mfrow = c(length(dds), 7), mar = c(5.5, 3, 2.5, 0.5), oma = c(0, 0, 2, 0))
for (dd in dds) { v <- V[[dd]]; grp <- unique(v$by_fraction$group)
  for (j in 1:7) { c4 <- sapply(grp, function(k) v$by_fraction$cov90[v$by_fraction$group == k][j]); c3 <- if (!is.null(v$v3)) sapply(grp, function(k) v$v3$by_fraction$cov90[v$v3$by_fraction$group == k][j]) else NULL
    m <- rbind(c4, c3); barplot(m, beside = TRUE, col = c(col[dd], col3)[seq_len(nrow(m))], border = "#fcfcfb", ylim = c(0, 1), main = paste(dd, short[j], sep = ": "), names.arg = grp, las = 2, cex.names = 0.7, cex.main = 0.9)
    abline(h = 0.9, lty = 2, col = ink2)
    if (j == 1) legend("bottomleft", c("version 4", if (!is.null(c3)) "version 3"), fill = c(col[dd], col3)[seq_len(nrow(m))], border = NA, bty = "n", text.col = ink2, cex = 0.8, bg = "#fcfcfb") } }
mtext("coverage of the 90% interval by sampling fraction (dashed: 0.90)", side = 3, outer = TRUE, line = 0.3, col = ink2, cex = 0.85); invisible(dev.off())
png_("fig_ranks.png", 1500, 300 * length(dds)); par_(mfrow = c(length(dds), 7), mar = c(3, 3, 2.5, 0.5))
for (dd in dds) { v <- V[[dd]]; for (j in 1:7) { barplot(v$rank_hist[, j], col = col[dd], border = "#fcfcfb", space = 0.15, main = paste(dd, short[j], sep = ": "), cex.main = 0.9, ylim = c(0, max(1.6 * sum(v$rank_hist[, j]) / 10, 1.1 * max(v$rank_hist[, j]))), axes = j == 1); abline(h = sum(v$rank_hist[, j]) / 10, lty = 2, col = ink2) } }
invisible(dev.off())
png_("fig_truth_vs_median.png", 1500, 300 * length(dds)); par_(mfrow = c(length(dds), 7), mar = c(3.5, 3.5, 2.5, 0.5)); set.seed(1)
for (dd in dds) { v <- V[[dd]]; s <- sample(v$n, min(v$n, 3000))
  for (j in 1:7) { r <- range(c(v$truth[s, j], v$med[s, j])); plot(v$truth[s, j], v$med[s, j], pch = 16, cex = 0.35, col = adjustcolor(col[dd], 0.3), xlim = r, ylim = r, xlab = "", ylab = "", main = paste(dd, short[j], sep = ": "), cex.main = 0.9, bty = "n"); abline(0, 1, col = ink2) } }
mtext("version 4: true value (log10, x axis) against posterior median (log10, y axis)", side = 1, outer = TRUE, line = -1, col = ink2, cex = 0.8); invisible(dev.off())
cat("done:", paste(list.files(out), collapse = ", "), "\n")
