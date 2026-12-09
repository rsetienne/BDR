# Tables (markdown) and figures of the production run from the validation results.
#   Rscript report_prod.R <output folder> <val_species_val.rds> <val_population_val.rds> <run folder>
a <- commandArgs(TRUE); out <- a[1]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
V <- list(species = readRDS(a[2]), population = readRDS(a[3])); run <- a[4]; dds <- names(V)
col <- c(species = "#2a78d6", population = "#eb6834"); ink <- "#0b0b0b"; ink2 <- "#52514e"
pn <- c("rate1", "rate2", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
label <- function(dd) if (dd == "species") c("completion rate (lambda_0)", "subdivision rate (lambda_s)", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K") else c("completion rate (lambda)", "subdivision rate (lambda_s0)", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
short <- c("completion rate", "subdivision rate", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")      # short names for the panels of the figures
fmt <- function(x, d = 3) formatC(x, digits = d, format = "f"); md <- character(0); add <- function(...) md <<- c(md, paste0(...))
tbl <- function(df) { add("| ", paste(names(df), collapse = " | "), " |"); add("|", paste(rep("---", ncol(df)), collapse = "|"), "|"); for (i in seq_len(nrow(df))) add("| ", paste(df[i, ], collapse = " | "), " |"); add("") }
tipc <- c("8-15", "16-30", "31-60", "61-190", "191-1000")
## training summary (from the history.json of every member; plain text search, no JSON package needed)
add("### Training of the members\n")
get <- function(txt, key) { m <- regmatches(txt, regexpr(paste0("\"", key, "\": *\"?[-0-9.e A-Za-z]+"), txt)); sub(paste0("\"", key, "\": *\"?"), "", m) }
rows <- list()
for (dd in dds) for (d in list.files(file.path(run, paste0("models_", dd)), "^member[0-9]+$", full.names = TRUE)) { f <- file.path(d, "history.json"); if (!file.exists(f)) next; t <- paste(readLines(f, warn = FALSE), collapse = "")
  rows[[length(rows) + 1]] <- data.frame(model = dd, member = sub("member", "", basename(d)), `best pass` = get(t, "best_epoch"), `stopped by` = get(t, "stopped_by"), `check-set loss` = fmt(as.numeric(get(t, "check_nll_z")), 3), minutes = fmt(as.numeric(get(t, "seconds")) / 60, 1), check.names = FALSE) }
if (length(rows)) tbl(do.call(rbind, rows))
## overall
for (dd in dds) { v <- V[[dd]]; o <- v$overall
  add("### ", dd, " model, ", format(v$ntrain, big.mark = ",", scientific = FALSE), " training networks: accuracy and coverage on ", format(v$n, big.mark = ","), " held-out networks\n")
  tbl(data.frame(parameter = label(dd), `mean abs error (log10)` = fmt(o$MAE_log10, 2), `relative width of 90% interval` = fmt(o$rel_width90, 2), `coverage 50%` = fmt(o$cov50, 3), `80%` = fmt(o$cov80, 3), `90%` = fmt(o$cov90, 3), `95%` = fmt(o$cov95, 3), `rank chi-square` = fmt(v$rank_chisq, 1), check.names = FALSE))
  add("Held-out loss -log q(true z): ensemble ", fmt(v$loss, 3), ", mean of the members ", fmt(v$loss_members, 3), ". Warnings of BDR_NN on these networks: distance ", fmt(100 * v$warn_rate[["mahal"]], 2), "%, outside range ", fmt(100 * v$warn_rate[["outside_range"]], 2), "%. Posterior time ", fmt(v$secs_posterior, 0), " s.\n") }
## by tips and by class
for (dd in dds) { v <- V[[dd]]; lab <- label(dd)
  for (what in c("by_tips", "by_class")) { g <- v[[what]]; add("### ", dd, " model: ", if (what == "by_class") "by class of the network" else "by number of tips", " (error in log10 / relative width of the 90% interval; loss)\n")
    grp <- unique(g$group); ls <- if (what == "by_tips") v$loss_by_tips else v$loss_by_class
    tbl(do.call(rbind, lapply(grp, function(k) { z <- g[g$group == k, ]; data.frame(group = k, n = z$n[1], loss = fmt(ls[[k]], 2), `coverage 90%: min-max` = sprintf("%.2f-%.2f", min(z$cov90), max(z$cov90)),
         `error / width` = paste(sprintf("%.2f / %.2f", z$MAE_log10, z$rel_width90), collapse = "; "), check.names = FALSE) })))
    add("(parameter order: ", paste(lab, collapse = ", "), ")\n") } }
writeLines(md, file.path(out, "production_tables.md"))
## figures
png_ <- function(f, w, h) grDevices::png(file.path(out, f), width = w, height = h, res = 110, bg = "#fcfcfb")
par_ <- function(...) graphics::par(col = ink, col.axis = ink2, col.lab = ink2, col.main = ink, fg = ink2, ...)
png_("fig_ranks.png", 1500, 600); par_(mfrow = c(2, 7), mar = c(3, 3, 2.5, 0.5))
for (dd in dds) { v <- V[[dd]]; for (j in 1:7) { barplot(v$rank_hist[, j], col = col[dd], border = "#fcfcfb", space = 0.15, main = short[j], ylim = c(0, max(1.6 * sum(v$rank_hist[, j]) / 10, 1.1 * max(v$rank_hist[, j]))), axes = j == 1); abline(h = sum(v$rank_hist[, j]) / 10, lty = 2, col = ink2) } }
dev.off()
png_("fig_truth_vs_median.png", 1500, 600); par_(mfrow = c(2, 7), mar = c(3.5, 3.5, 2.5, 0.5)); set.seed(1)
for (dd in dds) { v <- V[[dd]]; s <- sample(v$n, min(v$n, 3000))
  for (j in 1:7) { r <- range(c(v$truth[s, j], v$med[s, j])); plot(v$truth[s, j], v$med[s, j], pch = 16, cex = 0.35, col = adjustcolor(col[dd], 0.3), xlim = r, ylim = r, xlab = "", ylab = "", main = short[j], bty = "n"); abline(0, 1, col = ink2) } }
mtext("true value (log10, x axis) against posterior median (log10, y axis)", side = 1, outer = TRUE, line = -1, col = ink2, cex = 0.8); dev.off()
png_("fig_width_by_tips.png", 1500, 520); par_(mfrow = c(1, 7), mar = c(6, 3, 3.5, 0.5), oma = c(0, 0, 1.5, 0))
for (j in 1:7) {
  m <- sapply(dds, function(dd) { g <- V[[dd]]$by_tips; g <- g[g$parameter == pn[j], ]; g$rel_width90[match(tipc, g$group)] }); rownames(m) <- tipc
  barplot(t(m), beside = TRUE, col = col, border = "#fcfcfb", ylim = c(0, max(1, 1.05 * max(m, na.rm = TRUE))), main = short[j], las = 2, names.arg = tipc, cex.names = 0.7)
  if (j == 1) legend("topleft", c("species", "population"), fill = col, border = NA, bty = "n", text.col = ink2, cex = 0.9) }
mtext("width of the 90% interval / width of the prior (log10 scale), by number of tips", side = 3, outer = TRUE, line = -1.2, col = ink2, cex = 0.8); dev.off()
cat("done:", paste(list.files(out), collapse = ", "), "\n")
