# Figures of the BDR_NN run with the lognormal prior (base graphics only: no packages needed except R itself).
#   Rscript plot_results.R <folder with the results> <output folder>
# The folder with the results is either the run folder on Habrok ($RUN, with val_<model>_val.rds, models_<model>/member*/history.json and info/info_<model>.rds)
# or the unpacked nn_<mode>_results.tar.gz on your own computer (val_<model>_val.rds, history_<model>_member*.json, info_<model>.rds).  Whatever is missing is skipped.
# Output: results_figures.pdf (all figures, one per page, landscape letter) and one PNG per figure.
# Every figure is drawn by its own function; if one fails, the message is printed and the others are still made.
# Colours: species model blue, population model orange (checked for colour-blind readers); the models are also told apart by labels and line types.
a <- commandArgs(TRUE); run <- a[1]; out <- a[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
dds <- c("species", "population")
ink <- "#0b0b0b"; ink2 <- "#52514e"; gridc <- "#dddcd8"; surf <- "#fcfcfb"; col <- c(species = "#2a78d6", population = "#eb6834")
tint <- function(x, a = 0.45) grDevices::adjustcolor(x, alpha.f = a)
pl <- c("completion rate", "subdivision rate", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
tipc <- c("8-15", "16-30", "31-60", "61-190", "191-1000")
retc <- c("none", "hidden only", "visible only", "visible and hidden")
bpar <- function(...) graphics::par(col = ink, col.axis = ink2, col.lab = ink2, col.main = ink, fg = ink2, las = 1, bg = surf, cex.axis = 0.8, cex.lab = 0.85, ...)
OMA <- c(6, 0, 2.2, 0)       # outer margins: 6 lines at the bottom for the caption
# title and caption are remembered by ttl() and cap() and drawn by draw_fig() after the plots (text in the outer margins needs a plot to exist)
.title <- ""; .cap <- character(0)
ttl <- function(txt) .title <<- txt
cap <- function(txt, width = 165) .cap <<- strwrap(txt, width)
draw_fig <- function(f) { .title <<- ""; .cap <<- character(0); f()
  if (nzchar(.title)) graphics::mtext(.title, side = 3, outer = TRUE, line = 0.4, adj = 0, at = 0.01, col = ink, cex = 1.05, font = 2)
  if (length(.cap)) graphics::mtext(.cap, side = 1, outer = TRUE, line = seq_along(.cap) - 0.5, adj = 0, at = 0.01, col = ink2, cex = 0.7) }
find1 <- function(...) { for (f in c(...)) if (file.exists(f)) return(f); NA_character_ }

## ---------------------------------------------------------------- read what exists
V <- list(); H <- list(); I <- list()
for (dd in dds) {
  f <- find1(file.path(run, paste0("val_", dd, "_val.rds"))); if (!is.na(f)) V[[dd]] <- readRDS(f)
  hf <- c(Sys.glob(file.path(run, paste0("models_", dd), "member*", "history.json")), Sys.glob(file.path(run, paste0("history_", dd, "_member*.json"))))
  hh <- lapply(hf, function(f) { t <- paste(readLines(f, warn = FALSE), collapse = ""); m <- regmatches(t, regexpr("\"history\": \\[\\[.*?\\]\\]", t, perl = TRUE)); if (!length(m)) return(NULL)
    x <- as.numeric(regmatches(m, gregexpr("-?[0-9]+\\.?[0-9]*(?:[eE][-+]?[0-9]+)?", m, perl = TRUE))[[1]]); be <- regmatches(t, regexpr("\"best_epoch\": *[0-9]+", t)); list(h = matrix(x, ncol = 3, byrow = TRUE), best = if (length(be)) as.integer(sub(".*: *", "", be)) else NA) })
  hh <- Filter(Negate(is.null), hh); if (length(hh)) H[[dd]] <- hh
  f <- find1(file.path(run, "info", paste0("info_", dd, ".rds")), file.path(run, paste0("info_", dd, ".rds"))); if (!is.na(f)) I[[dd]] <- readRDS(f)
}
cat("found: validation for", paste(names(V), collapse = ", "), "| training histories for", paste(names(H), collapse = ", "), "| information analysis for", paste(names(I), collapse = ", "), "\n")
if (!length(V) && !length(H) && !length(I)) stop("nothing to plot in ", run)

## ---------------------------------------------------------------- the 69 numbers in their families (same order as make_variants.py)
FAM <- list(size = 0, retcounts = 1:6, branching = 7:18, ltt = 19:38, term = 39:45, inter = 46:52, hybage = 53:58, intage = 59:61, hpar = 62:65, hchild = 66:68)
FAMLAB <- c(size = "size (1)", retcounts = "reticulation counts (6)", branching = "branching times (12)", ltt = "lineages through time (20)", term = "terminal branches (7)", inter = "internal branches (7)",
            hybage = "hybridization ages (6)", intage = "introgression ages (3)", hpar = "parent branches of hybrids (4)", hchild = "descendants of hybrids (3)")
COMBOLAB <- c(timing = "branching + lineages through time (32)", branchlen = "terminal + internal branches (14)", allret = "all hybridization numbers (22)")
famlab <- function(nm) { k <- sub("^(drop|only)_", "", nm); pre <- sub("_.*$", "", nm); l <- ifelse(k %in% names(FAMLAB), FAMLAB[k], ifelse(k %in% names(COMBOLAB), COMBOLAB[k], k)); ifelse(pre == "only", paste("only", l), paste("without", l)) }
famof <- function(nm) { k <- sub("^(drop|only|size_plus)_", "", nm)
  if (k == "logS") "size" else if (k %in% c("n_h", "n_i", "frac_h", "frac_i", "has_h", "has_i")) "retcounts" else if (grepl("^sub_q", k)) "branching" else if (grepl("^ltt[0-9]+$", k)) "ltt" else if (grepl("^term_", k)) "term"
  else if (grepl("^inter_", k)) "inter" else if (grepl("^hyb_age_", k)) "hybage" else if (grepl("^int_age_", k)) "intage" else if (grepl("^hpar_", k)) "hpar" else if (grepl("^hchild_", k)) "hchild" else NA_character_ }

## ---------------------------------------------------------------- drawing helpers
# horizontal bars or lollipops, the first element on top; band = c(-w, w) grey band for chance variation; group = vector for alternating background stripes
hbars <- function(vals, labs, color, se = NULL, band = NULL, xlim = NULL, xlab = "", lolli = FALSE, group = NULL, cex.lab = 0.8, main = "", zero_line = TRUE) {
  n <- length(vals); y <- rev(seq_len(n)); rngv <- c(vals - 1.96 * (if (is.null(se)) 0 else se), vals + 1.96 * (if (is.null(se)) 0 else se), 0, band)
  if (is.null(xlim)) xlim <- range(rngv, na.rm = TRUE) + c(-0.02, 0.02) * diff(range(rngv, na.rm = TRUE))
  graphics::plot(NA, xlim = xlim, ylim = c(0.4, n + 0.6), yaxt = "n", xlab = xlab, ylab = "", bty = "n", main = main, adj = 0, font.main = 1, cex.main = 0.95)
  if (!is.null(group)) { r <- rle(as.character(group)); e <- cumsum(r$lengths); s <- e - r$lengths + 1; for (i in seq_along(e)) if (i %% 2 == 1) graphics::rect(xlim[1] - diff(xlim), n - e[i] + 0.5, xlim[2] + diff(xlim), n - s[i] + 1.5, col = "#f0efec", border = NA) }
  gx <- pretty(xlim); graphics::abline(v = gx, col = gridc, lwd = 0.6)
  if (!is.null(band) && all(is.finite(band))) graphics::rect(band[1], 0.4, band[2], n + 0.6, col = tint(ink2, 0.18), border = NA)
  if (zero_line) graphics::abline(v = 0, col = ink2, lwd = 0.8)
  if (lolli) { graphics::segments(0, y, vals, y, col = tint(color, 0.7), lwd = 1.4); graphics::points(vals, y, pch = 16, cex = 0.75, col = color) } else graphics::rect(0, y - 0.34, vals, y + 0.34, col = color, border = NA)
  if (!is.null(se)) graphics::segments(vals - 1.96 * se, y, vals + 1.96 * se, y, col = ink, lwd = 1)
  graphics::axis(2, at = y, labels = labs, tick = FALSE, cex.axis = cex.lab, las = 1, line = -0.5)
}
hasv <- function(dd, set) !is.null(I[[dd]]$sets[[set]])
fin <- function(s) { v <- s$variants; v[v$status == "finished", , drop = FALSE] }
nice_n <- function(x) format(x, big.mark = ",", scientific = FALSE)

## ================================================================ FIGURES: training and validation
figs <- list()
if (length(H)) figs[["01_training_curves"]] <- function() {
  # Single passes can have a loss that is hundreds or millions of nats (a few extreme networks in one batch): such passes are not drawn but marked by a triangle on the top edge,
  # so that the curves stay readable.  Top row: all passes.  Bottom row: from pass 30, only the part of the vertical axis where the validation loss lives.
  bpar(mfrow = c(2, length(H)), mar = c(4.2, 4.2, 2.5, 1), oma = OMA); ttl("Training of the ensemble members")
  mx <- sapply(H, function(hh) max(unlist(lapply(hh, function(m) m$h[, 2])), na.rm = TRUE))
  for (zoom in c(FALSE, TRUE)) for (dd in names(H)) { hh <- H[[dd]]; lo <- min(unlist(lapply(hh, function(m) m$h[, 3])), na.rm = TRUE)
    x0 <- if (zoom) 30 else 1; xr <- c(x0, max(sapply(hh, function(m) nrow(m$h))))
    top <- if (zoom) lo + 0.45 else max(sapply(hh, function(m) m$h[min(5, nrow(m$h)), 3])) + 0.1; yr <- c(lo - 0.02, top)
    graphics::plot(NA, xlim = xr, ylim = yr, xlab = "pass over the training networks", ylab = "loss (standardized scale, nats)", main = paste0(dd, " model: ", length(hh), " member(s)", if (zoom) ", from pass 30 on" else ""), adj = 0, font.main = 1, cex.main = 0.95, bty = "n", xaxt = "n")
    graphics::axis(1, at = unique(round(pretty(xr)))); graphics::abline(h = pretty(yr), col = gridc, lwd = 0.6)
    for (m in hh) { s <- m$h[, 1] >= x0; px <- m$h[s, 1]; tr <- m$h[s, 2]; va <- m$h[s, 3]; trp <- ifelse(tr > top, NA, tr); vap <- ifelse(va > top, NA, va)
      graphics::lines(px, trp, col = tint(col[dd], 0.5), lty = 2); graphics::lines(px, vap, col = col[dd], lwd = 1.6)
      if (any(tr > top, na.rm = TRUE)) graphics::points(px[which(tr > top)], rep(top, sum(tr > top, na.rm = TRUE)), pch = 2, cex = 0.55, col = tint(col[dd], 0.5))
      if (any(va > top, na.rm = TRUE)) graphics::points(px[which(va > top)], rep(top, sum(va > top, na.rm = TRUE)), pch = 17, cex = 0.7, col = col[dd])
      if (is.finite(m$best) && m$best >= x0) graphics::points(m$best, m$h[m$best, 3], pch = 16, cex = 0.8, col = ink) }
    if (!zoom) graphics::legend("bottomleft", c("validation (solid)", "training (dashed)", "best pass (dot)", "pass above the plot (triangle)"), lty = c(1, 2, NA, NA), pch = c(NA, NA, 16, 2), col = c(col[dd], tint(col[dd], 0.5), ink, ink2), bty = "n", cex = 0.75, text.col = ink2) }
  gh <- unlist(lapply(H, function(hh) sapply(hh, function(m) { n <- nrow(m$h); min(m$h[seq_len(n %/% 2), 3], na.rm = TRUE) - min(m$h[, 3], na.rm = TRUE) })))
  np <- max(unlist(lapply(H, function(hh) sapply(hh, function(m) nrow(m$h)))))
  cap(paste0("The learning rate falls in a straight line to zero over the planned number of passes (", np, "), so the last passes matter: from the first half of the training to its end, the best validation loss of a member fell by ",
    sprintf("%.2f to %.2f", min(gh), max(gh)), " nats (standardized scale). ",
    "A pass whose loss lies above the plotted range is shown by a triangle on the top edge (open: training, filled: validation). The training loss of single passes is sometimes enormous (highest: ",
    paste0(names(mx), " ", format(round(mx), big.mark = ","), collapse = ", "), " nats) because a few extreme networks in one batch dominate the mean; the weights kept are those of the best validation pass."))
}
if (length(V)) {
  figs[["02_coverage"]] <- function() {
    bpar(mfrow = c(2, 4), mar = c(4, 4, 2.2, 0.8), oma = OMA); ttl("Do the credible intervals contain the true value as often as they should?")
    lv <- c(0.5, 0.8, 0.9, 0.95)
    for (j in 1:7) { graphics::plot(NA, xlim = c(0.45, 1), ylim = c(0.45, 1), xlab = "nominal level", ylab = "observed fraction inside", main = pl[j], adj = 0, font.main = 1, bty = "n")
      for (dd in names(V)) { n <- V[[dd]]$n; graphics::polygon(c(seq(0.45, 1, 0.01), rev(seq(0.45, 1, 0.01))), c(seq(0.45, 1, 0.01) + 1.96 * sqrt(seq(0.45, 1, 0.01) * (1 - seq(0.45, 1, 0.01)) / n), rev(seq(0.45, 1, 0.01) - 1.96 * sqrt(seq(0.45, 1, 0.01) * (1 - seq(0.45, 1, 0.01)) / n))), col = tint(ink2, 0.12), border = NA); break }
      graphics::abline(0, 1, col = ink2, lty = 2)
      for (dd in names(V)) { o <- V[[dd]]$overall; y <- unlist(o[j, c("cov50", "cov80", "cov90", "cov95")]); graphics::lines(lv, y, col = col[dd], lwd = 1.6, type = "b", pch = 16, cex = 0.7) } }
    graphics::plot.new(); graphics::legend("center", c(names(V), "perfect calibration"), col = c(col[names(V)], ink2), lty = c(rep(1, length(V)), 2), pch = c(rep(16, length(V)), NA), bty = "n", cex = 1.05, text.col = ink)
    cap("Points on the dashed diagonal mean perfect calibration. The grey band is the range that chance alone gives with this number of held-out networks (95%). Points below the diagonal: intervals too narrow (overconfident); above: too wide.")
  }
  figs[["03_ranks"]] <- function() {
    bpar(mfrow = c(length(V), 7), mar = c(3, 3, 2.4, 0.4), oma = OMA); ttl("Rank of the true value among the posterior draws (flat = calibrated)"); ymx <- max(unlist(lapply(V, function(v) v$rank_hist))) * 1.08   # the same vertical scale in every panel, so that the panels can be compared
    for (dd in names(V)) for (j in 1:7) { h <- V[[dd]]$rank_hist[, j]; e <- sum(h) / 10; w <- 1.96 * sqrt(sum(h) * 0.1 * 0.9); yl <- c(0, ymx)
      graphics::plot(NA, xlim = c(0, 10), ylim = yl, xlab = "", ylab = "", main = paste0(if (j == 1) paste0(dd, ": ") else "", pl[j]), adj = 0, font.main = 1, cex.main = 0.8, bty = "n", xaxt = "n", yaxt = if (j == 1) "s" else "n")
      graphics::rect(0, e - w, 10, e + w, col = tint(ink2, 0.15), border = NA); graphics::rect(0:9 + 0.08, 0, 1:10 - 0.08, h, col = col[dd], border = NA); graphics::abline(h = e, lty = 2, col = ink2) }
    cap("Ten equal bins of the rank of the true value among the posterior draws; the same vertical scale in every panel. Hump in the middle: intervals too wide; U shape: too narrow; slope: biased. The grey band is the range that chance gives for a flat histogram.")
  }
  figs[["04_truth_vs_median"]] <- function() {
    bpar(mfrow = c(length(V), 7), mar = c(3.2, 3.2, 2.4, 0.4), oma = OMA); ttl("True value against posterior median (log10 scale)"); set.seed(1)
    for (dd in names(V)) { v <- V[[dd]]; s <- sample(v$n, min(v$n, 3000)); for (j in 1:7) { r <- range(c(v$truth[s, j], v$med[s, j]))
      graphics::plot(v$truth[s, j], v$med[s, j], pch = 16, cex = 0.3, col = tint(col[dd], 0.3), xlim = r, ylim = r, xlab = "", ylab = "", main = paste0(if (j == 1) paste0(dd, ": ") else "", pl[j]), adj = 0, font.main = 1, cex.main = 0.8, bty = "n"); graphics::abline(0, 1, col = ink2) } }
    cap("x axis: true value of the simulated network; y axis: median of the posterior (both log10). 3,000 held-out networks per model. Points on the line are recovered exactly; a flat cloud means the data say little about the parameter.")
  }
  bytips <- function(field, ylab, title, caption, ylim = NULL, hline = NULL) function() {
    bpar(mfrow = c(2, 4), mar = c(4.2, 4, 2.2, 0.8), oma = OMA); ttl(title)
    caption <- paste(caption, "Each panel has its own vertical scale.")
    for (j in 1:7) { yy <- lapply(names(V), function(dd) { g <- V[[dd]]$by_tips; g <- g[g$parameter == V[[dd]]$par[j], ]; g[[field]][match(tipc, g$group)] }); names(yy) <- names(V)
      yl <- if (is.null(ylim)) range(unlist(yy), na.rm = TRUE) else ylim; graphics::plot(NA, xlim = c(0.8, 5.2), ylim = yl, xaxt = "n", xlab = "number of tips", ylab = ylab, main = pl[j], adj = 0, font.main = 1, bty = "n"); graphics::axis(1, 1:5, tipc, cex.axis = 0.7, tick = FALSE)
      graphics::abline(h = pretty(yl), col = gridc, lwd = 0.6); if (!is.null(hline)) graphics::abline(h = hline, lty = 2, col = ink2)
      for (dd in names(V)) graphics::lines(1:5, yy[[dd]], col = col[dd], lwd = 1.6, type = "b", pch = 16, cex = 0.7) }
    graphics::plot.new(); graphics::legend("center", names(V), col = col[names(V)], lty = 1, pch = 16, bty = "n", cex = 1.05, text.col = ink); cap(caption)
  }
  figs[["05_error_by_tips"]] <- bytips("MAE_log10", "mean absolute error (log10)", "Accuracy by number of tips: mean absolute error of the posterior median (log10)", "Lower is better. An error of 0.3 means the estimate is typically a factor 2 (10^0.3) away from the truth. For comparison: the central 95% interval of the prior is 2 to 4 log10 units wide, depending on the parameter.")
  figs[["06_width_by_tips"]] <- bytips("rel_width90", "relative width of the 90% interval", "Precision by number of tips: width of the 90% interval relative to the central 95% interval of the prior", "Lower is more informative. 1 would mean that the data narrow the parameter down no more than the prior does (a 90% interval of the prior itself has width 0.84 on this scale).", hline = 0.84)
  figs[["07_coverage_by_tips"]] <- bytips("cov90", "observed fraction inside the 90% interval", "Calibration by number of tips: coverage of the 90% interval", "The dashed line is the nominal 0.90. Below it: the interval is too narrow for this group of networks.", ylim = c(0.7, 1), hline = 0.9)
  figs[["08_loss_by_group"]] <- function() {
    bpar(mfrow = c(1, 2), mar = c(6, 4.5, 2.6, 1), oma = OMA); ttl("Held-out loss -log q(true z) by group of networks (lower is better)")
    yl <- c(min(unlist(lapply(V, function(v) c(v$loss_by_tips, v$loss_by_class))), na.rm = TRUE) - 1, max(unlist(lapply(V, function(v) c(v$loss_by_tips, v$loss_by_class))), na.rm = TRUE) + 0.5)
    for (what in c("tips", "class")) { lv <- if (what == "tips") tipc else retc; m <- sapply(names(V), function(dd) { l <- if (what == "tips") V[[dd]]$loss_by_tips else V[[dd]]$loss_by_class; l[match(lv, names(l))] })
      bp <- graphics::barplot(t(m), beside = TRUE, col = col[names(V)], border = NA, names.arg = lv, ylim = c(0, max(m, na.rm = TRUE) * 1.15), main = if (what == "tips") "by number of tips" else "by reticulation class", adj = 0, font.main = 1, cex.names = 0.8, ylab = "mean loss (nats)", las = 2)
      graphics::legend("topright", names(V), fill = col[names(V)], border = NA, bty = "n", cex = 0.9, text.col = ink2) }
    cap("The loss of a network is -log of the posterior density at the true value (natural scale of z = ln parameter). It cannot be compared with the loss of the earlier models: the prior, and therefore the scale of z, is different. Compare errors and coverage instead.")
  }
  figs[["09_reticulation_by_class"]] <- function() {
    bpar(mfrow = c(length(V), 2), mar = c(5.6, 4.2, 2.4, 0.8), oma = OMA); ttl("Reticulation rates: error of the posterior median by reticulation class of the network (log10)")
    for (dd in names(V)) for (j in 5:6) { v <- V[[dd]]; e <- v$med[, j] - v$truth[, j]; cl <- factor(v$class, levels = retc); k <- table(cl); lv <- names(k)[k > 0]
      graphics::boxplot(split(e, factor(cl, levels = lv)), outline = FALSE, col = tint(col[dd], 0.5), border = col[dd], xlab = "", ylab = "median - truth (log10)", main = "", las = 2, cex.axis = 0.75, names = paste0(lv, "\n(n=", as.integer(k[lv]), ")"), boxwex = 0.6); graphics::title(main = paste0(dd, ": ", pl[j]), adj = 0, font.main = 1, cex.main = 0.95); graphics::abline(h = 0, col = ink2, lty = 2) }
    cap("Classes: none = no hybridization or introgression event in the history; hidden only = events happened but none is visible in the tree; visible only; visible and hidden. Boxes: middle half of the errors; whiskers without outliers. A box above zero means the model overestimates the rate in that class.")
  }
}
## ================================================================ FIGURES: information analysis
Idd <- names(I)
if (length(Idd) && any(sapply(Idd, hasv, set = "families"))) {
  Fdd <- Idd[sapply(Idd, hasv, set = "families")]
  figs[["10_info_families_left_out"]] <- function() {
    bpar(mfrow = c(1, length(Fdd)), mar = c(4.5, 19.5, 2.6, 1), oma = OMA); ttl("Which families of numbers matter: loss when a family is left out and the network is trained again")
    xr <- range(unlist(lapply(Fdd, function(dd) { v <- fin(I[[dd]]$sets$families); v <- v[v$kind %in% c("drop_family", "drop_combo"), ]; c(v$rise - 1.96 * v$se, v$rise + 1.96 * v$se) })), 0, na.rm = TRUE)
    for (dd in Fdd) { s <- I[[dd]]$sets$families; v <- fin(s); v <- v[v$kind %in% c("drop_family", "drop_combo"), ]; v <- v[order(-v$rise), ]; sd2 <- if (is.finite(s$seed_sd)) 2 * s$seed_sd else NA
      hbars(v$rise, famlab(v$name), ifelse(v$kind == "drop_combo", tint(col[dd], 0.45), col[dd]), se = v$se, band = if (is.na(sd2)) NULL else c(-sd2, sd2), xlim = xr, xlab = "rise of loss (nats)", main = paste0(dd, " model")) }
    cap("Bar: how much worse the loss of the held-out networks gets when these numbers are not given to the network (mean over check networks, compared with the network that gets all 69 numbers; mean of the seeds). Black line: 95% range of the difference over the check networks. Grey band: 2 standard deviations of the mean loss between independent trainings with all 69 numbers (chance variation of training). Pale bars: several families left out together. A family can look unimportant because another family carries the same information: compare with the pale bars and the next figure.")
  }
  figs[["11_info_families_alone"]] <- function() {
    bpar(mfrow = c(1, length(Fdd)), mar = c(4.5, 15.5, 2.6, 1), oma = OMA); ttl("What a family can do alone: loss when the network gets ONLY this family")
    xr <- range(unlist(lapply(Fdd, function(dd) { v <- fin(I[[dd]]$sets$families); v <- v[v$kind == "only_family", ]; c(v$rise, 0) })), na.rm = TRUE)
    for (dd in Fdd) { v <- fin(I[[dd]]$sets$families); v <- v[v$kind == "only_family", ]; v <- v[order(v$rise), ]
      if (!nrow(v)) { graphics::plot.new(); next }
      hbars(v$rise, famlab(v$name), col[dd], xlim = xr, xlab = "rise of loss vs all 69 (nats)", main = paste0(dd, " model")) }
    cap("The smaller the bar, the more the family tells by itself. 'Only size' is the reference for no information beyond the number of tips; everything that is clearly shorter than that bar adds information on top of the size.")
  }
  figs[["12_info_family_by_parameter"]] <- function() {
    bpar(mfrow = c(length(Fdd), 1), mar = c(1.5, 15.5, 4.4, 1), oma = OMA); ttl("Which parameter loses its information when a family is left out (rise of the marginal loss, nats)")
    fam <- names(FAM); mx <- 0
    Ms <- lapply(Fdd, function(dd) { s <- I[[dd]]$sets$families; bm <- apply(s$marg_mean[grepl("^all_s", rownames(s$marg_mean)), , drop = FALSE], 2, function(x) mean(x[is.finite(x)])); nm <- paste0("drop_", fam); ok <- nm %in% rownames(s$marg_mean); M <- matrix(NA_real_, length(fam), 7, dimnames = list(fam, I[[dd]]$par)); M[ok, ] <- sweep(s$marg_mean[nm[ok], , drop = FALSE], 2, bm); M }); names(Ms) <- Fdd
    mx <- max(unlist(Ms), 0.05, na.rm = TRUE); ramp <- grDevices::colorRamp(c("#f4f8fd", "#a9c9f2", "#2a78d6", "#0d3d80"))
    for (dd in Fdd) { M <- Ms[[dd]]; graphics::plot(NA, xlim = c(0.5, 7.5), ylim = c(0.5, length(fam) + 0.5), xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n", main = ""); graphics::mtext(paste0(dd, " model"), side = 3, line = 2.8, adj = 0, cex = 0.95, col = ink)
      for (i in seq_along(fam)) for (j in 1:7) { v <- M[i, j]; if (!is.finite(v)) { graphics::rect(j - 0.5, length(fam) - i + 0.5, j + 0.5, length(fam) - i + 1.5, col = "#e6e5e1", border = surf, lwd = 1.5); graphics::text(j, length(fam) - i + 1, "n/a", cex = 0.7, col = ink2); next }; u <- min(max(v, 0) / mx, 1); cc <- grDevices::rgb(ramp(u)[1], ramp(u)[2], ramp(u)[3], maxColorValue = 255)
        graphics::rect(j - 0.5, length(fam) - i + 0.5, j + 0.5, length(fam) - i + 1.5, col = cc, border = surf, lwd = 1.5); graphics::text(j, length(fam) - i + 1, sprintf("%.2f", v), cex = 0.75, col = if (u > 0.45) "white" else ink) }
      graphics::axis(3, 1:7, c("completion\nrate", "subdivision\nrate", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K"), tick = FALSE, cex.axis = 0.75, line = -0.6); graphics::axis(2, length(fam):1, FAMLAB[fam], tick = FALSE, cex.axis = 0.8, line = -0.5) }
    cap("Each cell: how much worse the marginal posterior of that parameter (on its own, ignoring the others) becomes when the family is left out of the input, in nats. Darker = more information lost. Values near zero (within about 0.02) are chance. Redundant families show small values even when informative alone. Grey n/a: the marginal loss was not a finite number for some check networks in that variant or in a baseline (see README_FIX.md); the corrected collection script leaves those networks out of the means.")
  }
  figs[["13_info_family_by_tips"]] <- function() {
    bpar(mfrow = c(2, 5), mar = c(4.4, 3.8, 3, 0.6), oma = OMA); ttl("Does the information of a family depend on the size of the network? (rise of the loss by number of tips)")
    yr <- range(unlist(lapply(Fdd, function(dd) { v <- fin(I[[dd]]$sets$families); b <- colMeans(v[v$kind == "all", paste0("loss_", tipc), drop = FALSE]); d <- v[v$kind == "drop_family", paste0("loss_", tipc), drop = FALSE]; sweep(as.matrix(d), 2, b) })), 0, na.rm = TRUE)
    for (f in names(FAM)) { graphics::plot(NA, xlim = c(0.8, 5.2), ylim = yr, xaxt = "n", xlab = "tips", ylab = "", main = FAMLAB[f], adj = 0, font.main = 1, cex.main = 0.8, bty = "n"); graphics::axis(1, 1:5, tipc, cex.axis = 0.6, tick = FALSE); graphics::abline(h = 0, col = ink2, lty = 2)
      for (dd in Fdd) { v <- fin(I[[dd]]$sets$families); b <- colMeans(v[v$kind == "all", paste0("loss_", tipc), drop = FALSE]); w <- v[v$name == paste0("drop_", f), paste0("loss_", tipc)]; if (nrow(w)) graphics::lines(1:5, unlist(w) - b, col = col[dd], lwd = 1.6, type = "b", pch = 16, cex = 0.7) } }
    cap("Rise of the held-out loss (nats) when the family is left out, for networks with different numbers of tips. Blue: species model; orange: population model (same scale in all panels). The dashed line is no change.")
  }
}
Sdd <- Idd[sapply(Idd, function(dd) hasv(dd, "single") && any(fin(I[[dd]]$sets$single)$kind == "drop_number"))]        # models that have finished "one number left out" variants
if (length(Sdd)) {
  Pdd <- Sdd[sapply(Sdd, function(dd) { v <- fin(I[[dd]]$sets$single); any(v$kind == "size_plus_number") && any(v$name == "only_logS") })]        # ... and size-plus-one-number variants
  singles <- function(dd) { s <- I[[dd]]$sets$single; v <- fin(s); nm <- sub("^drop_", "", v$name[v$kind == "drop_number"]); drop <- v$rise[v$kind == "drop_number"]; drop_se <- v$se[v$kind == "drop_number"]
    ol <- v$loss[v$name == "only_logS"]; sp <- v[v$kind == "size_plus_number", ]; nm2 <- sub("^size_plus_", "", sp$name)
    d <- data.frame(number = nm, drop = drop, drop_se = drop_se, stringsAsFactors = FALSE); d$family <- sapply(d$number, function(x) famof(paste0("drop_", x))); d$plus <- NA_real_; d$plus_se <- NA_real_
    if (length(ol)) { mm <- match(d$number, nm2); d$plus <- ol - sp$loss[mm]; nl <- s$nll[, "only_logS"]; d$plus_se <- sapply(seq_len(nrow(d)), function(i) if (is.na(mm[i])) NA else { x <- nl - s$nll[, sp$name[mm[i]]]; sd(x) / sqrt(length(x)) }) }
    d$family <- factor(d$family, levels = names(FAM)); d <- d[order(d$family, match(d$number, nm)), ]; d }
  halves <- function(n) { a <- 1:39; list(a[a <= n], if (n > 39) 40:n else integer(0)) }
  one_model <- function(dd, what) { force(dd); force(what); function() {      # force(): otherwise both models would draw the model of the last pass of the loop below
    d <- singles(dd); s <- I[[dd]]$sets$single; sdv <- if (is.finite(s$seed_sd)) 2 * s$seed_sd else NA; bpar(mfrow = c(1, 2), mar = c(4.5, 8, 2.4, 1), oma = OMA)
    val <- if (what == "drop") d$drop else d$plus; se <- if (what == "drop") d$drop_se else d$plus_se
    ttl(paste0(dd, " model: ", if (what == "drop") "loss when ONE number is left out (the network gets the other 68)" else "gain when ONE number is added to the size (the network gets only size + this number)"))
    xr <- range(c(val - 1.96 * se, val + 1.96 * se, 0, if (!is.na(sdv)) c(-sdv, sdv)), na.rm = TRUE)
    for (h in halves(nrow(d))) { if (!length(h)) { graphics::plot.new(); next }
      hbars(val[h], d$number[h], col[dd], se = se[h], band = if (is.na(sdv)) NULL else c(-sdv, sdv), xlim = xr, lolli = TRUE, group = as.character(d$family[h]), xlab = if (what == "drop") "rise of the held-out loss (nats)" else "improvement of the held-out loss over size alone (nats)", cex.lab = 0.72) }
    cap(if (what == "drop") "Alternating grey stripes separate the families of numbers (size; reticulation counts; branching times; lineages through time; terminal branches; internal branches; hybridization ages; introgression ages; parent branches of hybrids; descendants of hybrids). A number can be informative yet show nothing here when another number carries the same information. Black line: 95% range of the difference over the check networks. Grey band: 2 standard deviations of the mean loss between trainings with all 69 numbers." else "How much better the network predicts the parameters when it gets this number in addition to the size, compared with the size alone. Large values mean the number is informative on its own; it may still be redundant with others (compare the previous figure). Black line: 95% range over the check networks; grey band: chance variation of training.")
  } }
  for (dd in Sdd) figs[[paste0("14_info_single_drop_", dd)]] <- one_model(dd, "drop")
  for (dd in Pdd) figs[[paste0("15_info_single_plus_", dd)]] <- one_model(dd, "plus")
  if (length(Pdd)) figs[["16_info_redundancy"]] <- function() {
    bpar(mfrow = c(1, length(Pdd)), mar = c(4.5, 4.5, 2.6, 1), oma = OMA); ttl("Informative alone, or informative uniquely? (every dot is one of the 69 numbers)")
    for (dd in Pdd) { d <- singles(dd); d <- d[is.finite(d$plus), ]; xr <- range(c(d$drop, 0)); yr <- range(c(d$plus, 0)); xr[2] <- xr[2] + 0.15 * diff(xr); yr[2] <- yr[2] + 0.08 * diff(yr)
      graphics::plot(d$drop, d$plus, pch = 16, col = tint(col[dd], 0.8), xlim = xr, ylim = yr, xlab = "unique information: rise of the loss when this number is left out (nats)", ylab = "information alone: gain over size alone (nats)", main = paste0(dd, " model"), adj = 0, font.main = 1, cex.main = 0.95, bty = "n")
      graphics::abline(h = 0, v = 0, col = gridc); graphics::abline(0, 1, lty = 2, col = ink2); big <- order(-pmax(d$plus / diff(yr), d$drop / diff(xr)))[1:min(8, nrow(d))]
      graphics::text(d$drop[big], d$plus[big], d$number[big], pos = ifelse(d$drop[big] > mean(xr), 2, 4), cex = 0.65, col = ink, xpd = NA) }
    cap("Dots far above the dashed line carry much information alone but little that other numbers do not also carry (redundant). Dots near the line are informative alone and cannot be replaced. Dots near the origin carry nothing (within chance) on top of the size and the rest. The eight largest are labelled.")
  }
}

## ================================================================ run: PDF with all figures and one PNG per figure
if (!length(figs)) stop("no figure could be made from ", run)
pdff <- file.path(out, "results_figures.pdf"); grDevices::pdf(pdff, width = 11, height = 8.5, onefile = TRUE, bg = surf); pdfdev <- grDevices::dev.cur(); made <- character(0)
for (nm in names(figs)) {
  png_ok <- tryCatch({ grDevices::png(file.path(out, paste0("fig", nm, ".png")), width = 11, height = 8.5, units = "in", res = 110, bg = surf); draw_fig(figs[[nm]]); TRUE }, error = function(e) { cat("PNG of figure", nm, "failed:", conditionMessage(e), "\n"); FALSE })
  for (d in setdiff(grDevices::dev.list(), pdfdev)) { grDevices::dev.set(d); grDevices::dev.off() }; grDevices::dev.set(pdfdev)
  pdf_ok <- tryCatch({ draw_fig(figs[[nm]]); TRUE }, error = function(e) { cat("figure", nm, "failed:", conditionMessage(e), "\n"); FALSE })
  if (pdf_ok) made <- c(made, nm)
}
grDevices::dev.off(); cat("written:", pdff, "\nfigures:", paste(made, collapse = ", "), "\n")
