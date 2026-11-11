## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 7, fig.height = 4.6, dpi = 96,
                      fig.align = "center", out.width = "100%")
library(BDR)

# Results that take too long to compute while the vignette is built (the maximum likelihood fit, slices of the likelihood, the
# neural network results, which need the trained models that are not part of the package). They were made by the function calls
# that are shown below, with the script in the folder 'extdata' of the package (see the last section).
stored <- readRDS(system.file("extdata", "BDR_vignette_results.rds", package = "BDR"))

n_tips   <- function(net) sum(net$nodes$type == "tip")
n_retic  <- function(net) { r <- net$reticulations; if (is.null(r)) 0L else nrow(r) }
fmt      <- function(x, d = 3) formatC(signif(x, d), digits = d, format = "g")
ratio_fmt <- function(x, d = 2) formatC(signif(x, d), digits = d, format = "fg", big.mark = ",")
count_of <- function(k, n) if (k == n) paste("all", n) else paste(k, "of the", n)
# Labels with Greek letters for the figures: greek("lambda_s0") is the label lambda[s0], greek("eta_h", log10 = TRUE) is "log10 eta[h]".
greek <- function(nm, log10 = FALSE) {
  known <- c(lambda = "lambda", lambda_0 = "lambda[0]", lambda_s = "lambda[s]", lambda_s0 = "lambda[s0]", mu = "mu", mu_s = "mu[s]",
             eta = "eta", eta_h = "eta[h]", eta_i = "eta[i]")
  one <- function(s) {
    t <- if (s %in% names(known)) known[[s]] else paste0("'", s, "'")
    parse(text = if (log10) paste0("log[10]~", t) else t, keep.source = FALSE)[[1]]
  }
  as.expression(lapply(nm, one))
}

## ----example-networks, fig.width = 8, fig.height = 3.4, fig.cap = "Two small networks that are included in the package. Left: a hybridization (round marker, red joining line). Both crown lineages subdivide at age 3.5 (black splits); one subpopulation of each (the two black branches that reach the red line) takes part in the hybrid S2 at age 2, and the other subpopulations continue as S1 and S3. The red line is drawn only at the age of the hybridization. Right: an introgression (dashed line, square marker) between two lineages that both continue."----
par(mfrow = c(1, 2))
plot(BDR_example_network_fig1_left(), main = "Hybridization")
plot(BDR_example_network_introgression(), main = "Introgression")
par(mfrow = c(1, 1))

## ----sim----------------------------------------------------------------------
pars <- c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30)
set.seed(141)
sim <- BDR_sim(pars, age = 5, dd_type = "species")
sim

## ----sim-plot, fig.width = 9, fig.height = 5, fig.cap = "The simulated network. Left: only the extant species (what we can observe). Right: everything that happened; extinct species are marked with a cross."----
plot(sim, which = "both")

## ----sim-retic----------------------------------------------------------------
sim$reticulations

## ----sim-tes, fig.height = 4, fig.cap = "The network of the extant species, drawn with plot(sim$tes). The two subdivisions in the ancestors of the hybrid are ordinary black splits; the two subpopulations that hybridize run on as black branches and are joined by the orange line only at the age of the hybridization, where the hybrid species starts, in the middle of the orange line (round marker)."----
plot(sim$tes, col.retic = "darkorange3", main = "")

## ----dd-effect, fig.width = 8, fig.height = 3.8, fig.cap = "Number of extant species in 20 simulated networks for each carrying capacity K (dashed lines), for the two forms of diversity dependence. The crown age is 6."----
set.seed(5)
Ks <- c(10, 25, 60)
par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))
for (dd in c("population", "species")) {
  tips <- sapply(Ks, function(K)
    replicate(20, n_tips(BDR_sim(c(1, 5, 0.2, 0.5, 0.2 / K, 0.2 / K, K), age = 6, dd_type = dd)$tes)))
  boxplot(tips, names = Ks, xlab = "carrying capacity K", ylab = "number of extant species",
          main = paste0("dd_type = \"", dd, "\""), ylim = c(0, max(Ks)), col = "grey85")
  segments(seq_along(Ks) - 0.4, Ks, seq_along(Ks) + 0.4, Ks, lty = 2, lwd = 2)
}
par(mfrow = c(1, 1))

## ----eta-effect, fig.width = 8, fig.height = 3.8, fig.cap = "Number of reticulations in the network of the extant species (30 simulations for each rate; eta_h = eta_i). The crown age is 4 and K is 25."----
set.seed(11)
etas <- c(0, 0.005, 0.02, 0.05)
nret <- sapply(etas, function(e)
  replicate(30, n_retic(BDR_sim(c(1, 5, 0.2, 0.5, e, e, 25), age = 4, dd_type = "species")$tes)))
boxplot(nret, names = etas, xlab = expression(paste("reticulation rate (", eta[h] == eta[i], ")")), ylab = "visible reticulations", col = "grey85")

## ----newick, fig.width = 8, fig.height = 3.4, fig.cap = "Networks read from Extended Newick text."----
net_h <- BDR_newick2net("((A:2,#H1:1):1,((H:1)#H1:1,B:2):1);")      # a hybridization
net_i <- BDR_newick2net("((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);")  # an introgression
BDR_net2newick(net_h)
par(mfrow = c(1, 2)); plot(net_h, main = "Hybridization"); plot(net_i, main = "Introgression"); par(mfrow = c(1, 1))

## ----loglik-small-------------------------------------------------------------
small <- BDR_example_network_fig1_left()     # the network of the left panel of the first figure
BDR_loglik(pars1 = c(1, 5, 0.3, 0.5, 0.05, 0.05, 30), pars2 = c(8, 0, 0), net = small, dd_type = "species")

## ----loglik-curve, fig.height = 4, fig.cap = "Log-likelihood of the three-species network of the first figure as a function of the hybridization rate (other parameters fixed). The dashed line is the maximum."----
eta_grid <- 10^seq(-3, 0, length.out = 25)
ll <- sapply(eta_grid, function(e)
  BDR_loglik(c(1, 5, 0.3, 0.5, e, 0.05, 30), c(8, 0, 0), small, dd_type = "species"))
plot(eta_grid, ll, type = "b", log = "x", pch = 16, xlab = expression(paste("hybridization rate ", eta[h])), ylab = "log-likelihood")
abline(v = eta_grid[which.max(ll)], lty = 2)

## ----nmax-table, echo = FALSE-------------------------------------------------
knitr::kable(transform(stored$nmax_table, loglik = round(loglik, 4), seconds = round(seconds, 1)), align = "rrr",
             col.names = c("nmax", "log-likelihood at the true parameters", "seconds for one evaluation"))

## ----ml-small-----------------------------------------------------------------
invisible(capture.output(                       # BDR_ML prints its progress; we hide that here
  fit_small <- BDR_ML(small, initparsopt = 0.05, idparsopt = 5,
                      idparsfix = c(1:4, 6:7), parsfix = c(1, 5, 0.3, 0.5, 0.05, 30),
                      nmax = 8, dd_type = "species")))
fit_small[, c("eta_h", "loglik", "df", "conv")]

## ----ml-call, eval = FALSE----------------------------------------------------
# net <- sim$tes
# fit_ml <- BDR_ML(net,
#                  initparsopt = c(2, 0.01, 0.01, 20),   # starting values of parameters 2, 5, 6 and 7
#                  idparsopt   = c(2, 5, 6, 7),          # lambda_s0, eta_h, eta_i, K are estimated
#                  idparsfix   = c(1, 3, 4),             # lambda, mu, mu_s are fixed ...
#                  parsfix     = pars[c(1, 3, 4)],       # ... at their true values
#                  nmax = 16, dd_type = "species")

## ----ml-result----------------------------------------------------------------
fit_ml <- stored$ml$fit
fit_ml[, c("lambda_s0", "eta_h", "eta_i", "K", "loglik", "df", "conv")]

## ----slices, fig.width = 8, fig.height = 5.5, fig.cap = "Slices of the log-likelihood (relative to its maximum) for the four estimated parameters. Solid vertical line: true value; dashed vertical line: maximum likelihood estimate. The other parameters are held at their estimates."----
sl <- stored$slices
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (j in unique(sl$index)) {
  d <- sl[sl$index == j, ]
  d$rel <- d$loglik - max(fit_ml$loglik, d$loglik, na.rm = TRUE)
  plot(d$value, d$rel, log = "x", type = "b", pch = 16, ylim = c(-6, 0.3), xlab = greek(d$parameter[1]), ylab = "log-likelihood - maximum")
  abline(h = -1.92, lty = 3, col = "grey40")
  abline(v = pars[j], lwd = 2)
  abline(v = unlist(fit_ml[1, d$parameter[1]]), lty = 2)
}
par(mfrow = c(1, 1))

## ----nn-download, eval = FALSE------------------------------------------------
# options(BDR.model_dir = "~/BDR_models")      # a folder of your choice (the option is remembered for this session)
# BDR_nn_download_model("species")             # or "population"

## ----nn-call, eval = FALSE----------------------------------------------------
# fit_nn <- BDR_NN(net, dd_type = "species", seed = 1, n_draws = 2000)

## ----nn-run, include = FALSE--------------------------------------------------
# If a trained model has been downloaded on the computer that builds this document, the call above is run live; otherwise the
# result that was made in advance with the same call (and the same network) is used. Either way, the text below refers to `fit_nn`.
net <- sim$tes
if (!identical(BDR_net2newick(net), stored$example$newick)) net <- BDR_newick2net(stored$example$newick)   # same network as in the stored results
fit_nn <- tryCatch(BDR_NN(net, dd_type = "species", seed = 1, n_draws = 2000), error = function(e) NULL)
nn_live <- !is.null(fit_nn)
if (!nn_live) fit_nn <- stored$nn_small

## ----nn-print-----------------------------------------------------------------
fit_nn

## ----nn-marginal, fig.width = 8, fig.height = 5.5, fig.cap = "plot(fit_nn): marginal posterior of every parameter (histograms) and the prior (dashed). Logarithmic axes; rates are per crown age."----
plot(fit_nn, which = "marginal")

## ----nn-pairs, fig.width = 7, fig.height = 7, fig.cap = "plot(fit_nn, which = \"pairs\"): posterior draws for each pair of parameters (logarithmic scale, per crown age)."----
plot(fit_nn, which = "pairs")

## ----nn-vs-ml, fig.width = 9, fig.height = 5.5, fig.cap = "Posterior of the neural network (density of the draws, logarithmic scale), the true value (solid vertical line) and the maximum likelihood estimate (dashed vertical line; parameters 2, 5, 6 and 7 only). Rates are per unit of time."----
dr <- fit_nn$draws[, 1:7]
dr[, 1:6] <- dr[, 1:6] / fit_nn$crown_age                       # per unit of time instead of per crown age
nms <- c("lambda", "lambda_s0", "mu", "mu_s", "eta_h", "eta_i", "K")
ml_est <- unlist(fit_ml[1, nms]); ml_free <- c(2, 5, 6, 7)
par(mfrow = c(2, 4), mar = c(4, 3, 2, 1))
for (j in 1:7) {
  d <- density(log10(dr[, j]))
  plot(d, main = greek(nms[j]), xlab = greek(nms[j], log10 = TRUE), ylab = "", yaxt = "n", lwd = 2)
  polygon(d, col = "grey88", border = NA); lines(d, lwd = 2)
  abline(v = log10(pars[j]), lwd = 2, col = "firebrick")
  if (j %in% ml_free) abline(v = log10(ml_est[j]), lwd = 2, lty = 2, col = "royalblue4")
}
plot.new()
legend("center", c("neural network posterior", "true value", "maximum likelihood"), lwd = 2, lty = c(1, 1, 2),
       col = c("black", "firebrick", "royalblue4"), bty = "n")
par(mfrow = c(1, 1))

## ----nn-table, echo = FALSE---------------------------------------------------
s <- fit_nn$summary[1:7, ]
tab <- data.frame(parameter = nms, truth = fmt(unname(pars)),
                  ML = ifelse(seq_along(nms) %in% ml_free, fmt(ml_est), "fixed at the truth"),
                  NN_median = fmt(s$median_per_time), NN_lower = fmt(s$lower_per_time), NN_upper = fmt(s$upper_per_time))
knitr::kable(tab, align = "lrrrrr", col.names = c("parameter", "true value", "ML estimate", "NN median", "NN 2.5%", "NN 97.5%"),
             caption = "True values, ML estimates and neural network posteriors for the example network (rates per unit of time).")

## ----large-sim----------------------------------------------------------------
pars_large <- c(lambda = 2.0, lambda_s0 = 10, mu = 0.2, mu_s = 0.5, eta_h = 0.0008, eta_i = 0.0008, K = 120)
set.seed(1)
sim_large <- BDR_sim(pars_large, age = 5, dd_type = "species")
sim_large

## ----large-plot, fig.width = 7, fig.height = 7, fig.cap = "A simulated network of the extant species with about a hundred tips; tip labels are left out."----
plot(sim_large$tes, show.tip.label = FALSE)

## ----large-nn, include = FALSE------------------------------------------------
fit_large <- tryCatch(BDR_NN(sim_large$tes, dd_type = "species", seed = 1, n_draws = 2000), error = function(e) NULL)
if (is.null(fit_large)) fit_large <- stored$nn_large

## ----large-print--------------------------------------------------------------
fit_large

## ----large-table, echo = FALSE------------------------------------------------
s2 <- fit_large$summary[1:7, ]
knitr::kable(data.frame(parameter = nms, truth = fmt(unname(pars_large)), NN_median = fmt(s2$median_per_time),
                        NN_lower = fmt(s2$lower_per_time), NN_upper = fmt(s2$upper_per_time),
                        width = ratio_fmt(s2$upper_per_time / s2$lower_per_time)),
             align = "lrrrrr", col.names = c("parameter", "true value", "NN median", "NN 2.5%", "NN 97.5%", "upper / lower"),
             caption = "True values and neural network posteriors for the large network (rates per unit of time).")

## ----calibration, fig.width = 9, fig.height = 5.5, fig.cap = "Truth against the posterior median of the neural network (logarithmic axes, per unit of time) for simulated networks. Bars: 95% credible intervals. Filled circles: the interval contains the truth; crosses: it does not. The diagonal is perfect recovery."----
cal <- stored$calibration
cal$inside <- cal$truth >= cal$lower & cal$truth <= cal$upper
par(mfrow = c(2, 4), mar = c(4, 4, 2.5, 1))
for (p in c("lambda", "lambda_s", "mu", "mu_s", "eta_h", "eta_i", "K")) {
  d <- cal[cal$parameter == p, ]
  rng <- range(log10(c(d$lower, d$upper, d$truth)))
  plot(log10(d$truth), log10(d$median), type = "n", xlim = rng, ylim = rng, xlab = bquote("true" ~ .(greek(p)[[1]]) ~ "(log10)"), ylab = "estimate (log10)",
       main = bquote(.(greek(p)[[1]]) * ":" ~ .(sum(d$inside)) ~ "of" ~ .(nrow(d)) ~ "inside"), cex.main = 0.95)
  segments(log10(d$truth), log10(d$lower), log10(d$truth), log10(d$upper), col = "grey60")
  points(log10(d$truth), log10(d$median), pch = ifelse(d$inside, 16, 4), cex = 0.8, col = ifelse(d$inside, "black", "firebrick"))
  abline(0, 1, lty = 2)
}
par(mfrow = c(1, 1))

## ----calibration-table, echo = FALSE------------------------------------------
acc <- do.call(rbind, lapply(c("lambda", "lambda_s", "mu", "mu_s", "eta_h", "eta_i", "K"), function(p) {
  d <- cal[cal$parameter == p, ]
  data.frame(parameter = p, inside = sprintf("%d of %d", sum(d$inside), nrow(d)),
             error = 10^mean(abs(log10(d$median) - log10(d$truth))), width = 10^mean(log10(d$upper / d$lower)))
}))
knitr::kable(data.frame(acc[1:2], error = fmt(acc$error, 2), width = ratio_fmt(acc$width)), align = "lrrr",
             col.names = c("parameter", "95% intervals containing the truth", "typical error (factor)", "typical width of the interval (upper / lower)"),
             caption = "Accuracy of the neural network on the simulated networks. The typical error is 10 to the power of the mean absolute difference between the logarithms (base 10) of the posterior median and the truth.")

## ----pop-sim------------------------------------------------------------------
pars_pop <- c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30)
set.seed(50)
sim_pop <- BDR_sim(pars_pop, age = 5, dd_type = "population")
sim_pop

## ----pop-setup, include = FALSE-----------------------------------------------
sp <- stored$population
net_pop <- sim_pop$tes
tr40 <- sp$ml4$trace[sp$ml4$trace$iteration == max(sp$ml4$trace$iteration) - 20, ][1, ]   # the point of the 4-parameter search 20 iterations before its end
if (!identical(BDR_net2newick(net_pop), sp$example$newick)) net_pop <- BDR_newick2net(sp$example$newick)   # same network as in the stored results

## ----pop-plot, fig.width = 9, fig.height = 5, fig.cap = "A network simulated with dd_type = \"population\". Left: the extant species. Right: every lineage; extinct species are marked with a cross."----
plot(sim_pop, which = "both")

## ----pop-nmax-table, echo = FALSE---------------------------------------------
knitr::kable(transform(sp$nmax_table, loglik = round(loglik, 4), seconds = round(seconds, 1)), align = "rrr",
             col.names = c("nmax", "log-likelihood at the true parameters", "seconds for one evaluation"))

## ----pop-ml4-call, eval = FALSE-----------------------------------------------
# fit_pop_ml4 <- BDR_ML(net_pop,
#                       initparsopt = c(2, 0.01, 0.01, 25),   # starting values of parameters 2, 5, 6 and 7
#                       idparsopt   = c(2, 5, 6, 7),          # lambda_s0, eta_h, eta_i, K are estimated
#                       idparsfix   = c(1, 3, 4),             # lambda, mu, mu_s are fixed ...
#                       parsfix     = pars_pop[c(1, 3, 4)],   # ... at their true values
#                       nmax = 12, maxiter = 60, dd_type = "population")

## ----pop-ml4-result-----------------------------------------------------------
ml4 <- sp$ml4
data.frame(lambda_s0 = ml4$pars[["lambda_s0"]], eta_h = ml4$pars[["eta_h"]], eta_i = ml4$pars[["eta_i"]], K = ml4$pars[["K"]],
           loglik = ml4$loglik, conv = ml4$conv)

## ----pop-ml4-check, echo = FALSE----------------------------------------------
knitr::kable(transform(ml4$check, loglik = round(loglik, 4)), align = "lr", col.names = c("setting", "log-likelihood at the end of the search"))

## ----pop-ml4-trace, fig.width = 9, fig.height = 3.3, fig.cap = "The path of the search with four free parameters: the estimate of the subdivision rate (logarithmic axis), of K and the log-likelihood after every iteration. Dashed lines: the true values, and the log-likelihood at the true parameters."----
tr <- sp$ml4$trace
par(mfrow = c(1, 3), mar = c(4, 4, 1, 1))
plot(tr$iteration, tr$lambda_s0, type = "l", lwd = 2, log = "y", xlab = "iteration", ylab = greek("lambda_s0"))
abline(h = pars_pop[2], lty = 2)
plot(tr$iteration, tr$K, type = "l", lwd = 2, ylim = range(tr$K, pars_pop[7]), xlab = "iteration", ylab = "K")
abline(h = pars_pop[7], lty = 2)
plot(tr$iteration, tr$loglik, type = "l", lwd = 2, ylim = range(tr$loglik, sp$ml$loglik_truth), xlab = "iteration", ylab = "log-likelihood")
abline(h = sp$ml$loglik_truth, lty = 2)
par(mfrow = c(1, 1))

## ----pop-ml-call, eval = FALSE------------------------------------------------
# fit_pop_ml <- BDR_ML(net_pop,
#                      initparsopt = c(0.01, 0.01, 25),      # starting values of parameters 5, 6 and 7
#                      idparsopt   = c(5, 6, 7),             # eta_h, eta_i, K are estimated
#                      idparsfix   = c(1, 2, 3, 4),          # lambda, lambda_s0, mu, mu_s are fixed ...
#                      parsfix     = pars_pop[1:4],          # ... at their true values
#                      nmax = 12, dd_type = "population")

## ----pop-ml-result------------------------------------------------------------
fit_pop_ml <- sp$ml$fit
fit_pop_ml[, c("eta_h", "eta_i", "K", "loglik", "df", "conv")]

## ----pop-ml-check, echo = FALSE-----------------------------------------------
knitr::kable(transform(sp$ml$check, loglik_truth = round(loglik_truth, 4), loglik_ml = round(loglik_ml, 4)), align = "rrr",
             col.names = c("nmax", "log-likelihood at the true parameters", "log-likelihood at the ML estimates"))

## ----pop-slices, fig.width = 8, fig.height = 5.5, fig.cap = "Slices of the log-likelihood (relative to its maximum) of the population example. Solid vertical line: true value; dashed vertical line: the estimate of the second attempt (for lambda_s0, which was fixed, the true value). The other parameters are held at the values of the second attempt; nmax is 12."----
sl <- sp$slices
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (j in unique(sl$index)) {
  d <- sl[sl$index == j, ]
  d$rel <- d$loglik - max(fit_pop_ml$loglik, d$loglik, na.rm = TRUE)
  plot(d$value, d$rel, log = "x", type = "b", pch = 16, ylim = c(-6, 0.3), xlab = greek(d$parameter[1]), ylab = "log-likelihood - maximum")
  abline(h = -1.92, lty = 3, col = "grey40")
  abline(v = pars_pop[j], lwd = 2)
  abline(v = unlist(c(fit_pop_ml[1, c("lambda", "lambda_s0", "mu", "mu_s")], fit_pop_ml[1, c("eta_h", "eta_i", "K")])[d$parameter[1]]), lty = 2)
}
par(mfrow = c(1, 1))

## ----pop-nn-call, eval = FALSE------------------------------------------------
# BDR_nn_download_model("population")
# fit_pop_nn <- BDR_NN(net_pop, dd_type = "population", seed = 1, n_draws = 2000)

## ----pop-nn-run, include = FALSE----------------------------------------------
# As in Section 7: run live when a trained model is found on this computer, otherwise use the result that was made in advance.
fit_pop_nn <- tryCatch(BDR_NN(net_pop, dd_type = "population", seed = 1, n_draws = 2000), error = function(e) NULL)
pop_nn_live <- !is.null(fit_pop_nn)
if (!pop_nn_live) fit_pop_nn <- sp$nn

## ----pop-nn-print-------------------------------------------------------------
fit_pop_nn

## ----pop-nn-marginal, fig.width = 8, fig.height = 5.5, fig.cap = "plot(fit_pop_nn): marginal posterior of every parameter (histograms) and the prior (dashed) for the population example. Logarithmic axes; rates are per crown age."----
plot(fit_pop_nn, which = "marginal")

## ----pop-nn-vs-ml, fig.width = 9, fig.height = 5.5, fig.cap = "Posterior of the neural network (density of the draws, logarithmic scale), the true value (solid vertical line) and the maximum likelihood estimate (dashed vertical line; parameters 5, 6 and 7 only, from the second attempt) for the population example. Rates are per unit of time."----
dr <- fit_pop_nn$draws[, 1:7]
dr[, 1:6] <- dr[, 1:6] / fit_pop_nn$crown_age                    # per unit of time instead of per crown age
ml_est <- unlist(fit_pop_ml[1, nms]); ml_free <- c(5, 6, 7)
par(mfrow = c(2, 4), mar = c(4, 3, 2, 1))
for (j in 1:7) {
  d <- density(log10(dr[, j]))
  plot(d, main = greek(nms[j]), xlab = greek(nms[j], log10 = TRUE), ylab = "", yaxt = "n", lwd = 2)
  polygon(d, col = "grey88", border = NA); lines(d, lwd = 2)
  abline(v = log10(pars_pop[j]), lwd = 2, col = "firebrick")
  if (j %in% ml_free) abline(v = log10(ml_est[j]), lwd = 2, lty = 2, col = "royalblue4")
}
plot.new()
legend("center", c("neural network posterior", "true value", "maximum likelihood"), lwd = 2, lty = c(1, 1, 2),
       col = c("black", "firebrick", "royalblue4"), bty = "n")
par(mfrow = c(1, 1))

## ----pop-nn-table, echo = FALSE-----------------------------------------------
s3 <- fit_pop_nn$summary[1:7, ]
tab <- data.frame(parameter = nms, truth = fmt(unname(pars_pop)),
                  ML = ifelse(seq_along(nms) %in% ml_free, fmt(ml_est), "fixed at the truth"),
                  NN_median = fmt(s3$median_per_time), NN_lower = fmt(s3$lower_per_time), NN_upper = fmt(s3$upper_per_time))
knitr::kable(tab, align = "lrrrrr", col.names = c("parameter", "true value", "ML estimate", "NN median", "NN 2.5%", "NN 97.5%"),
             caption = "True values, ML estimates and neural network posteriors for the population example (rates per unit of time).")

