% Written by hand in the style of roxygen2 output
\name{BDR_NN}
\alias{BDR_NN}
\alias{plot.bdr_nn}
\alias{print.bdr_nn}
\alias{summary.bdr_nn}
\title{Neural posterior estimation of the parameters of the birth-death-reticulation model}
\usage{
BDR_NN(net, dd_type = c("species", "population"), crown_age = NULL, model = NULL,
  n_draws = 10000, level = 0.95, seed = NULL, check = TRUE, missnumspec = 0)

\method{plot}{bdr_nn}(x, which = c("marginal", "pairs"), ...)
}
\arguments{
\item{net}{A network of class \code{bdrnet} (for instance \code{BDR_sim(...)$tes}), a character string or file with an Extended Newick network,
or an \code{ape} tree of class \code{phylo}. The network must have a crown (two lineages at the root) and 8 to 1000 tips. All extant species of the clade must be in it,
unless you give the number of missing species with \code{missnumspec}.}

\item{dd_type}{\code{"species"} or \code{"population"}: the model, as in \code{\link{BDR_loglik}}. A separately trained network exists for each.}

\item{crown_age}{Crown age in your own time unit. Default: the age of the network. The rates are returned per crown age and per unit of your time
(the first divided by \code{crown_age}); K is not changed.}

\item{model}{The trained model: a file (.rds), a model object, or an ID: \code{"NSF_species"}, \code{"NSF_population"}, \code{"GM_species"}, or \code{"GM_population"}. Default (since BDR 1.0.31): the newest neural spline flow (NSF) model of \code{dd_type} in the model folder; if no NSF model was downloaded, the newest Gaussian mixture (GM) model, with a note once per session. Download the default model once with \code{BDR_nn_download_model("NSF_species")} (or \code{"NSF_population"}); pass \code{model = "GM_species"} (or \code{"GM_population"}) to use GM. Models downloaded with \code{BDR_nn_download_model()} are found in the folder of \code{BDR.model_dir} or R's user data folder. The trained models are not part of the installed package.}

\item{n_draws}{Number of posterior draws.}

\item{level}{Credible level of the intervals (default 0.95).}

\item{seed}{Optional seed of the random number generator.}

\item{check}{Give warnings if the network or the posterior is outside what the training covers (summary numbers that are logarithms of counts are compared
with the training range as whole numbers); stop if the number of tips is outside 8 to 1000.}

\item{missnumspec}{The number of extant species of the clade that are not in the network (one whole number, 0 or more), as in \code{\link{BDR_loglik}}.
Default 0: the network has all extant species. A value above 0 needs a model that was trained with missing species (a model file with 70 inputs, made
since BDR 1.0.18); the models of version 3 were trained on complete networks only, and \code{BDR_NN} stops with an error if you give them
\code{missnumspec > 0} (see Details).}

\item{x}{A \code{bdr_nn} object.}

\item{which}{\code{"marginal"} (default): the posterior of each parameter on the log10 scale against the prior (dashed line);
\code{"pairs"}: pairs plot of the posterior draws on the log10 scale (shows trade-offs such as lambda against K).}

\item{...}{Further arguments for plotting.}
}
\value{
An object of class \code{bdr_nn}: a list with \code{summary} (median, mean and credible interval of every parameter, per crown age and per unit of time),
  \code{draws} (posterior draws per crown age), \code{features} (the 69 summary numbers), \code{warnings}, \code{share_outside} (see Details), and information on the input:
  \code{tips}, \code{missnumspec}, \code{n_extant} (tips plus missing species) and \code{sampling_fraction} (tips / \code{n_extant}); and on the model:
  \code{model_family} (\code{"GM"} or \code{"NSF"}), \code{n_members} (the number of networks in its ensemble) and \code{model_info}.
}
\description{
Estimates the parameters of the diversity-dependent birth-death-reticulation model from one phylogenetic network with a trained neural
network (neural posterior estimation). The answer is a posterior distribution, not one number per parameter. It is computed in a fraction of
a second whatever the size of the network, by base R code that reads the trained weights from a model file.
}
\details{
The parameters: for \code{dd_type = "species"} lambda_0 (completion of speciation, multiplied by f(N)), lambda_s (subdivision), mu, mu_s, eta_h, eta_i, K;
for \code{"population"} lambda (completion), lambda_s0 (subdivision, multiplied by f(N)), mu, mu_s, eta_h, eta_i, K; see \code{\link{BDR_loglik}}.
All rates are per crown age. The prior depends on the model file. Models trained with BDR 1.0.5 (the old ones) have a log-uniform prior on K in [10, 1000], the completion rate
in [0.1, 100] and the subdivision rate in [1, 1000], mu in [0.01, 10], mu_s in [0.01, 100], and eta * K in [0.001, 10] for both reticulation rates. Models trained with a
lognormal prior have the same bounds as the central 95\% interval of a lognormal distribution (meanlog = log(sqrt(L U)), sdlog = log(U / L) / 3.92), so every parameter
can take any positive value. The posterior is relative to the prior of the model file; it is in the \code{prior} element of the result.
The summary numbers of the network are computed by \code{\link{BDR_nn_features}}.

For a model with a lognormal prior the posterior draws are restricted to the region that the prior can reach: a draw is discarded (and replaced by a new one) if the
logarithm of one of its parameters is more than 8 prior standard deviations from the centre of the prior, or is not finite. The prior density there is about 1e-14 of its
maximum, so the true posterior has no mass in the discarded region, but the neural network can put mass there, mostly for a network that is far from the training networks
(one member of the ensemble then sometimes gives a very wide component, whose draws cannot even be written as a number). K cannot be below the number of tips minus 1
(the number of species cannot exceed K by one or more, and in 100,000 check networks the true K was never below it), but a mixture of normal distributions has no sharp edge: it smooths the edge, so that
some mass that belongs just above tips - 1 lies just below it. A draw of K that is less than a factor of 2.7 (1 natural-log unit) below tips - 1 is therefore mirrored in that edge (log K becomes 2 log(tips - 1)
minus log K), which puts the mass back where it came from; a draw further below is discarded and replaced by a new one. \code{share_outside} is the share of the first
\code{n_draws} draws that was outside the region that the prior can reach (draws below K = tips - 1 are not counted: they are common and harmless); a warning is given when it is above 1\%. The draws, the medians and the intervals are finite numbers.

\strong{Missing species.} If some extant species of the clade are not in the network, give their number with \code{missnumspec}. The method assumes that the
species in the network are a random sample of the extant species (every extant species had the same chance to be in it), as the likelihood with
\code{missnumspec} does; it does not fit a sample chosen by taxonomy (for example one species per genus). A model trained with missing species has a 70th
input, \code{log((tips + missnumspec) / tips)}, and was trained on networks with sampling fractions from 1 down to a lower limit (0.2 for the models made with
the training scripts of version 4); \code{BDR_NN} warns when the sampling fraction of your network is below the smallest fraction of the training networks, or when
the clade has more extant species than any training network. K cannot be below the number of extant species minus 1, so the lower edge of K
(described above) is \code{tips + missnumspec - 1}. A model trained on complete networks only (69 inputs, version 3) ignores missing species: tested on simulated networks,
it underestimates K by about the sampling fraction (with 90\% of the species in the network its 90\% interval contained the true K in 64\% of the networks, with 50\% in
47\%), and the completion rate, mu and the introgression rate are underestimated too. For that reason \code{BDR_NN} stops if you give such a model \code{missnumspec > 0}.

The trained models (about 5 MB each) are not part of the package. Download the model once with \code{\link{BDR_nn_download_model}}; \code{BDR_NN} never downloads by itself.
}
\seealso{\code{\link{BDR_nn_download_model}}, \code{\link{BDR_nn_features}}}


