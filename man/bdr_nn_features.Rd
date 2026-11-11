% Written by hand in the style of roxygen2 output
\name{BDR_nn_features}
\alias{BDR_nn_features}
\title{The 69 summary numbers of a network (input of the neural network of BDR_NN)}
\usage{
BDR_nn_features(net, age = net$age)
}
\arguments{
\item{net}{A network of class \code{bdrnet} with a crown (two lineages at the root), e.g. \code{sim$tes} from \code{BDR_sim()}.}

\item{age}{Crown age used to rescale the branch lengths. Default: the age of the network.}
}
\value{
A named numeric vector of length 69 without missing values: the log of the number of tips (1); log(1 + number of hybridizations),
log(1 + number of introgressions), each per tip, and two yes/no flags (6); 12 quantiles of the ages of the subdivision nodes; the log of the number of
lineages at 20 equally spaced ages; five quantiles, the mean and the standard deviation of the terminal and of the internal branch lengths (7 each);
minimum, quartiles, maximum and mean of the ages of the hybridizations (6) and minimum, median and maximum of the ages of the introgressions (3);
minimum, median, maximum and mean of the positive branch lengths into hybridization nodes (4); and the mean, maximum and sum (at most 1) of the fraction of tips
below a hybridization node (3). All times are relative to the crown age. A quantity that does not exist is 0.
}
\description{
The summary numbers that \code{\link{BDR_NN}} gives to the neural network. Base R only.
}
