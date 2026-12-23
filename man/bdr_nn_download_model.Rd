% Download a registered GM or NSF BDR_NN model.
\name{BDR_nn_download_model}
\alias{BDR_nn_download_model}
\title{Download a trained BDR_NN model}
\usage{
BDR_nn_download_model(model, version = NULL, dest = NULL, overwrite = FALSE,
  quiet = FALSE, base_url = NULL)
}
\arguments{
\item{model}{A family-specific model ID: \code{"GM_species"}, \code{"GM_population"},
\code{"NSF_species"}, or \code{"NSF_population"}.}

\item{version}{Optional model version. GM models have versions \code{"v3"} and
\code{"v4"}; NSF models have \code{"v1"} and \code{"v2"} (the same networks; v2 compares
the input with 500,000 training networks, as GM v4 does, instead of 20,000). The default is
the newest registered version for the selected ID.}

\item{dest}{The folder in which the file is saved (it is made if it does not exist).
Default: the folder of the option \code{BDR.model_dir} if set; otherwise R's user data
folder after consent in an interactive session.}

\item{overwrite}{Replace a file of the same name in \code{dest} if it differs from
the registered model.}

\item{quiet}{If \code{TRUE}, suppress progress and saved-file messages.}

\item{base_url}{An HTTPS address, \code{file://} address, or local folder holding model
files. By default the function tries the model's registered branch, then the configured
fallback branches.}
}
\value{
The saved model-file path, invisibly.
}
\description{
Downloads one registered Gaussian mixture (GM) or Neural Spline Flow (NSF) model after
checking its MD5 checksum.
}
\details{
Model files are not included in the installed R package. Download a model once;
\code{BDR_NN()} does not download one automatically. The registered MD5 and byte size
are checked. The GM IDs select Gaussian mixture models; the NSF IDs select neural spline
flow models. Since BDR 1.0.31 NSF is the default of \code{BDR_NN()}: it uses a downloaded
NSF model, and a GM model only if no NSF model was downloaded (or if you pass
\code{model = "GM_species"} or \code{model = "GM_population"}).
}
\seealso{\code{\link{BDR_NN}}}
\examples{
\dontrun{
options(BDR.model_dir = file.path(tempdir(), "BDR_models"))
BDR_nn_download_model("NSF_species")       # the default model
BDR_nn_download_model("GM_species")        # the alternative
set.seed(1)
net <- BDR_sim(c(10, 30, 1, 3, 0.05, 0.05, 40), age = 1.7, dd_type = "species")$tes
BDR_NN(net, "species")                     # uses NSF
BDR_NN(net, "species", model = "GM_species")
}
}
