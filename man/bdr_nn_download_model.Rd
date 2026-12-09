% Written by hand in the style of roxygen2 output
\name{BDR_nn_download_model}
\alias{BDR_nn_download_model}
\title{Download a trained BDR_NN model}
\usage{
BDR_nn_download_model(dd_type = c("species", "population"), version = NULL, dest = NULL,
  overwrite = FALSE, quiet = FALSE, base_url = NULL)
}
\arguments{
\item{dd_type}{\code{"species"} or \code{"population"}: the model, as in \code{\link{BDR_NN}}.}

\item{version}{The version of the trained model, such as \code{"v4"} or \code{"v3"}. Default: the newest that this version of the package knows
(\code{"v4"} since BDR 1.0.20: trained also on networks with missing species, for \code{BDR_NN(..., missnumspec)}; \code{"v3"} is for complete
networks only).}

\item{dest}{The folder in which the file is saved (it is made if it does not exist). Default: the folder of the option \code{BDR.model_dir}
if it is set; otherwise the user data folder of R, \code{tools::R_user_dir("BDR", "data")}, but only in an interactive session and after you have
answered yes to a question. In a non-interactive session without \code{dest} and without the option the function stops. The user data folder is kept small:
when a newer version of a model is saved there, older versions of that model are removed; a folder that you choose yourself is never cleaned.}

\item{overwrite}{Replace a file of the same name that is already in \code{dest} but differs from the model of the package.}

\item{quiet}{If \code{TRUE}, no messages.}

\item{base_url}{The address of the folder that holds the model files: an address that starts with \code{https://} (or \code{file://}) or the
name of a local folder (for a mirror, or a copy that you made). Default: the folder \code{models} of the repository
\url{https://github.com/rsetienne/BDR} (the file is fetched from \code{raw.githubusercontent.com}, first from the branch \code{master}, and if it is not there
from the branch \code{develop}).}
}
\value{
The name of the saved file, invisibly. \code{\link{BDR_NN}} finds the file by itself if it is in the folder of the option \code{BDR.model_dir}
or in the user data folder; otherwise give it with \code{model =}.
}
\description{
Copies a trained model of \code{\link{BDR_NN}} from the BDR repository on GitHub to your computer, after you have asked for it, and checks it against
the checksum that is stored in the package.
}
\details{
The trained models (about 5 MB each) are not part of the package, because a package must be small. Nothing is downloaded when the package is
installed or loaded, and \code{\link{BDR_NN}} never downloads by itself; you call this function once. The file is first saved in a temporary
file and compared with the md5 checksum of the package; a file that does not agree is not kept and the function stops. If there is no internet
connection or the file is not found, the function stops with a message that gives the addresses that were tried. The names of the files are
\code{BDR_NN_<dd_type>_<version>.rds}; \code{\link{BDR_NN}} uses the newest version that it finds.
}
\seealso{
\code{\link{BDR_NN}}
}
\examples{
\dontrun{
# a folder of your choice (nothing is written elsewhere); then BDR_NN finds the model by itself
options(BDR.model_dir = file.path(tempdir(), "BDR_models"))
BDR_nn_download_model("species")
set.seed(1)
# a network with at least 8 tips
net <- BDR_sim(c(10, 30, 1, 3, 0.05, 0.05, 40), age = 1.7, dd_type = "species")$tes
BDR_NN(net, "species")
}
}
