# The trained models of BDR_NN: where they are looked for and how they are downloaded (since 1.0.8).
#
# The GM and NSF model files are not part of the installed package because a package on CRAN must be small. They are kept in the repository's
# `models/` folder, which is listed in .Rbuildignore so `R CMD build` leaves it out of the package.
# BDR_nn_download_model() copies one of them to the computer of the user, but only when the user asks for it:
#   * nothing is downloaded when the package is installed or loaded, in the examples or in the tests;
#   * nothing is written to a folder that the user did not choose: the folder is the argument `dest`, or the option `BDR.model_dir`, or, only in an
#     interactive session and only after a "yes", the user data folder of R (tools::R_user_dir("BDR", "data"));
#   * the default user folder is kept small: when a newer version of a model is saved there, the older versions of that model are removed (a folder that the
#     user chose with `dest` or the option is never cleaned);
#   * the file is first saved in a temporary file and compared with the checksum (md5) that is stored in this package; only a file that agrees is kept;
#   * the address must start with https:// (or be a local folder or a file:// address, for a mirror or for tests); the file is fetched from
#     https://raw.githubusercontent.com/rsetienne/BDR/<branch>/models/<file> (GitHub shows the same file at github.com/rsetienne/BDR/blob/<branch>/models/<file>, but
#     that is a web page; a plain github.com/rsetienne/BDR/models/<file> does not exist);
#   * if there is no internet connection or the file is not there, the function stops with a message that says what to do.

# ---- the family-specific model registry -----------------------------------------------------------------------------------------------
# `ref` is the branch of the repository tried first; the configured fallback branches are then checked.
# A downloaded file is kept only if its MD5 agrees with this registry.
# GM v3 models have 69 inputs and support complete networks; GM v4 and NSF v1 use 70 inputs and support missing species.
BDR_nn_models <- function() {
  data.frame(
    model_id = c("GM_species", "GM_population", "GM_species", "GM_population", "NSF_species", "NSF_population"),
    dd_type = c("species", "population", "species", "population", "species", "population"),
    architecture = c(rep("GM_FULL_COV_MDN", 4), rep("NSF_RQS_COUPLING_V1", 2)),
    version = c("v3", "v3", "v4", "v4", "v1", "v1"),
    ref = rep("NSF", 6),
    file = c("BDR_NN_GM_species_v3.rds", "BDR_NN_GM_population_v3.rds",
             "BDR_NN_GM_species_v4.rds", "BDR_NN_GM_population_v4.rds",
             "BDR_NN_NSF_species_v1.rds", "BDR_NN_NSF_population_v1.rds"),
    md5 = c("372d44d948f6805a438e8a3ed04da237", "e10a08da13f19d72a343783f147a8c29",
            "28fca524abfc993f928e8989ee8619b6", "0396f42921fa54d45f340808bad8cc05",
            "7a34c40ace07503c68ca7401c0aa05fc", "5e0bc4342fdfa9bc7fd493aea68f5274"),
    size = c(5336548, 5337284, 5357544, 5357992, 4080172, 4073248),
    stringsAsFactors = FALSE
  )
}
BDR_nn_models_fallback_refs <- c("develop", "master")
BDR_nn_models_base_url <- function(ref) paste0("https://raw.githubusercontent.com/rsetienne/BDR/", ref, "/models/")
BDR_nn_version_number <- function(v) as.integer(sub("^v", "", v))

# the folder in which BDR_NN looks for downloaded models (and in which BDR_nn_download_model saves them with the consent of the user):
# the option BDR.model_dir, or else the user data folder of R (R >= 4.0.0), or NULL
BDR_nn_model_dir <- function() {
  opt <- getOption("BDR.model_dir")
  if (!is.null(opt)) {
    if (!is.character(opt) || length(opt) != 1L || is.na(opt) || !nzchar(opt)) stop("the option 'BDR.model_dir' must be one folder name (a character string)", call. = FALSE)
    return(path.expand(opt))
  }
  f <- get0("R_user_dir", envir = asNamespace("tools"), inherits = FALSE, mode = "function")
  if (is.null(f)) NULL else f("BDR", "data")
}

# the newest installed GM model of dd_type in the configured model folder; NSF is never selected implicitly
BDR_nn_find_model <- function(dd_type, dir = BDR_nn_model_dir()) {
  if (!dd_type %in% c("species", "population") || is.null(dir) || !dir.exists(dir)) return("")
  pat <- paste0("^BDR_NN_GM_", dd_type, "_v([0-9]+)\\.rds$")
  files <- list.files(dir, pattern = pat)
  if (!length(files)) return("")
  file.path(dir, files[which.max(as.integer(sub(pat, "\\1", files)))])
}
BDR_nn_no_model_message <- function(dd_type, dir = BDR_nn_model_dir()) {
  paste0("No trained GM model for dd_type = '", dd_type, "' was found",
         if (!is.null(dir)) paste0(" (folder searched: ", dir, ").") else ".",
         " Download it with BDR_nn_download_model(\"GM_", dd_type,
         "\"). To use NSF explicitly, download BDR_nn_download_model(\"NSF_", dd_type,
         "\") and pass that ID through the 'model' argument.")
}

# ---- the download --------------------------------------------------------------------------------------------------------------------
#' Download a trained BDR_NN model
#'
#' Downloads one registered model family from the BDR repository and checks its checksum.
#' The file is saved only after you choose a destination.
#'
#' @usage BDR_nn_download_model(model, version = NULL, dest = NULL, overwrite = FALSE,
#'   quiet = FALSE, base_url = NULL)
#' @param model The family-specific ID: \code{"GM_species"}, \code{"GM_population"},
#'   \code{"NSF_species"}, or \code{"NSF_population"}.
#' @param version Optional version. GM models have \code{"v3"} and \code{"v4"}; NSF models start at \code{"v1"}.
#'   The default is the newest registered version for the selected ID.
#' @param dest The folder in which the file is saved. If omitted, the function uses
#'   \code{BDR.model_dir}, or the user data folder of R after consent in an interactive session.
#' @param overwrite Replace a file of the same name in \code{dest} if its checksum differs.
#' @param quiet If \code{TRUE}, suppress progress and saved-file messages.
#' @param base_url Optional HTTPS address, \code{file://} address, or local folder holding model files.
#'   By default the function tries the model's registered branch, then the configured fallback branches.
#' @return The saved model-file path, invisibly.
#' @details Model files are not included in the installed R package. Download a model once;
#'   \code{BDR_NN()} does not download one automatically. The registered MD5 and byte size are checked.
#'   GM files use names such as \code{BDR_NN_GM_species_v4.rds}; NSF files use names such as
#'   \code{BDR_NN_NSF_species_v1.rds}. Choose the architecture explicitly with the model ID.
#' @seealso \code{\link{BDR_NN}}
#' @examples
#' \dontrun{
#' options(BDR.model_dir = file.path(tempdir(), "BDR_models"))
#' BDR_nn_download_model("GM_species")
#' BDR_nn_download_model("NSF_species")
#' set.seed(1)
#' net <- BDR_sim(c(10, 30, 1, 3, 0.05, 0.05, 40), age = 1.7, dd_type = "species")$tes
#' BDR_NN(net, "species", model = "NSF_species")
#' }
#' @export
BDR_nn_download_model <- function(model, version = NULL, dest = NULL, overwrite = FALSE, quiet = FALSE, base_url = NULL) {
  ids <- unique(BDR_nn_models()$model_id)
  if (missing(model) || !is.character(model) || length(model) != 1L || is.na(model) || !model %in% ids)
    stop("'model' must be one of: ", paste(ids, collapse = ", "), call. = FALSE)
  reg <- BDR_nn_models()
  reg <- reg[reg$model_id == model, , drop = FALSE]
  if (!is.null(version)) {
    if (!is.character(version) || length(version) != 1L || is.na(version))
      stop("'version' must be one character string, such as \"v4\"", call. = FALSE)
    known <- reg$version
    reg <- reg[reg$version == version, , drop = FALSE]
    if (!nrow(reg)) stop("no model with version '", version, "' is known for ", model,
                         " (known: ", paste(known, collapse = ", "), ")", call. = FALSE)
  }
  reg <- reg[which.max(BDR_nn_version_number(reg$version)), , drop = FALSE]
  if (is.na(reg$md5[[1L]]) || is.na(reg$size[[1L]]))
    stop("the checksum and size for ", model, " are not registered yet; build and validate the model first", call. = FALSE)
  BDR_nn_download(reg, dest = dest, overwrite = overwrite, quiet = quiet, base_url = base_url)
}
# the work of BDR_nn_download_model for one row `reg` of the list of models (separate, so that the tests can use their own list and answers)
BDR_nn_download <- function(reg, dest = NULL, overwrite = FALSE, quiet = FALSE, base_url = NULL,
                            is_interactive = interactive(), ask = function(msg) utils::askYesNo(msg, default = FALSE), fetch = BDR_nn_fetch) {
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) stop("'overwrite' must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) stop("'quiet' must be TRUE or FALSE", call. = FALSE)
  default <- is.null(base_url)
  if (!default && (!is.character(base_url) || length(base_url) != 1L || is.na(base_url) || !nzchar(base_url))) stop("'base_url' must be one address or folder name", call. = FALSE)
  if (!default && grepl("^http://", base_url, ignore.case = TRUE)) stop("'base_url' must start with https:// (a plain http address is not accepted), or be a local folder", call. = FALSE)
  bases <- if (default) BDR_nn_models_base_url(unique(c(reg$ref, BDR_nn_models_fallback_refs))) else base_url         # the default: the model's registered branch, then the configured fallback branches
  remote <- grepl("^(https|file)://", bases, ignore.case = TRUE)
  srcs <- ifelse(remote, paste0(sub("/+$", "", bases), "/", reg$file), file.path(path.expand(bases), reg$file)); src <- srcs[1]

  # the folder: chosen by the user (dest, option) or, in an interactive session and after a yes, the default folder of R
  chosen <- !is.null(dest) || !is.null(getOption("BDR.model_dir"))
  if (!is.null(dest)) {
    if (!is.character(dest) || length(dest) != 1L || is.na(dest) || !nzchar(dest)) stop("'dest' must be one folder name (a character string)", call. = FALSE)
    dir <- path.expand(dest)
  } else dir <- BDR_nn_model_dir()
  if (is.null(dir)) stop("the user data folder of R is not available in this version of R: give the folder with 'dest'", call. = FALSE)
  target <- file.path(dir, reg$file)

  # a file that is already there and agrees with the checksum: nothing to do
  if (file.exists(target) && !overwrite) {
    if (identical(unname(tools::md5sum(target)), reg$md5)) {
      if (!quiet) message("The model is already there: ", target)
      return(invisible(target))
    }
    stop("the file ", target, " exists but is not the model of this version of the package (checksum differs); use overwrite = TRUE to replace it", call. = FALSE)
  }
  if (!chosen) {
    model_id <- if (!is.null(reg$model_id)) reg$model_id else paste0("GM_", reg$dd_type)
    if (!is_interactive) stop("'dest' is not given and the option 'BDR.model_dir' is not set: nothing is saved in your user folder without your consent. ",
                              "Give a folder, for example BDR_nn_download_model(\"", model_id, "\", dest = \"", dir, "\")", call. = FALSE)
    yes <- ask(paste0("Download the trained model '", reg$file, "' (", format(round(reg$size / 1e6, 1), nsmall = 1), " MB) from\n  ", src, "\nand save it in\n  ", dir, "\n(older versions of this model in that folder are removed) ?"))
    if (!isTRUE(yes)) stop("cancelled: nothing was downloaded or saved", call. = FALSE)
  }

  # get the file in a temporary file, check it, and only then put it in the folder; with the default address the next branch is tried when the file is not found or does not agree
  tmp <- tempfile("BDR_NN_model_", fileext = ".rds"); on.exit(unlink(tmp), add = TRUE)
  problems <- character(0); wrong <- FALSE
  for (k in seq_along(srcs)) {
    if (!quiet) message("Getting ", reg$file, " (", format(round(reg$size / 1e6, 1), nsmall = 1), " MB) from ", srcs[k], " ...")
    problem <- fetch(srcs[k], tmp, remote[k], quiet)
    if (is.null(problem) && !identical(unname(tools::md5sum(tmp)), reg$md5)) { problem <- "the file is not the expected model (checksum differs)"; wrong <- TRUE }
    if (is.null(problem)) { src <- srcs[k]; break }
    problems <- c(problems, paste0(srcs[k], ": ", problem)); unlink(tmp)
  }
  if (length(problems) == length(srcs)) {
    if (wrong) stop("the file is not the expected model (checksum differs): it was not saved. Tried: ", paste(problems, collapse = "; "), call. = FALSE)
    stop("the model could not be downloaded. Tried: ", paste(problems, collapse = "; "), ". Check the internet connection (and that the repository is public and the file exists); ",
         "you can also download the file by hand and give it to BDR_NN with 'model =', or point 'base_url' to a folder that holds it.", call. = FALSE)
  }
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE)) stop("the folder ", dir, " could not be made", call. = FALSE)
  if (!file.copy(tmp, target, overwrite = overwrite) || !identical(unname(tools::md5sum(target)), reg$md5)) {
    if (file.exists(target) && !identical(unname(tools::md5sum(target)), reg$md5)) unlink(target)
    stop("the model could not be saved in ", dir, call. = FALSE)
  }
  if (!chosen) {          # the default user folder of R is kept small and managed by the package: older versions of this model are removed (a folder of the user's own choice is never cleaned)
    model_id <- if (!is.null(reg$model_id)) reg$model_id else paste0("GM_", reg$dd_type)
    pat <- paste0("^BDR_NN_", model_id, "_v([0-9]+)\\.rds$"); found <- list.files(dir, pattern = pat)
    older <- found[as.integer(sub(pat, "\\1", found)) < BDR_nn_version_number(reg$version)]
    if (length(older)) { unlink(file.path(dir, older)); if (!quiet) message("Removed the older version", if (length(older) > 1L) "s", " of this model: ", paste(older, collapse = ", ")) }
  }
  if (!quiet) {
    searched <- BDR_nn_model_dir()                       # the folder in which BDR_NN looks by itself
    found_by_itself <- !is.null(searched) && identical(normalizePath(dir, mustWork = FALSE), normalizePath(searched, mustWork = FALSE))
    message("Saved: ", target)
    if (!found_by_itself) message("Use it with BDR_NN(net, \"", reg$dd_type, "\", model = \"", target, "\"), or set options(BDR.model_dir = \"", dir, "\") so that BDR_NN finds it by itself.")
  }
  invisible(target)
}

# copy or download `src` to `file`; NULL if it worked, else a text that says what went wrong
BDR_nn_fetch <- function(src, file, remote, quiet = TRUE) {
  if (!remote) {
    if (!file.exists(src)) return(paste0("file not found: ", src))
    return(if (file.copy(src, file, overwrite = TRUE)) NULL else "the file could not be copied")
  }
  old <- options(timeout = max(600, getOption("timeout"))); on.exit(options(old), add = TRUE)       # 5 MB on a slow line; restored when the function ends
  warn <- character(0)         # download.file warns (for example "HTTP status was '404 Not Found'") and then stops: keep the text for the message, do not let it leak out
  res <- tryCatch(withCallingHandlers(utils::download.file(src, file, mode = "wb", quiet = quiet),
                                      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }), error = function(e) e)
  warn <- warn[!grepl("downloaded length", warn, fixed = TRUE)]
  if (inherits(res, "error")) return(paste(unique(c(conditionMessage(res), warn)), collapse = "; "))
  if (!identical(as.integer(res), 0L) || !file.exists(file)) return("the download did not finish")
  NULL
}


