# NSF/GM model selection and inference dispatch.
# The Gaussian-mixture (GM) functions are BDR_nn_forward_GM(), BDR_nn_logp_GM() and BDR_nn_sample_i_GM() in R/bdr_nn.R; the neural spline flow (NSF)
# functions are in R/bdr_nsf.R. The functions below choose between them, and find the installed model files. Every function is defined once
# (since 1.0.30; before, this file redefined functions of R/bdr_nn.R and R/bdr_nn_download.R, which worked only because of the order in which R reads the files).

BDR_nn_is_nsf <- function(model) identical(model$architecture, "NSF_RQS_COUPLING_V1")

# Files that BDR 1.0.8 to 1.0.20 saved under the old names (BDR_NN_species_v4.rds and so on) are the GM files with the same bytes (the same md5),
# so they are found too: a user who downloaded a model before the GM/NSF names were introduced does not have to download it again.
BDR_nn_legacy_file <- function(file) sub("^BDR_NN_GM_", "BDR_NN_", file)

BDR_nn_find_named_model <- function(model_id, dir = BDR_nn_model_dir()) {
  reg <- BDR_nn_models(); reg <- reg[reg$model_id == model_id, , drop = FALSE]
  if (!nrow(reg)) return("")
  reg <- reg[order(BDR_nn_version_number(reg$version), decreasing = TRUE), , drop = FALSE]
  for (i in seq_len(nrow(reg))) {
    f <- system.file("extdata", reg$file[[i]], package = "BDR")
    if (nzchar(f)) return(f)
    if (!is.null(dir) && dir.exists(dir)) {
      for (fn in unique(c(reg$file[[i]], BDR_nn_legacy_file(reg$file[[i]])))) {
        f <- file.path(dir, fn)
        if (file.exists(f)) return(f)
      }
    }
  }
  ""
}

# The model that BDR_NN() uses when 'model' is not given (since 1.0.31): the newest NSF model of dd_type in the model folder; if there is none, the newest GM
# model (also under the names of BDR 1.0.20 and earlier); then a model installed with the package (none at present). Up to 1.0.30 only GM was used.
BDR_nn_find_model <- function(dd_type, dir = BDR_nn_model_dir()) {
  if (!dd_type %in% c("species", "population")) return("")
  if (!is.null(dir) && dir.exists(dir)) {
    pat_nsf <- paste0("^BDR_NN_NSF_", dd_type, "_v([0-9]+)\\.rds$")
    files <- list.files(dir, pattern = pat_nsf)
    if (length(files)) return(file.path(dir, files[which.max(as.integer(sub(pat_nsf, "\\1", files)))]))
    pat <- paste0("^BDR_NN_(GM_)?", dd_type, "_v([0-9]+)\\.rds$")      # BDR_NN_GM_species_v4.rds, or the old name BDR_NN_species_v4.rds
    files <- list.files(dir, pattern = pat)
    if (length(files)) {
      v <- as.integer(sub(pat, "\\2", files)); gm <- grepl("^BDR_NN_GM_", files)
      return(file.path(dir, files[order(-v, !gm)[1]]))                 # the newest version; of two names of the same version, the GM name
    }
  }
  reg <- BDR_nn_models()
  for (fam in c("NSF_", "GM_")) {
    r <- reg[reg$model_id == paste0(fam, dd_type), , drop = FALSE]
    r <- r[order(BDR_nn_version_number(r$version), decreasing = TRUE), , drop = FALSE]
    for (i in seq_len(nrow(r))) {
      f <- system.file("extdata", r$file[[i]], package = "BDR")
      if (nzchar(f)) return(f)
    }
  }
  ""
}

BDR_nn_no_model_message <- function(dd_type, dir = BDR_nn_model_dir()) {
  paste0("No trained model for dd_type = '", dd_type, "' was found",
         if (!is.null(dir)) paste0(" (folder searched: ", dir, ").") else ".",
         " Download the default model, the neural spline flow, with BDR_nn_download_model(\"NSF_", dd_type,
         "\"), or the Gaussian mixture with BDR_nn_download_model(\"GM_", dd_type, "\").")
}

# When BDR_NN() falls back on a GM model because no NSF model is installed, it says so once per session and dd_type.
BDR_nn_state <- new.env(parent = emptyenv())
BDR_nn_note_fallback <- function(file, dd_type) {
  if (grepl("^BDR_NN_NSF_", basename(file))) return(invisible(FALSE))
  key <- paste0("fallback_", dd_type)
  if (isTRUE(BDR_nn_state[[key]])) return(invisible(FALSE))
  BDR_nn_state[[key]] <- TRUE
  message("BDR_NN() uses the Gaussian mixture (GM) model ", basename(file), ", because no neural spline flow (NSF) model for dd_type = '", dd_type,
          "' was found. Since BDR 1.0.31 NSF is the default; download it with BDR_nn_download_model(\"NSF_", dd_type,
          "\"), or choose GM explicitly with model = \"GM_", dd_type, "\". (This note is shown once per session.)")
  invisible(TRUE)
}

BDR_nn_load_model <- function(model, dd_type) {
  if (is.null(model)) {
    model <- BDR_nn_find_model(dd_type)
    if (!nzchar(model)) stop(BDR_nn_no_model_message(dd_type), call. = FALSE)
    BDR_nn_note_fallback(model, dd_type)
  } else if (is.character(model) && length(model) == 1L &&
             model %in% BDR_nn_models()$model_id) {
    model_id <- model
    model <- BDR_nn_find_named_model(model_id)
    if (!nzchar(model)) stop("model '", model_id, "' is not downloaded; run BDR_nn_download_model(\"",
                              model_id, "\") first", call. = FALSE)
  }
  if (is.character(model)) {
    if (!file.exists(model)) stop("model file not found: ", model)
    model <- readRDS(model)
  }
  if (!inherits(model, "bdr_nn_model")) stop("'model' is not a BDR_NN model (see BDR_nn_build_model)")
  if (model$dd_type != dd_type) stop("the model was trained for dd_type = '", model$dd_type, "', not '", dd_type, "'")
  model
}

# BDR_nn_posterior() continues to build one forward-pass object per member.
# For NSF these objects carry the conditioned input and member weights; the
# existing draw_z() then reaches this sampler through BDR_nn_sample_i().
BDR_nn_forward <- function(m, X) {
  if (!BDR_nn_is_nsf(m)) return(BDR_nn_forward_GM(m, X))
  list(nsf_member = m, nsf_X = X)
}

BDR_nn_logp <- function(m, X, Z) {
  if (!BDR_nn_is_nsf(m)) return(BDR_nn_logp_GM(m, X, Z))
  BDR_nn_nsf_logp(m, X, Z)
}

BDR_nn_sample_i <- function(fw, i, n, D = 7) {
  if (!length(fw) || is.null(fw[[1L]]$nsf_member)) return(BDR_nn_sample_i_GM(fw, i, n, D = D))
  nm <- length(fw); D <- fw[[1L]]$nsf_member$D
  who <- sample.int(nm, n, replace = TRUE)
  X <- fw[[1L]]$nsf_X[i, ]
  out <- matrix(0, n, D)
  for (k in seq_len(nm)) {
    ids <- which(who == k)
    if (length(ids)) out[ids, ] <- BDR_nn_nsf_sample_member(fw[[k]]$nsf_member, X, length(ids))
  }
  out[sample.int(n), , drop = FALSE]
}



