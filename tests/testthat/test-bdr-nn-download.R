# Downloading the trained models of BDR_NN (BDR_nn_download_model, since 1.0.8).  None of these tests uses the internet: the "download" is a copy from a
# local folder or from a file:// address, and every file is written in a temporary folder.  The tests never call BDR_nn_download_model() without `dest`
# (in an interactive session that would ask a question); the choice of the folder is tested with BDR_nn_download(), which takes the answers as arguments.

# run `code` with some options set, and put the old options back
with_options <- function(opts, code) { old <- options(opts); on.exit(options(old)); force(code) }
with_env <- function(var, value, code) { old <- Sys.getenv(var, unset = NA); do.call(Sys.setenv, stats::setNames(list(value), var))
  on.exit(if (is.na(old)) Sys.unsetenv(var) else do.call(Sys.setenv, stats::setNames(list(old), var))); force(code) }
new_dir <- function(prefix = "bdr_dl_") { d <- tempfile(prefix); dir.create(d); d }
# a folder with one fake model file and the row of the list of models that describes it (the download logic does not need a real model)
fake_model <- function(content = "a fake model file", version = "v9", dd_type = "species") {
  model_id <- paste0("GM_", dd_type)
  src <- new_dir("bdr_src_")
  fn <- paste0("BDR_NN_", model_id, "_", version, ".rds")
  f <- file.path(src, fn); writeLines(content, f)
  list(src = src, file = f,
       reg = data.frame(model_id = model_id, dd_type = dd_type, architecture = "GM_FULL_COV_MDN",
                        version = version, ref = paste0("models-", version), file = fn,
                        md5 = unname(tools::md5sum(f)), size = file.size(f), stringsAsFactors = FALSE))
}
file_url <- function(path) paste0("file://", normalizePath(path, winslash = "/"))
count_warnings <- function(expr) { n <- 0L; tryCatch(withCallingHandlers(expr, warning = function(w) { n <<- n + 1L; invokeRestart("muffleWarning") }), error = function(e) NULL); n }

test_that("the family model registry is complete and well formed", {
  reg <- BDR_nn_models()
  expect_true(all(c("model_id", "dd_type", "architecture", "version", "ref", "file", "md5", "size") %in% names(reg)))
  expect_false(anyDuplicated(paste(reg$model_id, reg$version)) > 0)
  expect_false(anyDuplicated(reg$file) > 0)
  expect_identical(reg$file, paste0("BDR_NN_", reg$model_id, "_", reg$version, ".rds"))
  expect_true(all(grepl("^[0-9a-f]{32}$", reg$md5[!is.na(reg$md5)])))
  gm <- reg[grepl("^GM_", reg$model_id), , drop = FALSE]
  nsf <- reg[grepl("^NSF_", reg$model_id), , drop = FALSE]
  expect_true(all(!is.na(gm$md5))); expect_true(all(gm$size > 1e6))
  expect_true(all(!is.na(nsf$md5))); expect_true(all(nsf$size > 1e6))
  expect_identical(nsf$md5, c("c2dbf9ba80092b53f9721da0fdccec1b", "cf691f5c6bb84e8655d8042e74f70a60"))
  expect_identical(nsf$size, c(4057208, 4061156))
  expect_identical(nsf$version, c("v2", "v2"))                                       # NSF v1 was removed in 1.0.32
  expect_error(BDR_nn_download_model("NSF_species", version = "v1", dest = new_dir(), quiet = TRUE), "no model with version .v1. is known")
  expect_setequal(unique(gm$model_id), c("GM_species", "GM_population"))
  expect_setequal(unique(nsf$model_id), c("NSF_species", "NSF_population"))
  for (v in unique(reg$version)) expect_setequal(reg$dd_type[reg$version == v], c("species", "population"))
  expect_identical(BDR_nn_version_number(c("v3", "v12")), c(3L, 12L))
  expect_identical(BDR_nn_models_base_url("master"), "https://raw.githubusercontent.com/rsetienne/BDR/master/models/")
  expect_identical(BDR_nn_models_base_url(c("master", "develop")), paste0("https://raw.githubusercontent.com/rsetienne/BDR/", c("master", "develop"), "/models/"))
  expect_identical(unique(reg$ref), "master")
  expect_identical(BDR_nn_models_fallback_refs, c("develop", "master"))
  expect_error(BDR_nn_download_model("species"), "'model' must be one of")
  expect_error(BDR_nn_download_model("population"), "'model' must be one of")
  expect_error(BDR_nn_download_model(dd_type = "species"), "unused argument")
  expect_error(BDR_nn_download_model("NSF_species", dest = new_dir(), base_url = new_dir(), quiet = TRUE), "the model could not be downloaded")
})

test_that("the folder in which BDR_NN looks for a downloaded model: the option, else the user data folder of R", {
  d <- new_dir(); expect_identical(with_options(list(BDR.model_dir = d), BDR_nn_model_dir()), path.expand(d))
  for (bad in list(c("a", "b"), "", NA_character_, 1)) expect_error(with_options(list(BDR.model_dir = bad), BDR_nn_model_dir()), "BDR.model_dir")
  u <- with_options(list(BDR.model_dir = NULL), BDR_nn_model_dir()); expect_true(is.null(u) || (is.character(u) && length(u) == 1L && grepl("BDR", u)))
})

test_that("BDR_nn_find_model takes the newest version, in numeric order, and ignores other files", {
  d <- new_dir(); expect_identical(BDR_nn_find_model("species", d), "")                          # an empty folder
  expect_identical(BDR_nn_find_model("species", file.path(d, "not_there")), ""); expect_identical(BDR_nn_find_model("species", NULL), "")
  for (f in c("BDR_NN_GM_species_v2.rds", "BDR_NN_GM_species_v10.rds", "BDR_NN_GM_species_v3.rds", "BDR_NN_GM_population_v4.rds",
              "BDR_NN_GM_species_v3.rds.part", "BDR_NN_GM_species_vX.rds", "BDR_NN_GM_species_production.rds", "other.rds")) writeLines("x", file.path(d, f))
  expect_identical(basename(BDR_nn_find_model("species", d)), "BDR_NN_GM_species_v10.rds")            # v10 is newer than v3 (alphabetical order would say v3)
  expect_identical(basename(BDR_nn_find_model("population", d)), "BDR_NN_GM_population_v4.rds")
  # since 1.0.31 an NSF model is taken first, whatever the GM versions; of several NSF versions the newest
  for (f in c("BDR_NN_NSF_species_v2.rds", "BDR_NN_NSF_species_v1.rds", "BDR_NN_NSF_species_v2.rds.part")) writeLines("x", file.path(d, f))
  expect_identical(basename(BDR_nn_find_model("species", d)), "BDR_NN_NSF_species_v2.rds")
  expect_identical(basename(BDR_nn_find_model("population", d)), "BDR_NN_GM_population_v4.rds")         # no NSF model for the population: GM
})

test_that("BDR_NN without a model gives a message that names the download function; with a downloaded model in the folder it finds it by itself", {
  msg <- BDR_nn_no_model_message("population", dir = NULL)
  expect_match(msg, "BDR_nn_download_model(\"NSF_population\")", fixed = TRUE); expect_match(msg, "BDR_nn_download_model(\"GM_population\")", fixed = TRUE)
  net8 <- BDR_newick2net("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);")
  d <- new_dir("bdr_models_")
  err <- with_options(list(BDR.model_dir = d), tryCatch(BDR_NN(net8, "species", n_draws = 10), error = function(e) conditionMessage(e)))
  expect_match(err, "No trained model for dd_type = 'species'"); expect_match(err, "BDR_nn_download_model(\"NSF_species\")", fixed = TRUE); expect_match(err, d, fixed = TRUE)
  # a (toy) model saved under the name that BDR_nn_download_model uses
  make_net <- function(seed) { set.seed(seed)
    for (i in 1:50) { s <- BDR_sim_tes(c(10, 30, 1, 3, 0.05, 0.05, 40), age = 1.7, soc = 2, dd_type = "species", maxtries = 1000); if (s$status == "ok" && s$n_extant >= 8) return(s$tes) }
    stop("no network") }
  ref <- t(vapply(1:40, function(i) BDR_nn_features(make_net(100 + i)), numeric(69)))
  BDR_nn_build_model(test_path("nn_toy"), "species", ref, info = list(note = "toy"), file = file.path(d, "BDR_NN_GM_species_v1.rds"))
  # only a GM model in the folder: BDR_NN uses it, and says once per session that NSF is the default and how to get it
  rm(list = ls(BDR:::BDR_nn_state), envir = BDR:::BDR_nn_state)
  expect_message(r1 <- with_options(list(BDR.model_dir = d), BDR_NN(net8, "species", n_draws = 20, seed = 1, check = FALSE)),
                 "uses the Gaussian mixture \\(GM\\) model BDR_NN_GM_species_v1.rds.*BDR_nn_download_model\\(\"NSF_species\"\\)")
  expect_identical(r1$model_family, "GM")
  expect_silent(r1b <- with_options(list(BDR.model_dir = d), BDR_NN(net8, "species", n_draws = 20, seed = 1, check = FALSE)))   # not a second time
  r2 <- BDR_NN(net8, "species", model = file.path(d, "BDR_NN_GM_species_v1.rds"), n_draws = 20, seed = 1, check = FALSE)
  expect_identical(r1$draws, r2$draws); expect_identical(r1b$draws, r2$draws)
  # the population model is not there, and a species model is refused for the population
  expect_match(with_options(list(BDR.model_dir = d), tryCatch(BDR_NN(net8, "population", n_draws = 10), error = function(e) conditionMessage(e))), "No trained model for dd_type = 'population'")
})

test_that("the folder of the download: dest, or the option (the choices of the user); messages", {
  m <- fake_model()
  # dest given: the folder is made, the file is saved, the checksum agrees
  dest <- file.path(new_dir(), "a", "b"); dir.create(dest, recursive = TRUE); writeLines("older", file.path(dest, "BDR_NN_GM_species_v8.rds"))
  p <- BDR_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE)
  expect_identical(p, file.path(dest, m$reg$file)); expect_identical(unname(tools::md5sum(p)), m$reg$md5)
  expect_true(file.exists(file.path(dest, "BDR_NN_GM_species_v8.rds")))                   # a folder that the user chose is never cleaned
  # messages (not quiet): what is fetched, where it is saved, and how to use it when BDR_NN does not look there by itself
  d2 <- new_dir(); msgs <- character(0)
  with_options(list(BDR.model_dir = NULL), withCallingHandlers(BDR_nn_download(m$reg, dest = d2, base_url = m$src), message = function(e) { msgs <<- c(msgs, conditionMessage(e)); invokeRestart("muffleMessage") }))
  expect_true(any(grepl("Getting BDR_NN_GM_species_v9.rds", msgs))); expect_true(any(grepl("Saved:", msgs))); expect_true(any(grepl("options(BDR.model_dir", msgs, fixed = TRUE)))
  # the option set, dest not given: the option is the choice of the user, so no question is asked (also not in an interactive session)
  d3 <- new_dir()
  p3 <- with_options(list(BDR.model_dir = d3), BDR_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = TRUE, ask = function(msg) stop("asked")))
  expect_identical(normalizePath(dirname(p3)), normalizePath(d3))
  # and BDR_NN finds it there
  expect_identical(with_options(list(BDR.model_dir = d3), basename(BDR_nn_find_model("species"))), m$reg$file)
})

test_that("neither dest nor the option: only an interactive yes saves in the user data folder of R; non-interactive and a no write nothing", {
  skip_if(is.null(get0("R_user_dir", envir = asNamespace("tools"), inherits = FALSE, mode = "function")), "tools::R_user_dir needs R >= 4.0.0")
  m <- fake_model(); home <- new_dir("bdr_home_")
  # the user data folder is pointed to a temporary folder (R_USER_DATA_DIR), so that the test never writes in the real one
  with_env("R_USER_DATA_DIR", home, with_options(list(BDR.model_dir = NULL), {
    udir <- BDR_nn_model_dir(); expect_true(startsWith(udir, home))                                                                                  # really inside the temporary folder (as built from R_USER_DATA_DIR)
    expect_error(BDR_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = FALSE), "without your consent")   # non-interactive: stop
    expect_false(dir.exists(udir))
    q <- NULL; expect_error(BDR_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = TRUE, ask = function(msg) { q <<- msg; FALSE }), "cancelled")   # a no
    expect_false(dir.exists(udir)); expect_match(q, m$reg$file, fixed = TRUE); expect_match(q, udir, fixed = TRUE); expect_match(q, m$src, fixed = TRUE); expect_match(q, "older versions", fixed = TRUE)         # the question names file, address, folder, and the clean-up
    expect_error(BDR_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = TRUE, ask = function(msg) NA), "cancelled")                     # closing the question
    expect_false(dir.exists(udir))
    # a yes; the folder holds an older version (v8) and a newer one (v10) of this model, the other model, and an unrelated file: only the older version of this model is removed
    dir.create(udir, recursive = TRUE); keep <- c("BDR_NN_GM_species_v10.rds", "BDR_NN_GM_population_v1.rds", "notes.txt")
    for (f in c("BDR_NN_GM_species_v8.rds", "BDR_NN_GM_species_v2.rds", keep)) writeLines("x", file.path(udir, f))
    msgs <- character(0)
    p <- withCallingHandlers(BDR_nn_download(m$reg, base_url = m$src, is_interactive = TRUE, ask = function(msg) TRUE),
                             message = function(e) { msgs <<- c(msgs, conditionMessage(e)); invokeRestart("muffleMessage") })
    expect_identical(p, file.path(udir, m$reg$file)); expect_true(file.exists(p)); expect_identical(unname(tools::md5sum(p)), m$reg$md5)
    expect_false(any(file.exists(file.path(udir, c("BDR_NN_GM_species_v8.rds", "BDR_NN_GM_species_v2.rds"))))); expect_true(all(file.exists(file.path(udir, keep))))
    expect_true(any(grepl("Removed the older versions", msgs)))
    expect_identical(basename(BDR_nn_find_model("species")), "BDR_NN_GM_species_v10.rds")                                                                      # BDR_NN uses the newest version in the folder (v10 here)
    file.remove(file.path(udir, "BDR_NN_GM_species_v10.rds")); expect_identical(basename(BDR_nn_find_model("species")), m$reg$file)                            # without it, the one just saved
  }))
})

test_that("a file that is not what the package expects is refused and leaves nothing behind", {
  m <- fake_model(); bad <- m$reg; bad$md5 <- "00000000000000000000000000000000"
  dest <- file.path(new_dir(), "never_made")
  expect_error(BDR_nn_download(bad, dest = dest, base_url = m$src, quiet = TRUE), "checksum differs")          # the checksum is checked before the folder is made
  expect_false(dir.exists(dest))
  expect_error(BDR_nn_download(m$reg, dest = dest, base_url = file.path(new_dir(), "no_such_folder"), quiet = TRUE), "could not be downloaded")
  expect_false(dir.exists(dest))
  expect_error(BDR_nn_download(m$reg, dest = dest, base_url = "http://example.org/models/", quiet = TRUE), "https")          # plain http is not accepted
  expect_error(BDR_nn_download(m$reg, dest = c("a", "b"), base_url = m$src), "'dest'"); expect_error(BDR_nn_download(m$reg, dest = "", base_url = m$src), "'dest'")
  expect_error(BDR_nn_download(m$reg, dest = dest, base_url = m$src, overwrite = NA), "'overwrite'"); expect_error(BDR_nn_download(m$reg, dest = dest, base_url = m$src, quiet = "yes"), "'quiet'")
  expect_error(BDR_nn_download(m$reg, dest = dest, base_url = c(m$src, m$src)), "'base_url'")
  expect_false(dir.exists(dest))
})

test_that("a file that is already there is recognised and replaced only with overwrite = TRUE", {
  m <- fake_model(); dest <- new_dir(); target <- file.path(dest, m$reg$file)
  BDR_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE)
  # already there and correct: nothing is fetched (the address is not even looked at), a message says so
  expect_message(p <- BDR_nn_download(m$reg, dest = dest, base_url = file.path(new_dir(), "no_such_folder")), "already there"); expect_identical(p, target)
  # there but different: refused, the file is not touched; with overwrite = TRUE it is replaced
  writeLines("damaged", target); damaged <- unname(tools::md5sum(target))
  expect_error(BDR_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE), "overwrite = TRUE")
  expect_identical(unname(tools::md5sum(target)), damaged)
  BDR_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE, overwrite = TRUE)
  expect_identical(unname(tools::md5sum(target)), m$reg$md5)
})

test_that("download from a file:// address: the download code is used, the timeout option is restored, no warning leaks out, a missing file gives a clear error", {
  skip_on_os("windows")                    # file:// addresses with drive letters and spaces are not worth the trouble; the code path is the same as for https
  m <- fake_model(); dest <- new_dir()
  with_options(list(timeout = 77), {
    p <- BDR_nn_download(m$reg, dest = dest, base_url = file_url(m$src), quiet = TRUE)
    expect_identical(unname(tools::md5sum(p)), m$reg$md5); expect_identical(getOption("timeout"), 77)
    d2 <- new_dir()
    p2 <- BDR_nn_download(m$reg, dest = d2, base_url = paste0(file_url(m$src), "/"), quiet = TRUE); expect_true(file.exists(p2))             # a trailing slash does no harm
    gone <- paste0(file_url(new_dir()), "/not_there")
    expect_error(BDR_nn_download(m$reg, dest = file.path(new_dir(), "x"), base_url = gone, quiet = TRUE), "could not be downloaded")
    expect_identical(count_warnings(BDR_nn_download(m$reg, dest = file.path(new_dir(), "x"), base_url = gone, quiet = TRUE)), 0L)
    expect_identical(getOption("timeout"), 77)
  })
  # the checksum is checked on a file that comes in this way too
  bad <- m$reg; bad$md5 <- "00000000000000000000000000000000"; d3 <- file.path(new_dir(), "never_made")
  expect_error(BDR_nn_download(bad, dest = d3, base_url = file_url(m$src), quiet = TRUE), "checksum differs"); expect_false(dir.exists(d3))
})

test_that("BDR_nn_download_model (the exported function): the version is checked, and the file of the package list is verified against its checksum", {
  expect_error(BDR_nn_download_model("GM_species", version = "v99", dest = new_dir()), "no model with version 'v99'")
  expect_error(BDR_nn_download_model("GM_species", version = 3, dest = new_dir()), "character string")
  expect_error(BDR_nn_download_model("species"), "'model' must be one of")
  expect_error(BDR_nn_download_model("population"), "'model' must be one of")
  expect_error(BDR_nn_download_model("neither"), "'model' must be one of")
  # a file with the right name but the wrong content (not the model of the package): refused by the checksum of the package, nothing saved
  # (the default is the newest version of the list; since 1.0.20 that is v4, and v3 is fetched only when asked for)
  reg <- BDR_nn_models(); reg <- reg[reg$model_id == "GM_population", ]; newest <- reg[which.max(BDR_nn_version_number(reg$version)), ]
  src <- new_dir("bdr_src_"); for (f in reg$file) writeLines("not the model", file.path(src, f)); dest <- file.path(new_dir(), "never_made")
  expect_error(BDR_nn_download_model("GM_population", dest = dest, base_url = src, quiet = TRUE), "checksum differs")
  for (v in reg$version) expect_error(BDR_nn_download_model("GM_population", version = v, dest = dest, base_url = src, quiet = TRUE), "checksum differs")
  expect_false(dir.exists(dest))
  e_new <- tryCatch(BDR_nn_download_model("GM_population", dest = dest, base_url = new_dir("bdr_empty_"), quiet = TRUE), error = function(e) conditionMessage(e))
  expect_match(e_new, newest$file, fixed = TRUE)
  expect_true("v4" %in% BDR_nn_models()$version); expect_identical(newest$version, "v4")
  e_v3 <- tryCatch(BDR_nn_download_model("GM_population", version = "v3", dest = dest, base_url = new_dir("bdr_empty_"), quiet = TRUE), error = function(e) conditionMessage(e))
  expect_match(e_v3, "BDR_NN_GM_population_v3.rds", fixed = TRUE); expect_false(grepl("_v4.rds", e_v3, fixed = TRUE)); expect_false(dir.exists(dest))
  # a folder that does not hold the file: a message that gives the address and says what to do
  err <- tryCatch(BDR_nn_download_model("GM_species", dest = dest, base_url = new_dir("bdr_empty_"), quiet = TRUE), error = function(e) conditionMessage(e))
  expect_match(err, "could not be downloaded"); expect_match(err, "model =", fixed = TRUE); expect_false(dir.exists(dest))
})

test_that("the default address: the main branch first, then the development branch; the first file that agrees with the checksum is kept (no internet: the fetch is simulated)", {
  m <- fake_model(); m$reg$ref <- "master"; asked <- character(0); dest <- file.path(new_dir(), "d")
  base <- "https://raw.githubusercontent.com/rsetienne/BDR/"
  # the file is on develop only: master gives 'not found'
  fetch_dev <- function(src, file, remote, quiet) { asked <<- c(asked, src); if (!grepl("/develop/", src, fixed = TRUE)) return("HTTP status was '404 Not Found'"); file.copy(m$file, file, overwrite = TRUE); NULL }
  p <- BDR_nn_download(m$reg, dest = dest, quiet = TRUE, fetch = fetch_dev)
  expect_identical(asked, paste0(base, c("master", "develop"), "/models/", m$reg$file)); expect_true(file.exists(p)); expect_identical(unname(tools::md5sum(p)), m$reg$md5)
  # the file is on master: develop is not asked
  asked <- character(0); dest2 <- file.path(new_dir(), "d")
  fetch_master <- function(src, file, remote, quiet) { asked <<- c(asked, src); file.copy(m$file, file, overwrite = TRUE); NULL }
  BDR_nn_download(m$reg, dest = dest2, quiet = TRUE, fetch = fetch_master); expect_identical(asked, paste0(base, "master/models/", m$reg$file))
  # master has a different file under that name: it is refused by the checksum and develop is tried
  asked <- character(0); dest3 <- file.path(new_dir(), "d"); other <- tempfile(); writeLines("an older or different file", other)
  fetch_wrong <- function(src, file, remote, quiet) { asked <<- c(asked, src); file.copy(if (grepl("/master/", src, fixed = TRUE)) other else m$file, file, overwrite = TRUE); NULL }
  p3 <- BDR_nn_download(m$reg, dest = dest3, quiet = TRUE, fetch = fetch_wrong); expect_length(asked, 2L); expect_identical(unname(tools::md5sum(p3)), m$reg$md5)
  # nothing found anywhere: one error that lists both addresses; nothing is saved
  asked <- character(0); dest4 <- file.path(new_dir(), "never_made")
  fetch_none <- function(src, file, remote, quiet) { asked <<- c(asked, src); "HTTP status was '404 Not Found'" }
  err <- tryCatch(BDR_nn_download(m$reg, dest = dest4, quiet = TRUE, fetch = fetch_none), error = function(e) conditionMessage(e))
  expect_match(err, "could not be downloaded"); expect_match(err, "/master/models/", fixed = TRUE); expect_match(err, "/develop/models/", fixed = TRUE); expect_match(err, "404"); expect_false(dir.exists(dest4))
  # wrong on both: the error is the checksum error
  fetch_bad <- function(src, file, remote, quiet) { file.copy(other, file, overwrite = TRUE); NULL }
  expect_error(BDR_nn_download(m$reg, dest = file.path(new_dir(), "never_made"), quiet = TRUE, fetch = fetch_bad), "checksum differs")
  # an address given by the user is the only one that is tried
  asked <- character(0); expect_error(BDR_nn_download(m$reg, dest = file.path(new_dir(), "x"), base_url = "https://example.org/models", quiet = TRUE, fetch = fetch_none), "could not be downloaded")
  expect_identical(asked, paste0("https://example.org/models/", m$reg$file))
})


