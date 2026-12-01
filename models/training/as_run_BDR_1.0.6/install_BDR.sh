#!/bin/bash
# Installs the R packages (Rcpp, BH, deSolve, Matrix, DDD from CRAN, and BDR 1.0.6 from the tarball) into a personal library.  Run it ONCE, by hand, on an
# interactive node of Habrok (the wiki asks for the interactive nodes when something has to be compiled), from the folder that contains BDR_1.0.6.tar.gz:
#     srun --time=01:00:00 --cpus-per-task=2 --mem=4GB --pty bash
#     bash install_BDR.sh
# It uses the R_MODULE and BDR_LIB of config.sh (R/4.5.1-gfbf-2025a and $HOME/R/BDR_lib_R451 unless you changed them).  Use a library folder that is new for this R version:
# packages compiled under an older R may not load under a newer one.  If BDR 1.0.6 or an older BDR is already installed there, running it again just reinstalls BDR.
set -e
cd "$(dirname "$0")"; source ./config.sh
mkdir -p "$BDR_LIB"; module purge; module load "$R_MODULE"; export R_LIBS_USER="$BDR_LIB"
TARBALL=${1:-BDR_1.0.6.tar.gz}
[ -f "$TARBALL" ] || { echo "cannot find $TARBALL (give it as the first argument)"; exit 1; }
Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); lib <- Sys.getenv("R_LIBS_USER");
            need <- setdiff(c("Rcpp", "BH", "deSolve", "Matrix", "DDD"), rownames(installed.packages(lib.loc = c(lib, .libPaths()))));
            if (length(need)) install.packages(need, lib = lib, Ncpus = 2)'
R CMD INSTALL --library="$BDR_LIB" "$TARBALL"
# a quick test: the version, one simulated network, and its 69 numbers
Rscript -e '.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths())); library(BDR); cat("BDR", as.character(packageVersion("BDR")), "\n"); set.seed(1);
            s <- BDR:::bdr_sim_tes(c(10, 30, 1, 3, 0.05, 0.05, 40), age = 1, soc = 2, dd_type = "species", maxtries = 1000); cat("status:", s$status, " tips:", s$n_extant, "\n");
            f <- bdr_nn_features(s$tes); cat("features:", length(f), " first four:", paste(round(f[1:4], 4), collapse = " "), "\n");
            set.seed(1); s2 <- BDR:::bdr_sim_tes(c(40, 500, 0.5, 5, 0.5, 0.5, 400), age = 1, soc = 2, dd_type = "species", maxtries = 1000, max_species = 5); cat("species cap:", s2$status, "\n");
            p <- BDR:::bdr_nn_lognormal_prior(); cat("lognormal prior, mu: meanlog", round(p$meanlog[3], 3), " sdlog", round(p$sdlog[3], 3), "\n")'
echo "expected:"; echo "BDR 1.0.6"; echo "status: ok  tips: 34"; echo "features: 69  first four: 3.5264 1.9459 1.6094 0.1765"; echo "species cap: too many species"; echo "lognormal prior, mu: meanlog -1.151  sdlog 1.762"
echo "If the numbers differ, stop and do not submit anything."
