#!/bin/bash
# Installs the R packages (Rcpp, BH, deSolve, Matrix, DDD from CRAN, and BDR) into a personal library and tests the result.  Run it ONCE, by hand, on an interactive node of
# Habrok (the wiki asks for the interactive nodes when something has to be compiled):
#     srun --time=01:00:00 --cpus-per-task=2 --mem=4GB --pty bash
#     bash install_BDR.sh                    # BDR from the repository that this folder is in (it is models/training/v4/ of the BDR repository)
#     bash install_BDR.sh /path/to/BDR_x.y.z.tar.gz     # or BDR from a tarball
#     bash install_BDR.sh /path/to/BDR-folder           # or from a folder that has DESCRIPTION (it is built first, like a tarball, without the vignette)
# With no argument it looks, in this order, at the variable BDR_SRC, at the repository root three folders up (it must have a DESCRIPTION with "Package: BDR"), and at a file
# BDR_*.tar.gz in this folder.  Version 4 needs BDR 1.0.18 or later: check_BDR.R tests that the package gives the numbers that the run needs.
# It uses the R_MODULE and BDR_LIB of config.sh (R/4.5.1-gfbf-2025a and $HOME/R/BDR_lib_R451 unless you changed them).  Use a library folder that is new for this R version:
# packages compiled under an older R may not load under a newer one.  If BDR is already installed there, running it again just reinstalls BDR.
set -e
cd "$(dirname "$0")"; HERE=$PWD; source ./config.sh
mkdir -p "$BDR_LIB"; if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$BDR_LIB"
is_bdr_dir() { [ -f "$1/DESCRIPTION" ] && grep -q '^Package: BDR' "$1/DESCRIPTION"; }
SRC=${1:-$BDR_SRC}
if [ -z "$SRC" ]; then
  if is_bdr_dir "$HERE/../../.."; then SRC=$(cd "$HERE/../../.." && pwd)
  else SRC=$(ls -t "$HERE"/BDR_*.tar.gz 2>/dev/null | head -n 1); fi
fi
[ -n "$SRC" ] && { [ -f "$SRC" ] || is_bdr_dir "$SRC"; } || { echo "cannot find BDR: give a tarball or a folder as the first argument (or set BDR_SRC)"; exit 1; }
echo "installing BDR from $SRC into $BDR_LIB"
Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); lib <- Sys.getenv("R_LIBS_USER");
            need <- setdiff(c("Rcpp", "BH", "deSolve", "Matrix", "DDD"), rownames(installed.packages(lib.loc = c(lib, .libPaths()))));
            if (length(need)) install.packages(need, lib = lib, Ncpus = 2)'
if [ -d "$SRC" ]; then                      # a folder: build the tarball first (this leaves out the models/ folder, as .Rbuildignore says)
  W=$(mktemp -d); (cd "$W" && R CMD build --no-build-vignettes --no-manual "$SRC") ; SRC=$(ls "$W"/BDR_*.tar.gz | head -n 1)
fi
R CMD INSTALL --library="$BDR_LIB" "$SRC"
# the test: the version, the functions, simulated networks (complete and with missing species) and their summary numbers
Rscript check_BDR.R
