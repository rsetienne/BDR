#!/bin/bash
# Checks that the modules and packages of the production run are there.  Run it on an interactive node after install_BDR.sh:  bash check_environment.sh
# It changes nothing.  Before each step it prints the time and what it is about to do; after the step it prints OK, WRONG, FAILED or TIMEOUT and the seconds used,
# so that a step that is slow can be told from one that is stuck.  A step is stopped after CHECK_TIMEOUT seconds (default 300).
# You do not have to run this script: the trial (bash submit_nn.sh trial) tests the same things in real jobs.
cd "$(dirname "$0")"; source ./config.sh
T=${CHECK_TIMEOUT:-300}
say()  { echo; echo "[$(date +%H:%M:%S)] $*"; }
run()  { local t0=$SECONDS; timeout "$T" "$@"; local rc=$?
         if [ $rc -eq 124 ]; then echo "TIMEOUT  stopped after $T s"; elif [ $rc -ne 0 ]; then echo "FAILED   (exit code $rc)"; else echo "(took $((SECONDS - t0)) s)"; fi; return 0; }

say "1. R: loading the module $R_MODULE (the R library is $BDR_LIB)"
module purge; module load "$R_MODULE" && echo "OK  module $R_MODULE" || echo "WRONG  the module $R_MODULE cannot be loaded: look with 'module spider R' and edit R_MODULE at the top of config.sh"
export R_LIBS_USER="$BDR_LIB"

say "2. R: starting R and loading the packages (a few seconds)"
run Rscript -e '.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths())); cat("R", as.character(getRversion()), "\n");
  for (p in c("Rcpp", "BH", "deSolve", "Matrix", "DDD", "BDR")) cat(sprintf("%-8s %s\n", p, if (requireNamespace(p, quietly = TRUE)) paste("OK", as.character(packageVersion(p))) else "MISSING"));
  if (requireNamespace("BDR", quietly = TRUE)) cat("BDR_NN:", if (exists("BDR_NN", asNamespace("BDR"))) "OK" else "MISSING (BDR is older than 1.0.9)", "\n")'
say "2b. R: does the installed BDR give the numbers that the run needs? (check_BDR.R)"
run Rscript check_BDR.R

say "3. Python: loading the module $PY_MODULE"
module purge; module load "$PY_MODULE" && echo "OK  module $PY_MODULE" || echo "WRONG  the module $PY_MODULE cannot be loaded: look with 'module spider PyTorch' and edit PY_MODULE at the top of config.sh"

say "4. Python: importing numpy and torch (the FIRST import on a node can take several minutes: the files are read from the shared disk; please wait)"
run python -c "import numpy; print('numpy', numpy.__version__)"
run python -c "import sys, torch; print('OK  python', sys.version.split()[0], ' torch', torch.__version__)"

say "5. Python: is a GPU visible? (False is correct on a normal node; the jobs use the CPU)"
run python -c "import torch; print('cuda available:', torch.cuda.is_available())"

say "6. The machine and the folder"
echo "$(nproc) cores visible here (a job gets the cores it asks for)"
echo "this folder must be on /scratch:  $(pwd)"; case "$(pwd)" in /scratch/*) echo "OK";; *) echo "WARNING  not on /scratch";; esac
echo; echo "[$(date +%H:%M:%S)] done"
