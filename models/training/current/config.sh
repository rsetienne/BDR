# Settings shared by all steps of the BDR_NN run with the LOGNORMAL prior (10 million networks per model).
# This is the "version 3" run that made BDR_NN_species_v3.rds and BDR_NN_population_v3.rds (200 passes per member; NO early stopping: PATIENCE is set so high that
# it can never trigger; 24-hour jobs).  These scripts work with BDR 1.0.9 or later: nothing here names a package version, and install_BDR.sh / check_BDR.R test that the
# installed package gives the numbers that the run needs.  The information analysis of the original run is not part of this folder (the models do not need it).
# Edit here, not in the other scripts.  Every script does:  source ./config.sh   (from the folder that holds the scripts).
#   MODE=trial        tiny sizes, folder trial/   (run this first)
#   MODE=production   the real run, folder run/   (default)

export R_MODULE=${R_MODULE:-R/4.5.1-gfbf-2025a}                                       # the R module of Habrok; check with `module spider R`
export PY_MODULE=${PY_MODULE:-PyTorch/2.7.1-foss-2024a-CUDA-12.6.0}                   # the PyTorch module (brings Python and numpy); check with `module spider PyTorch`
# The R library with BDR: the first of these two folders that holds a BDR of version 1.0.9 or later is used; if none does, install_BDR.sh installs into the first one.
# Or set BDR_LIB yourself:  export BDR_LIB=/path/to/library
MIN_BDR=1.0.9                                                                          # the first version that has the BDR_nn_... functions that the scripts call
version_ok() { [ -n "$1" ] && [ "$(printf '%s\n%s\n' "$MIN_BDR" "$1" | sort -V | head -n 1)" = "$MIN_BDR" ]; }
if [ -z "$BDR_LIB" ]; then
  for d in "$HOME/R/BDR_lib_R451" "$HOME/R/BDR_lib"; do
    if version_ok "$(sed -n 's/^Version: *//p' "$d/BDR/DESCRIPTION" 2>/dev/null | head -n 1)"; then BDR_LIB=$d; break; fi
  done
fi
export BDR_LIB=${BDR_LIB:-$HOME/R/BDR_lib_R451}
MODE=${MODE:-production}

case "$MODE" in
  production)
    RUN=run
    N_TASKS=100           # simulation tasks 0..99 give the training networks, task 100 gives the held-out check networks
    N_PER_TASK=100000     # accepted networks (8 to 1,000 tips) per training task:  100 x 100,000 = 10,000,000 per model
    N_CHECK=20000         # held-out check networks per model (never used for training)
    EPOCHS=200; PATIENCE=100000   # PATIENCE=100000: the training never stops early; the weights of the pass with the lowest validation loss are kept (normally one of the last passes)
    # An epoch (also called a pass) shows every training network to the network once: about 9.8 million networks (10 million minus 200,000 kept for validation), in batches of 1,024,
    # so about 9,570 weight updates.  The learning rate falls in a straight line from 0.001 to 0 over the EPOCHS passes, so the last passes matter and a training that is cut short is worse.
    # Measured in version 2 (100 passes, 4 cores): 125 to 247 seconds per pass depending on the node, i.e. 3.5 to 6.9 hours per 100 passes (mean 5.3 hours); memory at most 8.8 GB.
    # Expected here: 7 to 14 hours per member for 200 passes (mean about 11 hours); a node that is twice as slow as the slowest one seen would still just fit in 24 hours.
    NDRAWS=1000           # posterior draws per check network in the validation
    T_SIM=03:00:00; T_MERGE=01:00:00; T_TRAIN=23:50:00; T_VAL=01:00:00; MEM_SIM=4G; MEM_MERGE=16G; MEM_TRAIN=16G; CPUS_TRAIN=4   # used in version 2: merge 7 min and 9.2 GB, training 2 to 7 h (100 passes) and 6.5 to 8.8 GB, validation 3 min and 1.8 GB
    TRAIN_MAX_MIN=1380    # safety net: the training stops itself after this many minutes (23 hours; the Slurm limit minus 50 minutes) and keeps its best weights. Normal runs need 7 to 14 hours and never reach it
    SEED_BASE_SPECIES=800000000; SEED_BASE_POPULATION=1400000000 ;;
    # (the seeds of the networks: task t of a model draws with seed base + t x 5,000,000 + 1, 2, 3, ...; an earlier run of the same kind, "version 2", used 100000000 and 200000000.
    #  The highest seed used is 1.4e9 + 100 x 5e6 + 3e5 = 1.9e9, below 2,147,483,647, the largest seed R accepts.)
  trial)
    RUN=trial
    N_TASKS=2; N_PER_TASK=2000; N_CHECK=500
    EPOCHS=3; PATIENCE=100000; NDRAWS=200
    T_SIM=00:20:00; T_MERGE=00:10:00; T_TRAIN=00:30:00; T_VAL=00:20:00; MEM_SIM=4G; MEM_MERGE=8G; MEM_TRAIN=8G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=20
    SEED_BASE_SPECIES=900000000; SEED_BASE_POPULATION=950000000 ;;
  *) echo "MODE must be trial or production"; return 1 2>/dev/null || exit 1 ;;
esac
SEEDS_PER_TASK=5000000   # task t uses the seeds  base + t * 5,000,000 + 1, 2, 3, ...  (a task needs a few hundred thousand draws, so the ranges never overlap)

# Which networks: dd is "species" or "population".  Numbers of members of the ensemble:
N_MEMBERS=5; [ "$MODE" = trial ] && N_MEMBERS=1
RESULTS_NAME=nn_${MODE}_v3_results   # name of the folder and of the tarball that collect_results.sh writes
export MODE RUN N_TASKS N_PER_TASK N_CHECK EPOCHS PATIENCE NDRAWS N_MEMBERS

seed_base() { if [ "$1" = species ]; then echo $SEED_BASE_SPECIES; else echo $SEED_BASE_POPULATION; fi; }

# On Habrok the `module` command exists.  Set NO_MODULES=1 to skip it (for a test on another machine).
load_r()  { if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$BDR_LIB"; }
load_py() { if [ -z "$NO_MODULES" ]; then module purge; module load "$PY_MODULE"; fi; PYTHON=${PYTHON:-python}; export PYTHON; }
