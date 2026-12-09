# Settings shared by all steps of the BDR_NN run VERSION 4: networks WITH MISSING SPECIES (sampling fraction from 0.2 to 1; prior_def.R), 70 inputs,
# 40 million training networks per model (4 times version 3, so that about as many complete networks are in it as in all of version 3: about 29% are
# simulated with sampling fraction 1).  These scripts need BDR 1.0.19 or later (sampling in the simulator since 1.0.17; models with 70 inputs and
# BDR_NN(..., missnumspec) since 1.0.18; since 1.0.19 the summary numbers of networks with hundreds of thousands of hybridizations take seconds instead of days);
# install_BDR.sh / check_BDR.R test the installed package.
# Edit here, not in the other scripts.  Every script does:  source ./config.sh   (from the folder that holds the scripts).
#   MODE=trial        tiny sizes, folder trial/   (run this first)
#   MODE=production   the real run, folder run/   (default)

export R_MODULE=${R_MODULE:-R/4.5.1-gfbf-2025a}                                       # the R module of Habrok; check with `module spider R`
export PY_MODULE=${PY_MODULE:-PyTorch/2.7.1-foss-2024a-CUDA-12.6.0}                   # the PyTorch module (brings Python and numpy); check with `module spider PyTorch`
# The R library with BDR: the first of these two folders that holds a BDR of version 1.0.19 or later is used; if none does, install_BDR.sh installs into the first one.
# Or set BDR_LIB yourself:  export BDR_LIB=/path/to/library
MIN_BDR=1.0.19                                                                         # 1.0.18: BDR_NN(..., missnumspec), models with 70 inputs; 1.0.19: fast summary numbers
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
    N_TASKS=400           # simulation tasks 0..399 give the training networks, task 400 gives the held-out check networks
    N_PER_TASK=100000     # accepted networks (8 to 1,000 sampled tips) per training task:  400 x 100,000 = 40,000,000 per model
    N_CHECK=100000        # held-out check networks per model (never used for training); 5 times version 3, because the results are also shown per class of sampling fraction
    EPOCHS=60; PATIENCE=100000   # PATIENCE=100000: the training never stops early; the weights of the pass with the lowest validation loss are kept (normally one of the last passes)
    # A pass shows every training network to the network once: 39.8 million networks (40 million minus 200,000 kept for validation), in batches of 1,024, so about 38,900 weight
    # updates per pass and 2.33 million in 60 passes: 1.2 times the 1.91 million of version 3 (200 passes of 9,570).  The learning rate falls in a straight line from 0.001 to 0 over the
    # EPOCHS passes.  Expected time per member (4 cores): 7.5 to 10 hours (from the 126 to 162 seconds per pass of 9.8 million networks measured in version 3, times 4, minus about
    # 10% for the faster loss); a node as slow as the slowest one of version 2 would need about 15 hours.  If a member is not finished when its job ends, it is PAUSED and continues
    # where it stopped when you submit again (train_mdn.py --resume; README section 6).
    NDRAWS=1000           # posterior draws per check network in the validation
    T_SIM=06:00:00; T_MERGE=03:00:00; T_TRAIN=23:50:00; T_VAL=06:00:00; MEM_SIM=4G; MEM_MERGE=12G; MEM_TRAIN=32G; CPUS_TRAIN=4
    # version 3 measured: simulation tasks of 100,000 networks 3 to 45 minutes (with missing species about 1.4 times as long), merge 7 minutes and 9 GB (10 million networks; here
    # 4 times as many rows, but the merge now holds only one pool file at a time and writes the meta data to disk), training 6.3 to 7.3 GB for 10 million networks (here about 15 GB, measured at 2.5 million and scaled)
    TRAIN_MAX_MIN=1380    # the training pauses itself after this many minutes in one job (23 hours; the Slurm limit minus 50 minutes) and continues in the next job (see above)
    SEED_BASE_SPECIES=100000000; SEED_BASE_POPULATION=400000000 ;;
    # (the seeds of the networks: task t of a model draws with seed base + t x 500,000 + 1, 2, 3, ...: species 100,000,001 to at most 300,500,000, population 400,000,001 to at most 600,500,000.
    #  These ranges were used only by version 2, whose models are no longer used; they do not touch the seeds of version 3 (8e8 to 1.3e9 and 1.4e9 to 1.9e9), of the
    #  2-million check set (1.95e9 to 2.1e9) or of the pilot with missing species (1.96e9 to 2.0e9).  A task needs about 255,000 seeds for 100,000 networks.)
  trial)
    RUN=trial
    N_TASKS=2; N_PER_TASK=2000; N_CHECK=1000
    EPOCHS=3; PATIENCE=100000; NDRAWS=200
    T_SIM=00:20:00; T_MERGE=00:10:00; T_TRAIN=00:30:00; T_VAL=00:30:00; MEM_SIM=4G; MEM_MERGE=8G; MEM_TRAIN=8G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=20
    SEED_BASE_SPECIES=50000000; SEED_BASE_POPULATION=60000000 ;;
  *) echo "MODE must be trial or production"; return 1 2>/dev/null || exit 1 ;;
esac
SIM_THROTTLE=${SIM_THROTTLE:-200}   # at most this many simulation tasks of one model run at the same time (401 per model; 0 = no limit); to be kind to other users of the cluster
SEEDS_PER_TASK=500000    # task t uses the seeds  base + t * 500,000 + 1, 2, 3, ...  (a task needs about 255,000; sim_task.R stops with an error if it would need more than 500,000)

# Which networks: dd is "species" or "population".  Numbers of members of the ensemble:
N_MEMBERS=5; [ "$MODE" = trial ] && N_MEMBERS=1
RESULTS_NAME=nn_${MODE}_v4_results   # name of the folder and of the tarball that collect_results.sh writes
# The published version 3 models, for the comparison in the validation (the folder models/ of the repository, two levels up). Set PUBLISHED to another folder if needed.
export PUBLISHED=${PUBLISHED:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." 2>/dev/null && pwd)}
export MODE RUN N_TASKS N_PER_TASK N_CHECK EPOCHS PATIENCE NDRAWS N_MEMBERS SEEDS_PER_TASK

seed_base() { if [ "$1" = species ]; then echo $SEED_BASE_SPECIES; else echo $SEED_BASE_POPULATION; fi; }

# On Habrok the `module` command exists.  Set NO_MODULES=1 to skip it (for a test on another machine).
load_r()  { if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$BDR_LIB"; }
load_py() { if [ -z "$NO_MODULES" ]; then module purge; module load "$PY_MODULE"; fi; PYTHON=${PYTHON:-python}; export PYTHON; }
