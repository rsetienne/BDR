# Habrok GNN–NSF pilot

This is an isolated research pilot for a graph encoder whose embedding is concatenated with the existing 70 BDR summary inputs and passed to the current NSF density estimator. It compares:

1. A tabular NSF trained on 100,000 rows.
2. The graph-conditioned NSF trained on those same 100,000 rows.
3. The current package NSF v2, scored on the same held-out simulations.

The pilot does not create an installable BDR model. Package integration and inference export should wait until the graph-conditioned model shows a useful held-out improvement and acceptable calibration.

## Data and resource use

The v4 pool_species_000.rds and pool_population_000.rds files contain accepted seeds, parameters, and summary features; they do not contain the original network objects. extract_graph_pilot.R replays the first 100,000 saved seeds per model, verifies that each replay reproduces its saved 70 features, then generates 10,000 fresh held-out simulations per model. The replay and test generation use the v4 simulator and prior.

The held-out seed ranges start at 2,120,000,000 for species and 2,130,000,000 for population. They sit above the documented v4/check ranges. Each graph stores relative node ages, node types, relative edge lengths, and reticulation edge flags. Training uses CPU PyTorch; no GPU is requested. Model jobs reserve four CPUs and 32 GB RAM. Each pauses after 1,380 minutes and submits a continuation that resumes its checkpoint.

Keep the existing models/training/v4/run data. This pilot reads only the two task-000 pool files and writes its own outputs under models/training/gnn_nsf_pilot/run/.

## Add the scripts to the checkout

Copy this whole gnn_nsf_pilot directory into the package checkout at models/training/gnn_nsf_pilot/. Do not copy any run/ output back into Git; .gitignore excludes it. In the local package checkout:

~~~bash
git status --short
git add DESCRIPTION NEWS.md models/training/gnn_nsf_pilot
git diff --cached --check
git commit -m "Add GNN-NSF pilot training workflow"
git push
~~~

Then update the Habrok checkout:

~~~bash
cd /scratch/p223208/BDR
git pull
git status --short
~~~

The checkout should be clean before running the pilot. Verify these required inputs:

~~~bash
test -f models/training/v4/run/pools/pool_species_000.rds
test -f models/training/v4/run/pools/pool_population_000.rds
test -f models/BDR_NN_NSF_species_v2.rds
test -f models/BDR_NN_NSF_population_v2.rds
~~~

Graph extraction needs BDR 1.0.19 or later. Scoring the stored NSF v2 model needs BDR 1.1.1 or later in the selected Habrok R library. The v4 config selects the first library it finds with BDR 1.0.19 or later; if that is an older library, set BDR_LIB to the library containing BDR 1.1.1 before submitting jobs. The scripts use the v4 R/PyTorch module defaults from models/training/v4/config.sh.

## Small end-to-end preflight

Run this once before the full pilot. It uses a separate output directory and only 100 replayed and 20 held-out networks per model, then trains one epoch:

~~~bash
cd /scratch/p223208/BDR
PILOT_RUN_DIR=/scratch/p223208/BDR_GNN_NSF_preflight N_TRAIN=100 N_TEST=20 N_EPOCHS=1 PATIENCE=1 MAX_VAL=20 N_DRAWS=20 bash models/training/gnn_nsf_pilot/submit_pilot.sh
squeue --me
~~~

Wait for those jobs to finish and inspect the logs in /scratch/p223208/BDR_GNN_NSF_preflight/logs/. The preflight does not touch the production pilot directory.

## Run the full pilot

Submit data preparation and training:

~~~bash
cd /scratch/p223208/BDR
bash models/training/gnn_nsf_pilot/submit_pilot.sh
squeue --me
~~~

The script submits two graph-preparation jobs. For each data type, it then runs a tabular baseline and a hybrid model, with the training jobs depending on successful preparation. The jobs and logs are under models/training/gnn_nsf_pilot/run/. To check progress:

~~~bash
squeue --me
ls -lt models/training/gnn_nsf_pilot/run/logs
tail -n 40 models/training/gnn_nsf_pilot/run/logs/gnnpilot_species_hybrid-<jobid>.out
~~~

Replace <jobid> with the number in the log filename. If a training job reaches its 23-hour pause point, the script submits the continuation automatically. Check squeue --me for the follow-on job; the saved checkpoint is reused.

Preparation produces run/data/species/ and run/data/population/. Training outputs are in run/models/tabular_species/, run/models/tabular_population/, run/models/hybrid_species/, and run/models/hybrid_population/. A completed model has a history file with "finished": true.

## Evaluate after training

After all four training jobs finish, submit the held-out evaluations:

~~~bash
cd /scratch/p223208/BDR
bash models/training/gnn_nsf_pilot/submit_evaluation.sh
squeue --me
~~~

This submits four independent jobs: one tabular-vs-hybrid comparison for each data type, and one production NSF v2 score for each type. It evaluates density on the same 10,000 fresh held-out rows and separately measures 90% interval coverage, median bias, and rank histograms using 200 posterior draws per network. The production scorer uses total extant species when applying the package's lower bound on K.

Results are written under models/training/gnn_nsf_pilot/run/results/:

- comparison_species.json and comparison_population.json: NLL, calibration summaries, and paired hybrid-minus-tabular NLL with its standard error.
- comparison_*_nll.csv: per-network baseline and hybrid negative log densities.
- production_nsf_species.csv and production_nsf_population.csv: coverage and median bias for the current package NSF v2.
- production_nsf_*_nll.csv: per-network production NSF negative log densities for matched comparisons.
- production_nsf_*_ranks.csv: 10-bin rank histograms.

Lower held-out NLL is better. Assess calibration separately: 90% coverage should be near 0.90 for each parameter, and rank histograms should be close to uniform. Review the paired per-network NLL difference and its uncertainty; a small mean difference alone is not enough to justify a new package architecture.

The module system may print that StdEnv or 2023.01 could not be unloaded during module purge; those site modules can remain loaded while the requested R or PyTorch module is loaded.
