# Exact Habrok runbook for NSF

Run the training from your BDR checkout on Habrok, preferably under `/scratch/$USER` as the existing v4 training guide recommends. The NSF scripts reuse the v4 binary data; they do not simulate networks.

## Before connecting to Habrok

Before using Habrok, make sure your local BDR checkout has the package changes committed and pushed, including the four GM RDS filename changes and updated `models/MD5SUMS`. The rename leaves each model's contents and checksum unchanged. On Habrok, pull the updated checkout; no renaming is needed there. The NSF checksum fields stay `NA` until after the cluster run. The two NSF RDS files are built on Habrok.

## 1. Update your checkout and install the package on an interactive node

If `/scratch/$USER/BDR_NSF` does not exist yet, clone the NSF branch with `git clone --branch NSF --single-branch https://github.com/rsetienne/BDR.git /scratch/$USER/BDR_NSF`. For an existing checkout, use the commands below to update the NSF branch.

```bash
cd /scratch/$USER/BDR_NSF
git switch NSF
git pull --ff-only origin NSF
cd models/training/v4
srun --time=01:00:00 --cpus-per-task=2 --mem=4G --pty bash
bash install_BDR.sh
bash check_environment.sh
exit
cd /scratch/$USER/BDR_NSF
```

`install_BDR.sh` compiles and installs BDR from the checkout into `$HOME/R/BDR_lib_R451`. Check that it ends with `OK`. The default module versions in the NSF config match the v4 scripts: `R/4.5.1-gfbf-2025a` and `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`.

## 2. Confirm that the v4 data are already there

The production run needs these files for each data type:

```text
models/training/v4/run/data_species/X.bin
models/training/v4/run/data_species/Z.bin
models/training/v4/run/data_species/dims.txt
models/training/v4/run/data_population/X.bin
models/training/v4/run/data_population/Z.bin
models/training/v4/run/data_population/dims.txt
```

Check the files and dimensions:

```bash
cd /scratch/$USER/BDR_NSF
for dd in species population; do
  d="models/training/v4/run/data_${dd}"
  test -s "$d/X.bin" && test -s "$d/Z.bin" && test -s "$d/dims.txt" || {
    echo "Missing v4 data in $d; stop here and generate the v4 data first."
    exit 1
  }
  read -r n_all n_inputs n_targets n_pool < "$d/dims.txt"
  echo "$dd: rows=$n_all inputs=$n_inputs targets=$n_targets training_rows=$n_pool"
  test "$n_inputs" -eq 70 && test "$n_targets" -eq 7 || exit 1
done
```

If the files are absent, do not submit the NSF arrays yet. First create the v4 simulation and merged data with the existing v4 workflow; that production data generation is separate from this NSF training step and takes substantial scratch space.

## 3. Run the small trial first

Submit one member and three passes per data type, using the existing v4 trial data:

```bash
MODE=trial bash models/training/nsf_v1/submit_nsf.sh
squeue -u "$USER"
```

The trial logs are under `models/training/v4/trial/models_nsf/logs/`. Wait for both array jobs to finish and inspect the last lines of their logs. This checks the modules, input layout, training, and checkpoint/export path. Do not run `finalize_nsf.sh` on trial output; it writes the production model filenames under `models/`.

## 4. Submit production training

```bash
bash models/training/nsf_v1/submit_nsf.sh
squeue -u "$USER"
```

This submits two arrays, one for species and one for population, with member IDs `0` to `4`. Each task requests 4 CPUs and 32 GB RAM, and has a 23:50 Slurm limit. Training checkpoints after every pass and pauses itself at 1,380 minutes, 50 minutes before Slurm's limit. Outputs go to:

```text
models/training/v4/run/models_nsf/NSF_species_v1/member0..member4
models/training/v4/run/models_nsf/NSF_population_v1/member0..member4
```

Logs are in `models/training/v4/run/models_nsf/logs/`. The Python module is PyTorch; training is explicitly CPU (`--device cpu`). Adjust `CPUS`, `MEMORY`, `WALLTIME`, or `PARTITION` in the environment if your Habrok allocation needs different resources.

### If a member pauses

An intentional pause exits with code 3, which Slurm may display as `FAILED`. Wait until all NSF tasks from that submission have stopped, then submit again:

```bash
bash models/training/nsf_v1/submit_nsf.sh
```

Completed members are skipped. Paused members resume from their `checkpoint.pt`. Use `sacct -j JOBID --format=JobID,State,ExitCode,Elapsed` to distinguish a pause (exit code 3) from another failure. If a member fails for another reason, inspect its log before resubmitting.

Before finalizing, confirm that every member has `"finished": true` in its `history.json`:

```bash
for dd in species population; do
  for k in 0 1 2 3 4; do
    f="models/training/v4/run/models_nsf/NSF_${dd}_v1/member${k}/history.json"
    grep -q '"finished": true' "$f" || echo "Not finished: $f"
  done
done
```

## 5. Build and validate the package model files

After all ten production members finish, run the finalizer on an interactive node:

```bash
srun --time=02:00:00 --cpus-per-task=1 --mem=8G --pty bash
cd /scratch/$USER/BDR_NSF
bash models/training/nsf_v1/finalize_nsf.sh
exit
```

The finalizer builds `models/BDR_NN_NSF_species_v2.rds` and `models/BDR_NN_NSF_population_v2.rds` (the first files of this run were named v1; they had the same networks and were removed in BDR 1.0.32). For each model it checks held-out negative log density on 5,000 v4 check networks against the GM model on the same rows, compares the R log density with the PyTorch values saved for every member, then prints the exact file size and MD5. It stops if the held-out values are non-finite or the largest R/PyTorch log-density difference exceeds 0.005.

These checks establish R/PyTorch density agreement and provide an average held-out loss comparison; they do not measure posterior interval coverage. Review calibration before presenting NSF as an accuracy improvement. (When this run was made, GM was the default of `BDR_NN()`; since BDR 1.0.31 NSF is the default.)

Keep the finalizer output. Use its MD5s and byte sizes to replace the two pending rows in `R/bdr_nsf_dispatch.R`, then add the two NSF lines to `models/MD5SUMS`:

```text
<species-md5>  BDR_NN_NSF_species_v2.rds
<population-md5>  BDR_NN_NSF_population_v2.rds
```

Copy the two RDS files and the checksum/registry edits back to your local package checkout, review them, and push them yourself. The calls `BDR_nn_download_model("NSF_species")` and `BDR_nn_download_model("NSF_population")` will work after those rows are registered and the files are available on the configured GitHub branch.

